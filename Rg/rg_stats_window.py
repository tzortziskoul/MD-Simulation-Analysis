#!/usr/bin/env python3
import os
import sys
import numpy as np
import gsd
from gsd.fl import GSDFile
import gsd.hoomd
import matplotlib.pyplot as plt
from collections import defaultdict

def connected_components(bond_list):
    """
    Group connected particles together based on bond connectivity.
    Each entry in bond_list is (i, j), meaning a bond between particles i and j.
    This function returns a list of polymer 'chains' (lists of particle indices).
    """
    neighbors = defaultdict(set)
    for (i, j) in bond_list:
        neighbors[i].add(j)
        neighbors[j].add(i)

    visited = set()
    def component(start):
        stack = [start]
        chain = []
        while stack:
            node = stack.pop()
            if node not in visited:
                visited.add(node)
                chain.append(node)
                stack.extend(neighbors[node] - visited)
        return sorted(chain)

    polys = []
    for particle_idx in neighbors.keys():
        if particle_idx not in visited:
            polys.append(component(particle_idx))
    return polys

def process_gsd_file(file_path, dt=0.01, write_period=10000,
                     skip_min_time=None, skip_max_time=None):
    """
    file_path      : the GSD file to read
    dt             : simulation time step in tau units
    write_period   : how many MD steps between trajectory frames
    skip_min_time  : ignore frames with 'time < skip_min_time'
    skip_max_time  : ignore frames with 'time > skip_max_time'
                     (set to None if you don't want an upper limit)
    """
    print(f"Processing: {file_path}")

    # Open GSD file
    in_file = gsd.fl.GSDFile(
        name=file_path,
        mode='r',
        application="hoomd",
        schema="hoomd",
        schema_version=[1, 0]
    )
    trajectory = gsd.hoomd.HOOMDTrajectory(in_file)
    N_frames = in_file.nframes
    if N_frames == 0:
        print(f"Empty or invalid trajectory: {file_path}")
        in_file.close()
        return

    # Identify polymer chains from first frame
    bond_list = trajectory[0].bonds.group
    polymers = connected_components(bond_list)
    n_polymers = len(polymers)
    print(f"Number of polymers found = {n_polymers}")

    # Box dimensions from the first frame (assuming orthorhombic box)
    box_vec = trajectory[0].configuration.box[0:3]

    # Prepare lists to store data
    times = []
    rg_sq_by_frame = []
    rg_sq_all = []

    for frame_idx in range(N_frames):
        frame = trajectory[frame_idx]
        step = frame.configuration.step
        time = step * dt  # actual time in tau

        # Skip frames below skip_min_time
        if time < skip_min_time:
            continue
        # If skip_max_time is set, also skip above that
        if (skip_max_time is not None) and (time > skip_max_time):
            continue

        # Unwrapped positions (assuming orthorhombic box)
        positions = frame.particles.position + frame.particles.image * box_vec

        # Calculate Rg^2 for each polymer in this frame
        rg_sq_this_frame = []
        for polymer in polymers:
            polymer_pos = positions[polymer]
            com = np.mean(polymer_pos, axis=0)
            diff = polymer_pos - com
            rg_sq = np.mean(np.sum(diff**2, axis=1))
            rg_sq_this_frame.append(rg_sq)

        # Average Rg^2 across polymers for this frame
        frame_mean = np.mean(rg_sq_this_frame)
        rg_sq_by_frame.append(frame_mean)
        times.append(time)

        # Store per-polymer values for final stats
        rg_sq_all.extend(rg_sq_this_frame)

    in_file.close()  # finished reading

    # If we ended up with no frames, bail out
    if len(times) == 0:
        print(f"No frames in the time window [{skip_min_time}, {skip_max_time}].")
        return

    # Convert to NumPy array
    rg_sq_all = np.array(rg_sq_all)

    # -- DEBUG PRINT: check min, max, mean of data before std --
    print("DEBUG: Rg^2 range in the final array:")
    print("  min =", np.min(rg_sq_all),
          "  max =", np.max(rg_sq_all),
          "  mean =", np.mean(rg_sq_all))
    print(f"DEBUG: Number of Rg^2 data points = {len(rg_sq_all)}")

    # Now compute mean, std, etc.
    overall_mean = np.mean(rg_sq_all)
    overall_std = np.std(rg_sq_all, ddof=1)  # sample std dev
    n_data_points = len(rg_sq_all)
    sem = overall_std / np.sqrt(n_data_points)

    print(f"\n[RESULTS for {file_path}]\n  Time window = {skip_min_time} to {skip_max_time}")
    print(f"  Rg^2 (mean) = {overall_mean:.4f} +/- {sem:.4f} (std dev={overall_std:.4f}, N={n_data_points})")
    print(f"  => Rg = {np.sqrt(overall_mean):.4f}\n")

    # --- Plot ---
    plt.figure()
    plt.plot(times, rg_sq_by_frame, 'o-', label=r"$\langle R_g^2 \rangle$ per frame")
    plt.xlabel("Time [tau]")
    plt.ylabel(r"$R_g^2$")
    title_str = f"Radius of Gyration Squared vs. Time\n{os.path.basename(file_path)}\nTime Range: {skip_min_time} - {skip_max_time}"
    plt.title(title_str)
    plt.legend()
    plt.tight_layout()

    # Output files: plot and text in same directory as the GSD
    folder = os.path.dirname(file_path)
    base_name = os.path.splitext(os.path.basename(file_path))[0]

    out_plot = os.path.join(folder, f"Rg_vs_time_{base_name}.png")
    plt.savefig(out_plot)
    print(f"Plot saved to: {out_plot}")
    plt.close()

    # Write data to a unique text file
    out_text_file = os.path.join(folder, f"rg_values_{base_name}.txt")
    with open(out_text_file, "w") as f:
        f.write(f"# File: {file_path}\n")
        f.write(f"# Analyzing frames only in time [{skip_min_time}, {skip_max_time}]\n")
        f.write(f"# time[tau], Rg^2(avg)\n")
        for t_val, rg_val in zip(times, rg_sq_by_frame):
            f.write(f"{t_val:12.6f}  {rg_val:12.6f}\n")
        f.write("\n# Final Statistics:\n")
        f.write(f"# Mean Rg^2   = {overall_mean:.6f}\n")
        f.write(f"# Std Dev     = {overall_std:.6f}\n")
        f.write(f"# SEM         = {sem:.6f}\n")
        f.write(f"# => Rg       = {np.sqrt(overall_mean):.6f}\n\n")

    print(f"Data file saved to: {out_text_file}\n")

def main():
    """
    Usage:
        python calculate_rg.py <file1.gsd> [<file2.gsd> ... up to 5]

    Produces for each GSD:
      - Rg_vs_time_<basename>.png in the same folder
      - rg_values_<basename>.txt  in the same folder
    """

    args = sys.argv[1:]
    if not args:
        print("Usage: python calculate_rg.py <file1.gsd> [<file2.gsd> ... up to 5 files]")
        return

    if len(args) > 5:
        print("WARNING: More than 5 files provided. Only processing the first 5.")
        args = args[:5]

    # Adjust these as needed
    dt = 0.01
    write_period = 10000
    skip_min_time = None  # skip everything before this time
    skip_max_time = None  # skip everything after this time (None if no upper limit)

    for file_path in args:
        if not os.path.isfile(file_path):
            print(f"File not found: {file_path}")
            continue
        process_gsd_file(file_path,
                         dt=dt,
                         write_period=write_period,
                         skip_min_time=skip_min_time,
                         skip_max_time=skip_max_time)

if __name__ == "__main__":
    main()
