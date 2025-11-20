#!/usr/bin/env python3
"""
msd_stats_cutoff.py
===================
Compute three mean-squared-displacement (MSD) curves versus **physical MD time**
for up to five GSD trajectories:

1. **Particle MSD** – all beads relative to the simulation box.
2. **Particle-relative MSD** – beads relative to their polymer’s center of mass.
3. **Polymer COM MSD** – motion of each polymer’s center of mass.

Key features
------------
* **Physical time axis**: time = (step − step₀) × ``TIMESTEP`` (τ).
* **Frame cutoff**: ignore frames with step > ``MAX_STEP``.
* **Noise reduction**: ``freud.msd.MSD(mode="window")`` averages over all time
  origins for smoother statistics.
* Outputs per file:
  * ``<basename>_msd.txt`` (time, mean, SD, SE for each curve)
  * ``<basename>_msd_subplots.png`` (log-log, three stacked panels)
  * ``<basename>_msd_allinone.png`` (log-log, all curves together)
"""

import sys, os
import numpy as np
import matplotlib.pyplot as plt
import gsd.hoomd
import freud.msd

# Parameters (edit as needed)
TIMESTEP = 0.01        # τ per integration step
MAX_STEP = 10_000_000  # skip frames with step > MAX_STEP
MAX_FILES = 5          # analyze at most this many files per run

# Helper functions

def load_frames_upto(filepath: str, max_step: int):
    """Return trajectory frames with step ≤ *max_step*."""
    frames = []
    with gsd.hoomd.open(filepath, "r") as traj:
        for fr in traj:
            if fr.configuration.step <= max_step:
                frames.append(fr)
            else:
                break
    return frames


def compute_stats(arr: np.ndarray):
    """Return (mean, SD, SE) along the *entity* axis of shape (T, N, 3)."""
    mean = arr.mean(axis=1)
    std = arr.std(axis=1, ddof=1)
    se = std / np.sqrt(arr.shape[1])
    return mean, std, se

# MSD analysis for one GSD file

def analyze_msd_one_file(filepath: str):
    frames = load_frames_upto(filepath, MAX_STEP)
    if not frames:
        print(f"No frames ≤ {MAX_STEP} in {filepath}; skipping.")
        return

    box_vec = frames[0].configuration.box[:3]
    bonds = frames[0].bonds.group
    polymer_delims = (
        bonds[np.where((bonds[:-1, 1] - bonds[1:, 0]) != 0)[0] + 1][:, 0]
        if bonds.shape[0] >= 2 else np.array([], int)
    )

    step0 = frames[0].configuration.step
    pos_traj, com_traj, off_traj, lag_steps = [], [], [], []

    for fr in frames:
        pos = fr.particles.position + fr.particles.image * box_vec
        pos -= pos.mean(axis=0)  # remove system COM

        chains = np.split(pos, polymer_delims) if polymer_delims.size else [pos]
        coms = np.array([c.mean(axis=0) for c in chains])
        offsets = np.vstack([c - cm for c, cm in zip(chains, coms)])

        pos_traj.append(pos)
        com_traj.append(coms)
        off_traj.append(offsets)
        lag_steps.append(fr.configuration.step - step0)

    pos_traj = np.asarray(pos_traj)
    com_traj = np.asarray(com_traj)
    off_traj = np.asarray(off_traj)
    lag_steps = np.asarray(lag_steps)
    lag_times = lag_steps * TIMESTEP

    msd_calc = freud.msd.MSD(mode="window")
    msd_part = msd_calc.compute(pos_traj, reset=True).particle_msd
    msd_rel = msd_calc.compute(off_traj, reset=True).particle_msd
    msd_com = msd_calc.compute(com_traj, reset=True).particle_msd

    m1, s1, e1 = compute_stats(msd_part)
    m2, s2, e2 = compute_stats(msd_rel)
    m3, s3, e3 = compute_stats(msd_com)

    # Save data and plots
    base = os.path.splitext(os.path.basename(filepath))[0]
    out_dir = os.path.dirname(filepath)

    txt_path = os.path.join(out_dir, f"{base}_msd.txt")
    with open(txt_path, "w") as fp:
        fp.write("# time  msd_part  std_part  se_part  msd_rel  std_rel  se_rel  msd_com  std_com  se_com\n")
        for t, a, asd, ase, b, bsd, bse, c, csd, cse in zip(
            lag_times, m1, s1, e1, m2, s2, e2, m3, s3, e3):
            fp.write(f"{t:.6g} {a:.6g} {asd:.6g} {ase:.6g} "
                     f"{b:.6g} {bsd:.6g} {bse:.6g} {c:.6g} {csd:.6g} {cse:.6g}\n")
    print(f"Saved data → {txt_path}")

    # Subplot figure
    fig, axs = plt.subplots(3, 1, figsize=(6, 9), sharex=True)
    for ax, (y, lbl, col) in zip(
        axs,
        ((m1, "Particle", "tab:blue"),
         (m2, "Particle − COM", "tab:orange"),
         (m3, "COM", "tab:red"))):
        ax.loglog(lag_times, y, '.', color=col, label=lbl)
        ax.set_ylabel('MSD')
        ax.legend()
    axs[-1].set_xlabel('Time [τ]')
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, f"{base}_msd_subplots.png"), dpi=150)
    plt.close(fig)

    # Combined figure
    plt.figure(figsize=(6, 5))
    plt.loglog(lag_times, m1, '.', label='Particle', color='tab:blue')
    plt.loglog(lag_times, m2, '.', label='Particle − COM', color='tab:orange')
    plt.loglog(lag_times, m3, '.', label='COM', color='tab:red')
    plt.xlabel('Time [τ]')
    plt.ylabel('MSD')
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, f"{base}_msd_allinone.png"), dpi=150)
    plt.close()
    print("Saved plots.")


def main():
    files = sys.argv[1:MAX_FILES + 1]
    if not files:
        print("Usage: python msd_stats_cutoff.py <file1.gsd> [file2.gsd … up to 5]")
        sys.exit(1)

    for fp in files:
        print(f"\nAnalyzing {fp}")
        analyze_msd_one_file(fp)
        print(f"Done  {fp}\n{'-'*40}")


if __name__ == '__main__':
    main()