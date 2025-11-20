#!/usr/bin/env python3

import argparse
import numpy as np
import gsd.hoomd
import matplotlib.pyplot as plt

def main():
    parser = argparse.ArgumentParser(description="Compute bond length distribution for multiple linear chains.")
    parser.add_argument("-i", "--input", required=True, help="Input GSD file")
    parser.add_argument("-s", "--start_frame", type=int, default=0, help="First frame to process")
    parser.add_argument("-e", "--end_frame",   type=int, default=-1, help="Last frame to process (-1 = last)")
    args = parser.parse_args()

    with gsd.hoomd.open(args.input, 'r') as traj:
        nframes = len(traj)
        end_frame = nframes - 1 if args.end_frame < 0 else args.end_frame

        #identify the chains from bonds list and split the particles array into chains
        first_frame = traj[0]
        bonds = first_frame.bonds.group  # shape (N_bonds, 2)
        idx_sorted = np.lexsort((bonds[:, 1], bonds[:, 0]))
        bonds_sorted = bonds[idx_sorted]

        if len(bonds_sorted) > 1:
            breaks = np.where(bonds_sorted[:-1, 1] != bonds_sorted[1:, 0])[0] + 1
            polymer_delimiters = bonds_sorted[breaks, 0]
        else:
            polymer_delimiters = np.array([])

        N_part = len(first_frame.particles.position)
        chain_starts = [0] + polymer_delimiters.tolist() + [N_part]

        #collect all bond lengths across frames
        all_bond_lengths = []
        for frame_idx in range(args.start_frame, end_frame + 1):
            frame = traj[frame_idx]
            Lx, Ly, Lz = frame.configuration.box[:3]
            pos_wrapped = frame.particles.position
            img_flags   = frame.particles.image
            pos_unwrapped = pos_wrapped + img_flags * np.array([Lx, Ly, Lz])

            # For each chain, measure consecutive pairs j..(j+1)
            for i in range(len(chain_starts) - 1):
                start_idx = chain_starts[i]
                end_idx   = chain_starts[i+1]
                for j in range(start_idx, end_idx - 1):
                    bond_vec = pos_unwrapped[j+1] - pos_unwrapped[j]
                    bond_dist = np.linalg.norm(bond_vec)
                    all_bond_lengths.append(bond_dist)

        #build a histogram of counts, no normalization
        num_bins = 100
        hist, bin_edges = np.histogram(all_bond_lengths, bins=num_bins)

        #plot histogram as a bar chart - you can use plot or hist as well.
        bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
        width = bin_edges[1] - bin_edges[0]

        plt.bar(bin_centers, hist, width=width, edgecolor='black', alpha=0.7)
        plt.xlabel("Distance")
        plt.ylabel("Counts")
        plt.xlim(0,1)
        plt.title("Bond Length Distribution (Raw Counts)")
        plt.tight_layout()
        plt.show()

if __name__ == "__main__":
    main()
