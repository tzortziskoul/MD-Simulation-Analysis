#!/usr/bin/env python3

import sys
import os
import numpy as np
import matplotlib.pyplot as plt

def analyze_one_file(filepath):
    """
    1) Load time and COM-MSD from 'msd_per.txt'.
    2) Numerically differentiate MSD(t) w.r.t. time using np.gradient.
    3) Divide by 6 to get D(t) for a 3D system.
    4) Plot D(t) on linear axes.
    5) Save the figure in the same directory as the input file.
    """

    #Load data (skip lines starting with '#')
    data = np.loadtxt(filepath, comments='#')
    # 7: msd_com (the center-of-mass MSD) - carefully check what each column means
    time = data[:, 0]
    msd_com = data[:, 7] 

    # MSD gradient w.r.t. time
    dmsd_dt = np.gradient(msd_com, time)

    # D(t) = (1/6) * d(MSD)/dt in 3D
    D_t = dmsd_dt / 6.0

    # Plot D(t) linear scale
    fig, ax = plt.subplots(figsize=(6,4))
    ax.plot(time, D_t, label="D(t)", color="blue")
    ax.set_xlabel("Time")
    ax.set_ylabel("D(t)")
    ax.legend()

    # Save figure
    out_dir = os.path.dirname(filepath)
    base = os.path.splitext(os.path.basename(filepath))[0]
    out_png = os.path.join(out_dir, f"{base}_D_preview.png")
    fig.tight_layout()
    plt.savefig(out_png, dpi=150)
    plt.close(fig)

    print(f"Saved {out_png}")

def main():
    import argparse
    parser = argparse.ArgumentParser(
        description="Compute D(t) from msd_per.txt by differentiating the COM MSD."
    )
    parser.add_argument("files", nargs="+", help="Up to 5 msd_per.txt files.")
    args = parser.parse_args()

    # Limit to 5 filepaths
    filepaths = args.files[:5]

    # Process each file in turn
    for fp in filepaths:
        print(f"\nAnalyzing {fp} ...")
        analyze_one_file(fp)
        print(f"Done with {fp}\n{'-'*40}")

if __name__ == "__main__":
    main()
