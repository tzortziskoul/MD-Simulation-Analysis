#!/usr/bin/env python3

import sys
import os
import numpy as np
import matplotlib.pyplot as plt

# Hardcoded fitting region here:
fit_t_min = 20000  
fit_t_max = 30000  


def analyze_relaxation(filepath, rg_squared):
    """
    1) Load 'time' and COM MSD from 'per_msd.txt' .
    2) Differentiate MSD(t) -> D(t) = 1/6 d(MSD)/dt.
    3) Average D(t) in [fit_t_min, fit_t_max] to get D_fit.
    4) Compute tau_relax = rg_squared / D_fit.
    5) Plot D(t), plus a horizontal line at D_fit in that range.
    6) Save a text file with D_fit, rg_squared, tau_relax.
    7) Save the figure in the same dir as the input file.
    """

    data = np.loadtxt(filepath, comments='#')
    time     = data[:, 0]
    msd_com  = data[:, 7]  

    # Compute derivative
    dmsd_dt = np.gradient(msd_com, time)
    D_t = dmsd_dt / 6.0  # factor=6 in 3D

    # Identify indices in the fitting region
    in_fit_region = (time >= fit_t_min) & (time <= fit_t_max)
    if not np.any(in_fit_region):
        print(f"No data points in the fit range [{fit_t_min}, {fit_t_max}]!")
        return

    # Compute average D in that region
    D_fit = np.mean(D_t[in_fit_region])

    # Compute relaxation time: tau_relax = rg^2 / D_fit
    tau_relax = rg_squared / D_fit

    # Save a results file in the same directory
    out_dir = os.path.dirname(filepath)
    base = os.path.splitext(os.path.basename(filepath))[0]
    out_txt = os.path.join(out_dir, f"{base}_relaxation.txt")
    with open(out_txt, 'w') as f:
        f.write("# Rg^2, D_fit, tau_relax\n")
        f.write(f"{rg_squared:.6g}  {D_fit:.6g}  {tau_relax:.6g}\n")
    print(f"Saved relaxation data to {out_txt}")

    # 6) Plot: D(t) vs time
    fig, ax = plt.subplots(figsize=(6,4))
    ax.plot(time, D_t, label="D(t)", color="blue")
    ax.set_xlabel("Time")
    ax.set_ylabel("D(t)")

    # Horizontal line at D_fit, only highlight in the fit region
    ax.hlines(D_fit,fit_t_min, fit_t_max, color="red", linestyle="-",
               label=f"D_fit = {D_fit:.6g} (fit range)")

    # Optionally highlight the region on the time axis
    ax.axvspan(fit_t_min, fit_t_max, color='green', alpha=0.1,
               label=f"Fit region [{fit_t_min}, {fit_t_max}]")

    ax.legend()
    fig.tight_layout()

    out_png = os.path.join(out_dir, f"{base}_relaxation_plot.png")
    plt.savefig(out_png, dpi=150)
    plt.close(fig)

    print(f"Saved relaxation figure: {out_png}")
    print(f"Computed D_fit = {D_fit:.6g}, Rg^2 = {rg_squared:.3g}, tau_relax = {tau_relax:.6g}")


def main():
    import argparse
    parser = argparse.ArgumentParser(
        description="Compute a relaxation time from D(t) = d(MSD_com)/dt / 6, using a fit region."
    )
    parser.add_argument("filepath", help="Path to the msd_per.txt file")
    parser.add_argument("rg_squared", type=float, help="Value of Rg^2 for this simulation")
    args = parser.parse_args()

    analyze_relaxation(args.filepath, args.rg_squared)

if __name__ == "__main__":
    main()
