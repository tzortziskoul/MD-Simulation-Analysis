#!/usr/bin/env python3
import argparse
import numpy as np
import gsd.hoomd
import os
import matplotlib.pyplot as plt
import math
from textwrap import wrap

def radial_pdf_harmonic(r, k, kT, r0=0.0):
    """
    1D Gaussian PDF (mean r0, variance sigma^2 = kT/k), restricted to r >= 0.

        P_full(r) = sqrt(k / (2π kT)) * exp( - k (r - r0)^2 / (2 kT) )

    We return the *positive-only* part normalized over [0, ∞):
        P_pos(r) = P_full(r) / A_pos  for r >= 0
                   0                  for r < 0

    where A_pos = ∫_0^∞ P_full(r) dr = Φ(r0 / sigma)
    and Φ is the standard normal CDF.
    """
    r = np.asarray(r, dtype=float)

    # Full Gaussian (on R), parameterized by k and kT
    coef = math.sqrt(k / (2.0 * math.pi * kT))
    pdf_full = coef * np.exp(-0.5 * (k / kT) * (r - r0)**2)

    # Normalize to area 1 over r in [0, ∞)
    sigma = math.sqrt(kT / k)
    A_pos = 0.5 * (1.0 + math.erf((r0 / sigma) / math.sqrt(2.0)))  # Φ(r0/sigma)
    if A_pos <= 0.0:
        # Safeguard for degenerate inputs
        A_pos = 1.0

    pdf_pos = np.where(r >= 0.0, pdf_full / A_pos, 0.0)
    return pdf_pos

def mic_z(dz, Lz):
    """Minimum-image convention along z only (maps to (-Lz/2, Lz/2])."""
    return dz - Lz * np.round(dz / Lz)

def main():
    parser = argparse.ArgumentParser(
        description="Bond length distribution (bounce-back in x,y; PBC only in z) with Maxwell–Boltzmann overlay."
    )
    parser.add_argument("-i", "--input", required=True, help="Input GSD file")
    parser.add_argument("-s", "--start_frame", type=int, default=0, help="First frame to process")
    parser.add_argument("-e", "--end_frame",   type=int, default=-1, help="Last frame to process (-1 = last)")
    parser.add_argument("-b", "--bins", type=int, default=100, help="Number of histogram bins")
    parser.add_argument("--xmax", type=float, default=None, help="Optional x-axis maximum")
    parser.add_argument("--savefig", type=str, default=None, help="Optional path to save the figure (e.g. plot.png)")
    # Theoretical parameters (your requested values are defaults)
    parser.add_argument("--k", type=float, default=1.46e-4, help="Harmonic spring constant")
    parser.add_argument("--kT", type=float, default=1.0, help="Thermal energy k_B T")
    parser.add_argument("--r0", type=float, default=0.0, help="Equilibrium bond length (default 0.0)")
    args = parser.parse_args()

    # --- Read bonds (assumed constant) from first frame ---
    with gsd.hoomd.open(args.input, 'r') as traj:
        nframes = len(traj)
        if nframes == 0:
            raise RuntimeError("Empty trajectory.")
        end_frame = nframes - 1 if args.end_frame < 0 else min(args.end_frame, nframes - 1)

        first = traj[0]
        bonds = first.bonds.group  # (Nbonds, 2)
        if bonds is None or len(bonds) == 0:
            raise RuntimeError("No bonds found in the first frame.")

        all_r = []

        for f in range(args.start_frame, end_frame + 1):
            fr = traj[f]
            pos = fr.particles.position  # (N,3)
            Lx, Ly, Lz = fr.configuration.box[:3]

            i_idx = bonds[:, 0]
            j_idx = bonds[:, 1]
            dv = pos[j_idx] - pos[i_idx]        # raw displacement

            # Only z is periodic: apply MIC in z
            dz = mic_z(dv[:, 2], Lz)
            dv[:, 2] = dz
            # x,y have bounce-back boundaries (no MIC)

            r = np.linalg.norm(dv, axis=1)
            all_r.append(r)

    rdata = np.concatenate(all_r).astype(float)
    if rdata.size == 0:
        raise RuntimeError("No bond lengths collected.")

    # --- Histogram (raw counts) ---
    counts, edges = np.histogram(rdata, bins=args.bins)
    centers = 0.5 * (edges[:-1] + edges[1:])
    dr = edges[1] - edges[0]

    fig, ax = plt.subplots(constrained_layout=True)
    ax.bar(centers, counts, width=dr, edgecolor='black', alpha=0.65, label="Bond lengths (counts)")

    # --- Theoretical overlay (positive-only Gaussian, normalized on [0, ∞)) ---
    sigma = math.sqrt(args.kT / args.k)
    N = rdata.size

    # Plot theory on a fine grid up to a practical tail cutoff (~6σ beyond r0)
    right = args.xmax if args.xmax is not None else max(edges[-1], args.r0 + 6.0 * sigma)
    right = max(right, 0.0)  # ensure non-negative
    r_plot = np.linspace(0.0, right, 2000)
    pdf_plot = radial_pdf_harmonic(r_plot, k=args.k, kT=args.kT, r0=args.r0)
    expected_counts_plot = pdf_plot * N * dr
    ax.plot(r_plot, expected_counts_plot, linewidth=2.0, color='red',
            label=f"Theory - k={args.k:g}, kT={args.kT:g}, r0={args.r0:g}")

    # --- Axes / cosmetics ---
    plt.xlabel("Bond length r")
    plt.ylabel("Counts")
    plt.ylim(0,150000)
    if args.xmax is not None:
        plt.xlim(0.0, args.xmax)
    else:
        xmax_data = max(edges[-1], np.percentile(rdata, 99.5))
        xmax_theory = args.r0 + 6.0 * sigma
        plt.xlim(0.0, 1.1 * max(xmax_data, xmax_theory))
    plt.title("Bond Length Distribution vs Boltzmann Distribution")
    leg = ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02),
                    ncol=2, frameon=False)
    plt.legend()
    plt.tight_layout()

    if args.savefig:
        plt.savefig(args.savefig, dpi=200)
    plt.show()

if __name__ == "__main__":
    main()
