#!/usr/bin/env python3
import argparse
import numpy as np
import gsd.hoomd
import matplotlib.pyplot as plt

def radial_pdf_harmonic(r, k, kT, r0=0.0):
    """Normalized 3D radial PDF for a harmonic bond at temperature kT.
       Returns a unit-area PDF over r >= 0.
    """
    beta = 1.0 / float(kT)
    r = np.asarray(r, dtype=float)

    if abs(r0) < 1e-15:
        # closed form for r0 = 0 (Maxwell form)
        coef = (beta * k / (2.0 * np.pi)) ** 1.5
        return 4.0 * np.pi * coef * r**2 * np.exp(-0.5 * beta * k * r**2)

    # generic (shifted) case: normalize numerically on the provided grid
    unnorm = r**2 * np.exp(-0.5 * beta * k * (r - r0)**2)
    Z = np.trapz(unnorm, r)
    return unnorm / Z if Z > 0 else unnorm

def main():
    parser = argparse.ArgumentParser(description="Compute bond length distribution for multiple linear chains, with Maxwellian overlay.")
    parser.add_argument("-i", "--input", required=True, help="Input GSD file")
    parser.add_argument("-s", "--start_frame", type=int, default=0, help="First frame to process")
    parser.add_argument("-e", "--end_frame",   type=int, default=-1, help="Last frame to process (-1 = last)")
    parser.add_argument("-b", "--bins", type=int, default=100, help="Number of histogram bins")
    parser.add_argument("--xmax", type=float, default=None, help="Optional x-axis max for the plot")
    parser.add_argument("--density", action="store_true", help="Plot histogram as probability density instead of raw counts")

    # Maxwell / harmonic PDF parameters
    parser.add_argument("--k", type=float, default=0.000499, help="Harmonic spring constant")
    parser.add_argument("--kT", type=float, default=1.0, help="Thermal energy k_B T")
    parser.add_argument("--r0", type=float, default=0.0, help="Equilibrium bond length (default 0.0 = Maxwell)")
    args = parser.parse_args()

    # --- Load trajectory ---
    with gsd.hoomd.open(args.input, 'r') as traj:
        nframes = len(traj)
        end_frame = nframes - 1 if args.end_frame < 0 else min(args.end_frame, nframes - 1)

        # identify chains from bonds in the first frame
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

        # collect all bond lengths across frames
        all_bond_lengths = []
        for frame_idx in range(args.start_frame, end_frame + 1):
            frame = traj[frame_idx]
            Lx, Ly, Lz = frame.configuration.box[:3]
            pos_wrapped = frame.particles.position
            img_flags   = frame.particles.image

            # unwrap z only, keep x and y wrapped
            pos_unwrapped = pos_wrapped + img_flags * np.array([0.0, 0.0, Lz], dtype=float)

            # accumulate bond lengths j -> j+1 within each chain
            for i in range(len(chain_starts) - 1):
                start_idx = chain_starts[i]
                end_idx   = chain_starts[i+1]
                # vectorized consecutive differences for speed
                seg = pos_unwrapped[start_idx:end_idx]
                if len(seg) >= 2:
                    dv = seg[1:] - seg[:-1]
                    # NOTE: if bonds can cross x/y boundaries, you may want minimum-image in x/y here.
                    all_bond_lengths.extend(np.linalg.norm(dv, axis=1))

    all_bond_lengths = np.asarray(all_bond_lengths, dtype=float)
    if all_bond_lengths.size == 0:
        raise RuntimeError("No bond lengths collected. Check chain parsing or frame range.")

    # --- Histogram ---
    num_bins = args.bins
    if args.density:
        hist, bin_edges = np.histogram(all_bond_lengths, bins=num_bins, density=True)
    else:
        hist, bin_edges = np.histogram(all_bond_lengths, bins=num_bins)

    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    width = bin_edges[1] - bin_edges[0]

    plt.figure()
    if args.density:
        plt.bar(bin_centers, hist, width=width, edgecolor='black', alpha=0.6, label="Histogram (density)")
    else:
        plt.bar(bin_centers, hist, width=width, edgecolor='black', alpha=0.6, label="Histogram (counts)")

    # --- Maxwell / harmonic radial PDF overlay ---
    overlay_done = False
    label_extra = []

    # If k & kT are provided, use them directly.
    if args.k is not None and args.kT is not None:
        pdf = radial_pdf_harmonic(bin_centers, k=args.k, kT=args.kT, r0=args.r0)
        label_extra.append(f"k={args.k:g}, kT={args.kT:g}, r0={args.r0:g}")
        overlay_done = True

    # Otherwise, if r0 ~ 0, auto-estimate beta*k from <r^2> = 3/(beta*k).
    elif abs(args.r0) < 1e-12:
        mean_r2 = float(np.mean(all_bond_lengths**2))
        if mean_r2 > 0:
            alpha = 3.0 / mean_r2  # alpha = beta * k
            # Use kT=1, k=alpha since only the product matters at r0=0
            pdf = radial_pdf_harmonic(bin_centers, k=alpha, kT=1.0, r0=0.0)
            label_extra.append("auto-fit (r0=0): βk≈{:.4g}".format(alpha))
            overlay_done = True

    # Plot the overlay either as unit-area PDF (if density) or scaled to counts
    if overlay_done:
        if args.density:
            plt.plot(bin_centers, pdf, linewidth=2.0,
                     label="Harmonic radial PDF" + (f" ({', '.join(label_extra)})" if label_extra else ""))
        else:
            # scale the unit-area PDF to expected bin counts: N * Δr * pdf(r)
            N = all_bond_lengths.size
            plt.plot(bin_centers, pdf * N * width, linewidth=2.0,
                     label="Harmonic radial PDF (scaled)" + (f" ({', '.join(label_extra)})" if label_extra else ""))
    else:
        # No overlay because parameters were missing and r0 != 0
        pass

    # --- Plot cosmetics ---
    plt.xlabel("Bond length r")
    plt.ylabel("Counts" if not args.density else "Probability density")
    if args.xmax is not None:
        plt.xlim(0.0, args.xmax)
    else:
        # a tidy auto-limit with a small headroom
        xmax = max(bin_edges[-1], np.percentile(all_bond_lengths, 99.5))
        plt.xlim(0.0, 1.02 * xmax)
    plt.title("Bond Length Distribution" + (" (density)" if args.density else " (raw counts)"))
    plt.legend()
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    main()
