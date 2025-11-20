#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from tabulate import tabulate

def main():
    # -----------------------------
    # 1) Define raw data
    # -----------------------------
    # Chain lengths
    N = np.array([30, 50, 100, 200], dtype=float)

    # HOOMD 2: <Rg^2> and standard deviations
    rg2_hoomd2 = np.array([  8.089,   20.55,   57.53,  124.59], dtype=float)
    err2_hoomd2 = np.array([ 0.062325459, 0.22122373, 1.341470551, 0.854119677 ], dtype=float)

    # HOOMD 5: <Rg^2> and standard deviations
    rg2_hoomd5 = np.array([  8.1575, 20.4892,  56.23,  127.42], dtype=float)
    err2_hoomd5 = np.array([ 0.06,   0.16,     0.47,    1.32 ], dtype=float)

    # -----------------------------
    # 2) Compute Rg = sqrt(<Rg^2>)
    #    and propagate uncertainties
    # -----------------------------
    # Rg = sqrt(rg2), so d(Rg) ~ d(rg2) / (2*sqrt(rg2))
    rg_hoomd2 = np.sqrt(rg2_hoomd2)
    rg_hoomd5 = np.sqrt(rg2_hoomd5)
    err_rg_hoomd2 = err2_hoomd2 / (2.0 * rg_hoomd2)
    err_rg_hoomd5 = err2_hoomd5 / (2.0 * rg_hoomd5)

    # -----------------------------
    # 3) Define a power-law function
    #    Rg(N) = b * N^nu
    # -----------------------------
    def power_law(N, b, nu):
        return b * (N**nu)

    # -----------------------------
    # 4) Fit each data set
    #    to Rg = b N^nu
    # -----------------------------
    # Initial guesses for [b, nu]
    p0 = [0.2, 0.5]

    popt2, pcov2 = curve_fit(power_law, N, rg_hoomd2, p0=p0, sigma=err_rg_hoomd2, absolute_sigma=True)
    popt5, pcov5 = curve_fit(power_law, N, rg_hoomd5, p0=p0, sigma=err_rg_hoomd5, absolute_sigma=True)

    b2, nu2 = popt2
    b5, nu5 = popt5

    # Calculate uncertainties of fitted parameters from the covariance
    perr2 = np.sqrt(np.diag(pcov2))
    perr5 = np.sqrt(np.diag(pcov5))
    db2, dnu2 = perr2
    db5, dnu5 = perr5

    # -----------------------------
    # 5) Prepare data for tables
    # -----------------------------
    # Combine everything in a single table for HOOMD 2 vs HOOMD 5
    # Columns: N, <Rg^2>_2, err, Rg_2, err, <Rg^2>_5, err, Rg_5, err
    table_data = []
    for i in range(len(N)):
        table_data.append([
            f"{int(N[i])}",
            f"{rg2_hoomd2[i]:.4f}",
            f"{err2_hoomd2[i]:.4f}",
            f"{rg_hoomd2[i]:.4f}",
            f"{err_rg_hoomd2[i]:.4f}",
            f"{rg2_hoomd5[i]:.4f}",
            f"{err2_hoomd5[i]:.4f}",
            f"{rg_hoomd5[i]:.4f}",
            f"{err_rg_hoomd5[i]:.4f}",
        ])

    headers = [
        "N",
        "<Rg^2>_H2", "err^2_H2", "Rg_H2", "err_H2",
        "<Rg^2>_H5", "err^2_H5", "Rg_H5", "err_H5"
    ]

    # -----------------------------
    # 6) Print the tables/results
    # -----------------------------
    print("\n=== Radius of Gyration Results ===")
    print(tabulate(table_data, headers=headers))

    print("\n=== Power-Law Fit Results ===")
    print(f"HOOMD 2: Rg = b * N^nu -> b = {b2:.5f} ± {db2:.5f}, nu = {nu2:.5f} ± {dnu2:.5f}")
    print(f"HOOMD 5: Rg = b * N^nu -> b = {b5:.5f} ± {db5:.5f}, nu = {nu5:.5f} ± {dnu5:.5f}")

    # -----------------------------
    # 7) Produce and save plots
    # -----------------------------
    # 7a) Plot of <Rg^2> vs N with error bars
    plt.figure(figsize=(6,4))
    plt.errorbar(N, rg2_hoomd2, yerr=err2_hoomd2, fmt='o-', label='HOOMD 2')
    plt.errorbar(N, rg2_hoomd5, yerr=err2_hoomd5, fmt='s--', label='HOOMD 5')
    plt.xlabel("Chain Length N")
    plt.ylabel(r"$\langle R_g^2 \rangle$")
    plt.title("<Rg^2> vs. N")
    plt.legend()
    plt.tight_layout()
    plt.savefig("Rg2_vs_N.png", dpi=300)
    plt.close()

    # 7b) Plot of Rg vs N with error bars
    plt.figure(figsize=(6,4))
    plt.errorbar(N, rg_hoomd2, yerr=err_rg_hoomd2, fmt='o-', label='HOOMD 2')
    plt.errorbar(N, rg_hoomd5, yerr=err_rg_hoomd5, fmt='s--', label='HOOMD 5')
    plt.xlabel("Chain Length N")
    plt.ylabel(r"$R_g = \sqrt{\langle R_g^2 \rangle}$")
    plt.title("Rg vs. N")
    plt.legend()
    plt.tight_layout()
    plt.savefig("Rg_vs_N.png", dpi=300)
    plt.close()

    # 7c) Log-log plot of Rg vs N with best-fit lines
    plt.figure(figsize=(6,4))
    plt.errorbar(N, rg_hoomd2, yerr=err_rg_hoomd2, fmt='o', label='HOOMD 2 data')
    plt.errorbar(N, rg_hoomd5, yerr=err_rg_hoomd5, fmt='s', label='HOOMD 5 data')

    # Make a finer grid for plotting fit lines
    N_fit = np.linspace(min(N)*0.9, max(N)*1.1, 200)
    Rg_fit2 = power_law(N_fit, b2, nu2)
    Rg_fit5 = power_law(N_fit, b5, nu5)

    plt.plot(N_fit, Rg_fit2, 'b--', label=f"HOOMD 2 fit: b={b2:.3f}, nu={nu2:.3f}")
    plt.plot(N_fit, Rg_fit5, 'r--', label=f"HOOMD 5 fit: b={b5:.3f}, nu={nu5:.3f}")

    plt.xscale('log')
    plt.yscale('log')
    plt.xlabel("Chain Length N (log scale)")
    plt.ylabel(r"$R_g$ (log scale)")
    plt.title("Log-Log: Rg vs. N")
    plt.legend()
    plt.tight_layout()
    plt.savefig("Rg_vs_N_loglog.png", dpi=300)
    plt.close()

    print("\nPlots saved as:")
    print("  Rg2_vs_N.png")
    print("  Rg_vs_N.png")
    print("  Rg_vs_N_loglog.png")
    print("\nDone.")

if __name__ == "__main__":
    main()
