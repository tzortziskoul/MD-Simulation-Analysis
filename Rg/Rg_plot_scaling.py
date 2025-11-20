import numpy as np
import matplotlib.pyplot as plt

## What this script does is take data for multiple chain lengths and fits a line with the best slope to the data.
## This script does not calculate Rg^2 from a GSD file, it only plots the data that is already calculated.
## To use it, one must have stats from a gsd file for each chain length, or must have already calculated average Rg^2 from multiple files, along with their standard errors etc.

# 1) Rg^2 data from replicas
# Data for N = 50

Rg2_30 = np.array([8.15])
Rg2_50 = np.array([20.46])
# Data for N = 100
Rg2_100 = np.array([55.96])
# Data for N = 200
Rg2_200 = np.array([121.37])

# 2) Compute the average Rg^2 and its standard error, then compute Rg = sqrt(<Rg^2>), propagating the error.
n30 = len(Rg2_30)
Rg2_30_avg = np.mean(Rg2_30)
Rg2_30_std = np.std(Rg2_30,ddof=1) / np.sqrt(n30)
Rg_30_avg = np.sqrt(Rg2_30_avg)
Rg_30_err = Rg2_30_std / (2 * Rg_30_avg)

# For N = 50:
n50 = len(Rg2_50)
Rg2_50_avg = np.mean(Rg2_50)
Rg2_50_std = np.std(Rg2_50, ddof=1) / np.sqrt(n50)  # Standard error of the mean
Rg_50_avg = np.sqrt(Rg2_50_avg)
Rg_50_err = Rg2_50_std / (2 * Rg_50_avg)  # Error propagation

# For N = 100:
n100 = len(Rg2_100)
Rg2_100_avg = np.mean(Rg2_100)
Rg2_100_std = np.std(Rg2_100, ddof=1) / np.sqrt(n100)
Rg_100_avg = np.sqrt(Rg2_100_avg)
Rg_100_err = Rg2_100_std / (2 * Rg_100_avg)

# For N = 200:
n200 = len(Rg2_200)
Rg2_200_avg = np.mean(Rg2_200)
Rg2_200_std = np.std(Rg2_200, ddof=1) / np.sqrt(n200)
Rg_200_avg = np.sqrt(Rg2_200_avg)
Rg_200_err = Rg2_200_std / (2 * Rg_200_avg)

# Store into arrays for plotting
N = np.array([30, 50, 100, 200], dtype=float)
Rg_avg = np.array([Rg_30_avg, Rg_50_avg, Rg_100_avg, Rg_200_avg])
Rg_std = np.array([Rg_30_err, Rg_50_err, Rg_100_err, Rg_200_err])

# 3) Range of N to plot the scaling lines
N_theory = np.linspace(20, 200, 200)

# 4) Compute prefactors so that both lines pass exactly through the (N=50, Rg=Rg_50_avg) point.
A_05 = Rg_avg[0] / (100 ** 0.5)  # For Rg ~ N^0.5
A_06 = Rg_avg[0] / (100 ** 0.6)  # For Rg ~ N^0.6

# Compute the theoretical scaling lines
Rg_05 = A_05 * (N_theory ** 0.5)
Rg_06 = A_06 * (N_theory ** 0.6)

#
# 5) Create plot
plt.figure(figsize=(6, 4))

# Simulation data: line + markers + error bars
plt.errorbar(N, Rg_avg, yerr=Rg_std, fmt='o-', capsize=5,
             label='Simulation (Avg $R_{g}$)', color='C0', markersize=8)

# Scaling lines
plt.plot(N_theory, Rg_05, '-', label=r'$R_{g} \sim N^{0.5}$', color='C1', linewidth=2)
plt.plot(N_theory, Rg_06, '--', label=r'$R_{g} \sim N^{0.6}$', color='C2', linewidth=2)
plt.xscale("log")
plt.yscale("log")
# 6) Axis labels, legend
plt.xlabel('Polymer Length (N)')
plt.ylabel(r'$R_{g}$')
plt.legend()

plt.tight_layout()
plt.savefig("Rg_plus_scaling.png", dpi=300)
plt.show()
