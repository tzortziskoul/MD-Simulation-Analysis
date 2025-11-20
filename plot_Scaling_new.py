import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

# Data: chain lengths and corresponding Rg^2 values with uncertainties
N = np.array([30, 50, 100, 200])
Rg2 = np.array([4.55, 8.24, 17.47, 36.58])
Rg2_std = np.array([0.041, 0.09, 0.25, 0.66])

# Convert Rg^2 to Rg and propagate uncertainties:
Rg = np.sqrt(Rg2)
Rg_std = 0.5 / Rg * Rg2_std  # propagation: d(sqrt(x))/dx = 1/(2sqrt(x))

# Define the scaling law for Rg: Rg = A * N^nu
def scaling_law(N, A, nu):
    return A * N**nu

# Free fit (both A and nu free)
popt, pcov = curve_fit(scaling_law, N, Rg, sigma=Rg_std, absolute_sigma=True)
A_fit, nu_fit = popt

# Constrained fit: force nu = 0.5
weights = 1.0 / (Rg_std**2)
A_fixed = np.sum((N**0.5) * Rg * weights) / np.sum((N**0.5)**2 * weights)

# Generate smooth data for plotting the fits:
N_fit = np.linspace(30, 200, 100)
Rg_fit_free = scaling_law(N_fit, A_fit, nu_fit)
Rg_fit_fixed = A_fixed * N_fit**0.5

# Create the log-log plot
plt.figure(figsize=(8, 6))
plt.errorbar(N, Rg, yerr=Rg_std, fmt='o', label='Data', capsize=5)
plt.plot(N_fit, Rg_fit_free, '-', label=f'Free Fit: $R_g = {A_fit:.3f}N^{{{nu_fit:.3f}}}$')
plt.plot(N_fit, Rg_fit_fixed, '--', label=f'Fixed Fit (nu=0.5): $R_g = {A_fixed:.3f}N^{{0.5}}$')

plt.xscale('log')
plt.yscale('log')
plt.xlabel("Chain length, N (log scale)")
plt.ylabel("$R_g$ (log scale)")
plt.title("Log–Log Plot: Scaling Fit for $R_g$ vs. N")
plt.legend()
plt.grid(True, which="both", ls="--")
plt.savefig("scaling_fit.png")
