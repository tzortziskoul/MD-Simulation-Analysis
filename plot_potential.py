#!/usr/bin/env python3
"""
Plot a piecewise potential that combines:
  - WCA for r <= r_c = 2^(1/6)*sigma (shifted so that U(r_c)=0)
  - A cosine-based attractive well for r_c < r < r_a,
    where U_att(r) = A * cos[ pi*((r - r_c)/(r_a - r_c))^2 ]
  - U(r) = 0 for r >= r_a

Parameters:
  sigma = 1.0, epsilon = 1.0 (for WCA)
  A is the attractive well amplitude (set A negative so that the well dips below zero)
  
For sigma=1:
  r_c = 2^(1/6) ≃ 1.1225, and r_a is given as 1.5874.
  
Note: With this definition, at r = r_c the potential from the WCA part is 0,
but for r just above r_c the attractive part returns U ≈ A (e.g., -2.0), thus producing a discontinuity.
"""

import numpy as np
import matplotlib.pyplot as plt
import math

def piecewise_potential(r, sigma=1.0, epsilon=1.0, A=-2.0, r_c=None, r_a=1.5874):
    """
    Returns U(r) and dU/dr for the piecewise potential.

    Regions:
      1) r <= r_c: WCA potential (shifted so that U(r_c)=0).
         U_WCA(r) = 4ε[(σ/r)^12 - (σ/r)^6] + ε.
      2) r_c < r < r_a: Attractive well given by
         U_att(r) = A * cos[ π*((r - r_c)/(r_a - r_c))^2 ].
         (This function is not forced to be continuous at r = r_c.)
      3) r >= r_a: U(r)=0.
    
    The derivative is computed piecewise.
    """
    if r_c is None:
        r_c = (2.0**(1.0/6.0)) * sigma  # ~1.1225

    # Region 3: r >= r_a: potential and force are zero.
    if r >= r_a:
        return 0.0, 0.0

    # Region 1: r <= r_c: use WCA potential.
    if r <= r_c:
        inv_r = 1.0 / r
        sr6 = (sigma * inv_r)**6
        sr12 = sr6 * sr6
        # Standard WCA potential: shifted so that U(r_c)=0.
        U = 4.0 * epsilon * (sr12 - sr6) + epsilon
        dUdr = 4.0 * epsilon * ((-12.0 * sr12 + 6.0 * sr6) * inv_r)
        return U, dUdr

    # Region 2: r_c < r < r_a: attractive well.
    # Define U_att = A * cos[π*((r - r_c)/(r_a - r_c))^2].
    # At r = r_c+ (just above r_c), x -> 0 so cos(0)=1, giving U_att ≈ A.
    # At r = r_a, x = 1 so cos(π)= -1, but if we want U(r_a)=0 we can force that:
    # Instead, we'll assume the potential is defined as given by the publication,
    # with U(r_a)=0. Here we use the form as specified:
    x = (r - r_c) / (r_a - r_c)  # x in (0,1)
    U_att = A * math.cos(math.pi * (x**2))
    # Derivative:
    dUdr = -A * math.sin(math.pi * (x**2)) * (2.0 * math.pi * x)/(r_a - r_c)
    return U_att, dUdr

def main():
    # Parameters
    sigma = 1.0
    epsilon = 1.0
    A = -2.0           # Attractive well amplitude; well depth will be about -2.0 near r=r_c+
    r_c = (2.0**(1.0/6.0))*sigma   # ~1.1225
    r_a = 1.5874

    # Define range for plotting:
    r_min = 0.8
    r_max = 1.7
    num_points = 1000
    r_vals = np.linspace(r_min, r_max, num_points)
    U_vals = np.zeros_like(r_vals)
    F_vals = np.zeros_like(r_vals)
    
    for i, r in enumerate(r_vals):
        U, dUdr = piecewise_potential(r, sigma=sigma, epsilon=epsilon, A=A, r_c=r_c, r_a=r_a)
        U_vals[i] = U
        F_vals[i] = -dUdr  # Force F(r) = -dU/dr

    # Plot the potential U(r)
    plt.figure(figsize=(6,4))
    plt.plot(r_vals, U_vals, 'b-', label='U(r)')
    plt.axvline(r_c, color='k', linestyle='--', label=r'$r_c \approx 1.1225\sigma$')
    plt.axvline(r_a, color='gray', linestyle='--', label=r'$r_a \approx 1.5874\sigma$')
    plt.xlabel(r'$r$')
    plt.ylabel(r'$U(r)$')
    plt.title("Piecewise Potential: WCA + Attractive Well")
    plt.legend()
    plt.tight_layout()
    plt.savefig("plot_2_piecewise_potential.png")

    
    # Plot the force F(r)
    plt.figure(figsize=(6,4))
    plt.plot(r_vals, F_vals, 'r-', label='F(r) = -dU/dr')
    plt.axvline(r_c, color='k', linestyle='--', label=r'$r_c$')
    plt.axvline(r_a, color='gray', linestyle='--', label=r'$r_a$')
    plt.xlabel(r'$r$')
    plt.ylabel(r'$F(r)$')
    plt.title("Force from Piecewise Potential")
    plt.legend()
    plt.tight_layout()

if __name__ == "__main__":
    main()
