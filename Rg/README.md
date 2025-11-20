# Radius of Gyration Analysis

Comprehensive tools for analyzing polymer radius of gyration (Rg) from molecular dynamics trajectories.

## Overview

The radius of gyration is a key measure of polymer size and conformation. This module provides various analysis methods for computing Rg statistics, scaling behavior, and time-dependent properties.

## Scripts

### `rg_stats.py`
Main analysis script for computing Rg statistics:
- Identifies polymer chains from bond connectivity
- Computes Rg for each chain at each frame
- Calculates time-averaged statistics
- Handles periodic boundary conditions

**Key Features:**
- Unwrapped coordinates for accurate calculations
- Chain identification via connected components
- Statistical analysis with mean and standard deviation

### `rg_stats_window.py`
Sliding window analysis for time-dependent Rg properties:
- Computes Rg over configurable time windows
- Tracks temporal evolution of polymer size
- Useful for non-equilibrium systems

### `calc_Rg_antonia.py`
Specialized Rg calculation with gyration tensor analysis:
- Computes full gyration tensor
- Analyzes shape anisotropy via eigenvalues
- Calculates shape ratios (prolate/oblate)

### `Rg_plot_scaling.py`
Visualization and scaling law analysis:
- Plots Rg vs. chain length
- Verifies Flory scaling: Rg ~ N^ν
- Fits scaling exponents

## Scientific Background

The radius of gyration is defined as:
```
Rg² = (1/N) Σᵢ (rᵢ - r_cm)²
```

where r_cm is the center of mass. For ideal chains, Rg ~ N^0.5, while for self-avoiding walks, Rg ~ N^0.588.

## Output Files

- `Rg_analysis.txt`: Time series of average Rg²
- `Rg_vs_time.png`: Temporal evolution plots
- Statistical summaries with final values

