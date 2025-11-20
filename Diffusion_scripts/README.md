# Diffusion Analysis

Analysis tools for computing diffusion coefficients and relaxation times from molecular dynamics simulations.

## Overview

This module contains scripts for analyzing particle diffusion in molecular dynamics simulations, with a focus on polymer systems and complex fluids.

## Scripts

### `calculate_relaxation_time.py`
Computes polymer relaxation time from MSD data by:
- Loading COM MSD from trajectory analysis
- Computing time-dependent diffusion coefficient D(t)
- Averaging D(t) over a specified time window
- Calculating relaxation time: τ_relax = Rg² / D_fit

**Usage:**
```python
python calculate_relaxation_time.py <msd_file> <rg_squared>
```

### `plot_D(t)_preview.py`
Visualizes the time-dependent diffusion coefficient D(t) with fitting regions highlighted.

### `ML.ipynb`
Jupyter notebook for machine learning-based analysis of diffusion patterns and relaxation behavior.

## Key Features

- **Numerical Differentiation**: Gradient-based calculation of d(MSD)/dt
- **Time Window Fitting**: Configurable fitting regions for robust statistics
- **Visualization**: Automated plotting of diffusion coefficients
- **Data Export**: Text file output with computed parameters

## Output Files

- `diffusion.txt`: Time series of D(t) values
- `D_preview.png`: Visualization of diffusion coefficient vs. time
- Relaxation time statistics

