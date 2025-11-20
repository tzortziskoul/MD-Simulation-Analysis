# Order Parameters Analysis

Tools for computing Steinhardt order parameters and analyzing crystal structure in molecular systems.

## Overview

Order parameters quantify the local structural order around particles, enabling identification of crystal phases, liquid-crystal transitions, and amorphous regions.

## Scripts

### `order_parameters_4_6_gsd.py`
Computes Steinhardt order parameters q4 and q6:
- **q4**: Detects cubic/tetrahedral order
- **q6**: Detects hexagonal/icosahedral order
- Both averaged and non-averaged versions
- Saves results to GSD file for further analysis

**Usage:**
```python
from analyze import Analyzer
analyzer = Analyzer('trajectory.gsd')
analyzer.order_parameters(job, output='stein.gsd')
```

### `order_parameters_histogram_plot.py`
Visualizes order parameter distributions:
- Histograms of q4 and q6 values
- Identification of crystalline vs. amorphous regions
- Threshold-based classification

### `order_parameters_scatter_plot.py`
Scatter plot analysis:
- q4 vs. q6 scatter plots
- Cluster identification
- Phase separation visualization

## Scientific Background

Steinhardt order parameters are defined as:
```
q_l = [4π/(2l+1) Σₘ |q_lm|²]^(1/2)
```

where q_lm are spherical harmonics coefficients. High q6 values typically indicate crystal-like order, while low values indicate liquid-like disorder.

## Applications

- Crystal nucleation detection
- Phase transition analysis
- Amorphous/crystalline classification
- Cluster identification

## Output Files

- Modified GSD files with order parameters stored in velocity field
- Histogram plots
- Scatter plot visualizations

