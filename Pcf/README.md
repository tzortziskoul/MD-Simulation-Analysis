# Pair Correlation Functions

Analysis tools for computing various pair correlation functions in molecular systems.

## Overview

Pair correlation functions describe the probability of finding particles at a given distance, providing insights into structure, phase behavior, and interactions.

## Scripts

### `rdf.py`
Radial Distribution Function (RDF) calculation:
- Standard RDF: g(r) = ρ(r) / ρ_bulk
- Uses freud library for efficient computation
- Identifies first coordination shell
- Finds first minimum for cutoff determination

### `rdf_firstmin.py`
Specialized RDF analysis:
- Locates first minimum in RDF
- Determines optimal neighbor cutoff radius
- Used for order parameter calculations

### `adf.py`
Angular Distribution Function:
- Bond angle distributions
- Orientation analysis
- Useful for anisotropic systems

### `bdf.py` / `bdf_TC.py`
Bond Distribution Function:
- Bond length statistics
- Taylor-Couette flow analysis (bdf_TC.py)
- Boltzmann distribution fitting (bdf_taylorcouette_boltzmann.py)

## Scientific Background

The radial distribution function g(r) is:
```
g(r) = (1/ρ) ⟨Σᵢ≠ⱼ δ(r - rᵢⱼ)⟩
```

It provides information about:
- First coordination shell
- Long-range order
- Phase transitions
- Density fluctuations

## Applications

- Liquid structure analysis
- Crystal structure identification
- Coordination number determination
- Phase diagram construction

## Output Files

- `Rdf_histogram.txt`: RDF data (r, g(r))
- Visualization plots
- First minimum coordinates

