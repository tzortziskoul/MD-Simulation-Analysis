# Computational Physics & Molecular Dynamics Analysis

A comprehensive collection of analysis tools and scripts for molecular dynamics simulations, polymer physics, and statistical mechanics. This repository contains Python scripts for analyzing HOOMD-blue simulation trajectories, computing structural and dynamic properties of polymers, and visualizing complex physical systems.

## 🎯 Overview

This repository showcases advanced computational physics work, including:
- **Polymer Dynamics**: Radius of gyration, end-to-end distance, and chain conformation analysis
- **Diffusion Analysis**: Mean squared displacement (MSD) calculations and relaxation time determination
- **Structural Analysis**: Order parameters, crystallinity detection, and pair correlation functions
- **Statistical Mechanics**: Structure factor calculations and thermodynamic property analysis

## 📁 Project Structure

### 🔬 Core Analysis Modules

#### **Diffusion Analysis** (`Diffusion_scripts/`)
- **Mean Squared Displacement (MSD)**: GPU-accelerated MSD calculations using CuPy
- **Relaxation Time**: Polymer relaxation time analysis from diffusion coefficients
- **Machine Learning**: ML-based analysis of diffusion patterns

#### **Radius of Gyration** (`Rg/`)
- **Rg Statistics**: Time-averaged radius of gyration calculations
- **Scaling Analysis**: Polymer scaling law analysis (Rg vs. chain length)
- **Window-based Statistics**: Sliding window analysis for time-dependent properties

#### **Order Parameters** (`Order_parameters/`)
- **Steinhardt Order Parameters**: q4 and q6 order parameters for crystal structure detection
- **Crystallinity Analysis**: Automated crystal cluster identification
- **Visualization**: Histograms and scatter plots of order parameters

#### **Pair Correlation Functions** (`Pcf/`)
- **Radial Distribution Function (RDF)**: Pair correlation analysis
- **Angular Distribution Function (ADF)**: Bond angle analysis
- **Bond Distribution Function (BDF)**: Bond length statistics

#### **Structure Factor** (`structure factor/`)
- **Static Structure Factor**: S(k) calculations for scattering analysis
- **2D Structure Factor**: Planar structure factor analysis

#### **MSD Analysis** (`Msd/`)
- **Diffusion MSD**: Center-of-mass MSD calculations
- **Relaxation Statistics**: Statistical analysis with cutoff methods

### 🛠️ Utility Scripts

#### **Box Manipulation** (`box_scripts/`)
- GSD file manipulation and trajectory processing
- Box wrapping and cubic box conversion
- Trajectory merging and trimming

#### **Simulation Scripts** (`scripts_n_random/`)
- HOOMD-blue simulation setup and execution
- Crystallinity analysis with bimodal distributions
- Random walk and perturbation analysis

## 🚀 Getting Started

### Prerequisites

```bash
pip install numpy scipy matplotlib freud gsd hoomd cupy scikit-learn
```

### Key Dependencies
- **freud**: Analysis library for molecular simulation data
- **gsd**: GSD file format support
- **hoomd-blue**: Molecular dynamics simulation engine
- **cupy**: GPU-accelerated array operations
- **scikit-learn**: Machine learning tools

### Usage Example

```python
from analyze import Analyzer

# Load trajectory
analyzer = Analyzer('trajectory.gsd')

# Compute MSD
analyzer.msd(job, timestep=0.01)

# Analyze radius of gyration
analyzer.analyze_rg(job)

# Compute order parameters
analyzer.order_parameters(job)
```

## 📊 Key Features

- **GPU Acceleration**: CuPy-based calculations for large-scale simulations
- **Automated Analysis**: Batch processing of simulation trajectories
- **Visualization**: Comprehensive plotting and data export capabilities
- **Statistical Analysis**: Advanced statistical methods for physical property extraction

## 🔬 Scientific Applications

- Polymer physics and rheology
- Colloidal systems and self-assembly
- Crystal nucleation and growth
- Diffusion in complex fluids
- Statistical mechanics of soft matter

## 📝 Code Organization

Each project folder contains:
- Analysis scripts with clear documentation
- Example usage patterns
- Visualization tools
- Data export capabilities

## 🤝 Contributing

This is a personal research repository. For questions or collaborations, please open an issue.

## 📄 License

This code is provided for educational and research purposes.

---

**Author**: [Your Name]  
**Institution**: [Your Institution]  
**Research Area**: Computational Physics, Soft Matter, Polymer Science

