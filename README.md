
# MD-StructML

### Molecular Dynamics, Structural Biology & Machine Learning Workbench

MD-StructML is a computational research software project designed to analyze protein molecular dynamics trajectories and investigate conformational behavior using structural bioinformatics and machine learning.

## Research Objectives

- Quantify protein structural deviations.
- Investigate residue-level flexibility.
- Analyze protein compactness and solvent exposure.
- Examine hydrogen-bond dynamics.
- Identify conformational patterns using PCA.
- Explore conformational clusters using machine learning.

## Technologies

| Area | Technology |
|---|---|
| Molecular simulation | GROMACS |
| Trajectory analysis | MDTraj |
| Scientific computing | Python, NumPy, SciPy |
| Machine learning | Scikit-learn |
| Backend | FastAPI |
| Frontend | Next.js, TypeScript |
| Visualization | Recharts |
| Deployment | Vercel |

## Implemented Analysis

1. Root Mean Square Deviation (RMSD)
2. Root Mean Square Fluctuation (RMSF)
3. Radius of Gyration (Rg)
4. Solvent Accessible Surface Area (SASA)
5. Hydrogen-bond analysis
6. Principal Component Analysis (PCA)
7. K-means conformational clustering
8. Silhouette score evaluation

## Architecture

GROMACS simulation
        |
        v
Molecular trajectory
        |
        v
Python / MDTraj analysis
        |
        v
Machine learning analysis
        |
        v
FastAPI backend
        |
        v
Next.js research dashboard
        |
        v
Vercel deployment

## Deployment

The frontend is deployed using Vercel.

The Python backend must run separately on a suitable cloud compute environment or research server.

GROMACS simulations must be executed on a Linux compute environment or HPC system.

## Scientific Limitations

This software is a research prototype.

Synthetic demonstration data are provided for testing the interface. They must not be interpreted as experimental or simulation-derived findings.

Simulation quality depends on force-field selection, system preparation, equilibration, sampling, replicate consistency and appropriate validation.

PCA and clustering are exploratory methods and do not independently establish biological significance.

## Future Development

- Dynamic cross-correlation analysis
- Protein-ligand interaction persistence
- Free-energy landscape estimation
- Independent replicate comparison
- Markov State Models
- Interpretable ML for conformational-state analysis

## Author

Amruta Rawool

Computational Biology | Structural Bioinformatics | Molecular Dynamics | Machine Learning
