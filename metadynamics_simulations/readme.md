
# Monomeric Aβ40 and Aβ42 share similar solvation profiles but differ subtly in C-terminal structural propensity

This repository contains scripts and input files to reproduce the metadynamics molecular dynamics simulations and their analysis, as reported in the manuscript titled "Monomeric Aβ40 and Aβ42 share similar solvation profiles but differ subtly in C-terminal structural propensity" by Silvey, Raza et al.

## the `simulation_files/` directory contains: 

1. `charmm22star.ff` force field files

2. For both Aβ40 and Aβ42:
- a `system/` subdirectory: starting conformation, topology and conformations of the 100 replicas before production MD. 
- a `plumed/` subdirectory: PLUMED input files to generate trajectories.
- an `mdp_files/` subdirectory: GROMACS run_input (.mdp) files used to prepare and run Aβ40 and Aβ42 trajectories. 


The purpose of the .mdp files used to run trajectories is summarised below in chronological order: 

#### Aβ40

| # | File | Ensemble | T (K) | dt | Trajectory Length | Purpose |
|---|----------------|----------|-------|-----|--------|---------|
| 1 | `em-steep`  | min      | –       | –      | –       | energy minimisation of linear peptide created using PyMOL after solvation |
| 2 | `pr`          | NVT (restr.) | 278     | 2&nbsp;fs   | 50 ps  | NVT equilibration of solvent and ions at 278 K with peptide heavy atoms position-restrained |
| 3 | `berendsen`   | NPT          | 278     | 5&nbsp;fs   | 200 ps | Berendsen box relaxation |
| 4 | `nvt-600-20ns`     | NVT          | 600 | 2&nbsp;fs   | 20 ns       | in-vacuo high-T simulation to obtain collapsed structure; conformation with 95th percentile radius of gyration extracted |
| 5 | `ions`            |   –        | –       | –      | –       | add NaCl and KCl ions to collapsed structure after solvation |
| 6 | `em-steep`            | min          | –       | –      | –       | re-minimise extracted structure after solvation |
| 7 | `pr`          | NVT (restr.) | 278     | 2&nbsp;fs   | 50 ps  | position-restrained warm-up |
| 8 | `berendsen`   | NPT          | 278     | 5&nbsp;fs   | 200 ps | Berendsen box relaxation |
| 9 | `nvt-600-2ns`     | NVT          | 600 | 2&nbsp;fs   | 2 ns       | high-T NVT to obtain diverse conformations, 100 replicas extracted |
| 10 | `nvt-278-1ns` | NVT | 278 | 2&nbsp;fs | 1 ns / replica | production equilibration (thermal) |
| 11 | `npt-278-1ns` | NPT | 278 | 2&nbsp;fs | 1 ns / replica | production equilibration (density) |
| 12 | `production_run`    | NPT metadynamics | 278 | 4&nbsp;fs | 306.8 ns × 100 replicas = 30.68 µs    | production run |
| 13 | `contacts`    | – | – | – | –    | per-residue energy-decomposition for inter-residue contact analysis |

#### Aβ42

| # | File | Ensemble | T (K) | dt | Trajectory Length | Purpose |
|---|----------------|----------|-------|-----|--------|---------|
| 1 | `ions`            |   –        | –       | –      | –       | add NaCl and KCl ions to collapsed structure obtained from previous study (1) after solvation |
| 2 | `em-steep`  | min      | –       | –      | –       | energy minimisation of solvated structure|
| 3 | `pr`          | NVT (restr.) | 278     | 2&nbsp;fs   | 50 ps  | NVT equilibration of solvent and ions at 278 K with peptide heavy atoms position-restrained |
| 4 | `berendsen`   | NPT          | 278     | 5&nbsp;fs   | 200 ps | Berendsen box relaxation |
| 5 | `nvt-600-2ns`     | NVT          | 600 | 2&nbsp;fs   | 2 ns       | high-T NVT to obtain diverse conformations, 100 replicas extracted |
| 6 | `nvt-278-1ns` | NVT | 278 | 2&nbsp;fs | 1 ns / replica | production equilibration (thermal) |
| 7 | `npt-278-2ns` | NPT | 278 | 2&nbsp;fs | 2 ns / replica | production equilibration (density) |
| 8 | `production_run`    | NPT metadynamics | 278 | 4&nbsp;fs | 309.8 ns × 100 replicas = 30.98 µs    | production run |
| 9 | `contacts`    | – | – | – | –    | per-residue energy-decomposition for inter-residue contact analysis |


Some of the .mdp files were adapted from Prof. Carlo Camilloni's temlplate .mdp files. See https://github.com/carlocamilloni/labtools/tree/main/mdps/atomistic. 

## The `analysis/` sub-directory contains: 

#### Jupyter Notebooks 
1. A Jupyter Notebook detailing the GROMACS commands to reproduce trajectory post-processing as reported in the manuscript is included as `metadynamics_simulations_workup.ipynb`.
2. A Jupyter Notebook detailing the analysis performed to reproduce the figures as reported in the manuscript is included as `metadynamics_simulations_analysis.ipynb`. The easiest way to try out the notebooks is by using [`conda`](https://www.anaconda.com/products/individual). We include the environment `environment.yml`, which specifies the packages needed for the analysis and plotting of the results. To create the environment, run `conda env create -f environment.yml` and activate the new environment with `conda activate mdanalysis`. Large data files referenced in the Notebook (including trajectories, metadynamics weights, and Lennard-Jones/Coulomb interaction energies) are hosted on Zenodo here: https://doi.org/10.5281/zenodo.21649358. They should be downloaded and placed in a directory called `zenodo` and the directory referenced appropriately in the `metadynamics_simulations_analysis.ipynb` notebook.

#### `scripts/` sub-directory, containing:  
3. `main.py` and `block_tools.py`: to assess convergence by blocking based error analysis, adapted from Dr Francesco Pesce: https://github.com/fpesceKU/BLOCKING/tree/main
4. `error.py` to estimate errors for observables by replica-aware blocking analysis (blocking is performed strictly within each replica)
5. `calc_hbond_matrix.py` to compute the per-frame protein backbone amide hydrogen-bond matrix. The per-residue hydrogen bond occupancy (for the whole ensemble and for the C-terminal β-sheet vs β-sheet-free sub-ensembles), together with replica-aware error bars, is computed directly in `metadynamics_simulations_analysis.ipynb`
6. `betasheet_clustering.py` to cluster Aβ42 conformations with a C-terminal β-sheet


## References

(1) Heller, G. T.; Aprile, F. A.; Michaels, T. C. T.; Limbocker, R.; Perni, M.; Ruggeri, F. S.; Mannini, B.; Löhr, T.; Bonomi, M.; Camilloni, C.; De Simone, A.; Felli, I. C.; Pierattelli, R.; Knowles, T. P. J.; Dobson, C. M.; Vendruscolo, M. Small-Molecule Sequestration of Amyloid-β as a Drug Discovery Strategy for Alzheimer's Disease. Sci. Adv. 2020, 6 (45), eabb5924. https://doi.org/10.1126/sciadv.abb5924.
