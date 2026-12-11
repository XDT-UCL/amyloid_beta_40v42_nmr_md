# Monomeric Aβ40 and Aβ42 share similar solvation profiles but differ subtly in C-terminal structural propensity

This repository contains scripts to reproduce analysis of the nuclear magnetic resonance spectroscopy (NMR) experiments reported in the manuscript titled "Monomeric Aβ40 and Aβ42 share similar solvation profiles but differ subtly in C-terminal structural propensity" by Silvey, Raza et al. 

## Reproducibility information 
The NMR data acquisition parameter files, pulseprograms, output files, and processed files (.fid, .ft2, .ft3, and .ucsf) are hosted on Zenodo: [`https://doi.org/10.5281/zenodo.21649358`](https://doi.org/10.5281/zenodo.21649358) for the analysis to be repeated. Data was processed using NMRPipe (1) and NMRFAM-Sparky (2). 

## This directory contains:

### Jupyter Notebooks
There are 5 notebooks for data analysis:

| notebook | produces |
|---|---|
| `01_histidine_ph_titration.ipynb` | Figure S1 |
| `02_monomer_depletion.ipynb` | Figure 1 |
| `03_sphere.ipynb` | Figure S3 |
| `04_cleanex.ipynb` | Figures 2 and S4-S7 |
| `05_spre.ipynb` | Figure 3 |

The easiest way to try out the notebooks is by using [`conda`](https://www.anaconda.com/products/individual). We include the environment `environment.yml`, which specifies the packages needed for the analysis and plotting of the results. To create the environment, run `conda env create -f environment.yml` and activate the new environment with `conda activate nmranalysis`.

### SPHERE intrinsic exchange rates for Aβ40 and Aβ42 analysis
`03_sphere.ipynb` reads the SPHERE reports in `data/sphere/`, verifies the
sequence-based predictions, and writes Figure S3 to `analysis_output/`.

### Processed NMR data in `data/`

1. **`pH_titration/`** contains the .ft2 files obtained from 1D ¹³C-edited spectra acquired on ¹³C labelled histidine at pH 4, 5, 6, 7, 8, and 9 on a 700 MHz Bruker spectrometer equipped with TCI cryogenic probe at 5°C. 
2. **`cleanex`** contains: 
    - `Reassigned_AB40_cube/` and `Reassigned_AB42_cube/` which contain directories containing processed data (.list files) for pseudo-3D CLEANEX-PM-FHSQC experiments recorded on a 700 MHz Bruker spectrometer equipped with TCI cryogenic probe, using 20 µM ¹⁵N-labelled Aβ40 or Aβ42, supplemented with 20 µM ¹³C, ¹⁵N histidine and 2% (v/v) DMSO-d6. pH corrected to pH 8.5. Histidine was included as an internal pH probe. CLEANEX mixing times (𝜏m) were distributed between 5 - 250 ms. All experiments were conducted at 5°C. There are five sub-subdirectories, containing experimental data acquired on 5 independent samples. Each of these sub-subdirectories contains .list files for pseudo-3D CLEANEX-PM-FHSQC and reference HSQC spectra

        | Peptide | Directory | Delays (ms) |
        |---|---|---|
        | Aβ40 | Reassigned_AB40_cube/231207_AB40_cube | 10, 40, 100, 160, 250 |
        | Aβ40 | Reassigned_AB40_cube/231211_AB40_cube | 5, 20, 130, 190, 250 |
        | Aβ40 | Reassigned_AB40_cube/240129_AB40_cube | 5, 70, 160, 220, 250 |
        | Aβ40 | Reassigned_AB40_cube/240426_AB40_cube | 40, 90, 100, 130, 190 |
        | Aβ40 | Reassigned_AB40_cube/240520_AB40_cube | 60, 70, 90, 160, 220 |
        | Aβ42 | Reassigned_AB42_cube/231218_AB42_cube | 10, 40, 100, 160, 250 |
        | Aβ42 | Reassigned_AB42_cube/240118_AB42_cube | 5, 20, 130, 190, 250 |
        | Aβ42 | Reassigned_AB42_cube/240122_AB42_cube | 5, 20, 130, 190, 250 |
        | Aβ42 | Reassigned_AB42_cube/240426_AB42_cube | 60, 70, 90, 160, 220 |
        | Aβ42 | Reassigned_AB42_cube/240531_AB42_cube | 40, 70, 90, 100, 220 |
        
        There are also reference spectra files of the form cleanex/\*/\*/\<preparation>_ref.list  or  _ref1.list / _ref2.list. _ref.list corresponds to reference spectrum collected at the beginning of the experiment, while _ref1.list and _ref2.list correspond to spectra collected before and after the experiment, respectively. 

    - `pH_controls/` contains ft2 files for ¹H-detected, ¹³C-edited 1D spectra acquired before and after CLEANEX data acquisition to ensure sample quality from histidine imidazole peaks.

3. **`sPRE`** contains `AB40_sPRE.csv` and `AB42_sPRE.csv` files consisting of processed data from solvent Paramagnetic Relaxation Enhancement (sPRE) experiments recorded on a 700 MHz Bruker spectrometer equipped with a TCI cryogenic probe, using 20 µM ¹⁵N-labelled Aβ40 or Aβ42, supplemented with 20 µM ¹³C, ¹⁵N histidine and 2% (v/v) DMSO-d6, with 0, 1, 2, or 4 mM gadodiamide. Signal intensity was measured in a series of F-HSQC experiments. 
4. **`sphere/`** contains four SPHERE reports for Aβ40 and Aβ42 using the poly-D,L-alanine and oligopeptide reference bases for theoretical intrinsic amide exchange rate analysis.



## References
(1) Delaglio, F.; Grzesiek, S.; Vuister, G. W.; Zhu, G.; Pfeifer, J.; Bax, A. NMRPipe: A Multidimensional Spectral Processing System Based on UNIX Pipes. J. Biomol. NMR 1995, 6 (3), 277–293. https://doi.org/10.1007/BF00197809.

(2) Lee, W.; Tonelli, M.; Markley, J. L. NMRFAM-SPARKY: Enhanced Software for Biomolecular NMR Spectroscopy. Bioinformatics 2015, 31 (8), 1325–1327. https://doi.org/10.1093/bioinformatics/btu830.
