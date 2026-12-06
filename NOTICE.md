# Notice

This repository is released under the MIT License, with the exceptions listed
below. The MIT grant does not extend to these files, which are redistributed
under their own original terms.

## 1. Block analysis code

Files:

- `metadynamics_simulations/analysis/scripts/main.py`
- `metadynamics_simulations/analysis/scripts/block_tools.py`

Adapted from the BLOCKING package by Francesco Pesce
(<https://github.com/fpesceKU/BLOCKING>, commit `59ff85c`, 2024-01-04) and
redistributed under its original license, reproduced verbatim below.

```
/*
 * ----------------------------------------------------------------------------
 * "THE BEER-WARE LICENSE" (Revision 42):
 * Francesco Pesce <francesco.pesce@bio.ku.dk> wrote this file.  As long as you retain this notice you
 * can do whatever you want with this stuff. If we meet some day, and you think
 * this stuff is worth it, you can buy me a beer in return.
 * ----------------------------------------------------------------------------
 */
```

Both files differ from the upstream versions. The changes are listed here so
that they can be reproduced by diffing against commit `59ff85c`.

**`main.py`**

- Reduced to the `BlockAnalysis` constructor. The `SEM()`, `get_pdf()`,
  `get_fes()` and `get_av_err()` methods of the original were removed, since
  plateau selection and error estimation are performed separately in
  `scripts/error.py`.
- The scaling of the block-size column was changed from
  `self.stat[...,0] /= dt` to `self.stat[...,0] *= dt`. In the original, `dt`
  is a number of frames per unit time; here it is the time per frame, so block
  sizes are returned in the time units of `dt`. Code written against the
  upstream convention will give block sizes wrong by a factor of `dt`² if run
  against this version.
- The `block_tools` import was made relative for use as a package.

**`block_tools.py`**

- `fblocking()` was vectorised, accumulating the per-block weighted histograms
  with `np.bincount` in place of a Python loop over blocks. The rewrite is
  numerically equivalent to the original to floating-point round-off.
- All other functions are unchanged apart from a comment typo.

The underlying methods should be cited as:

- Flyvbjerg, H.; Petersen, H. G. *J. Chem. Phys.* **1989**, *91*, 461–466.
  <https://doi.org/10.1063/1.457480>
- Bussi, G.; Tribello, G. A. *Methods Mol. Biol.* **2019**, *2022*, 529–578.
  <https://doi.org/10.1007/978-1-4939-9608-7_21>

## 2. CHARMM22* force field (GROMACS port)

Files:

- `metadynamics_simulations/simulation_files/charmm22star.ff/`

CHARMM force field port to GROMACS by Par Bjelkmar, Per Larsson, Michel
Cuendet, Berk Hess and Erik Lindahl. CHARMM22\* modifications implemented by
Karl Debiec.

Redistributed under its original terms. The underlying CHARMM parameters are
subject to the conditions set by their authors.

## 3. Data

Processed experimental data under `nmr_experiments/data/` and the simulation
input files under `metadynamics_simulations/simulation_files/` (excluding
`charmm22star.ff/` above) are released under the Creative Commons Attribution
4.0 International License (CC-BY-4.0):
<https://creativecommons.org/licenses/by/4.0/>
