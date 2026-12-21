# Optimal Design for Heterogeneous Mixture Choice Experiments

This repository contains the core computational code for the paper
"Optimal Design for Mixture Choice Experiments with Preference Heterogeneity".

## Files

- `bayesian_core_git.cpp`: C++ (RcppArmadillo) core for the Bayesian mixed logit information matrix and coordinate-exchange algorithm.
- `local_design_git.R`: R script for constructing local D- and I-optimal designs.
- `bayesian_design_git.R`: R script for constructing Bayesian D- and I-optimal designs.
-  CSV output files in the repository root: `bayesian_D_optimal_design.csv`, `bayesian_I_optimal_design.csv`, `local_D_optimal_design_multi.csv`, `local_I_optimal_design_multi.csv`.

## Dependencies

R packages: `Rcpp`, `RcppArmadillo`, `MASS`, `randtoolbox`, `mvtnorm`, `matrixcalc`.

The scripts assume that the C++ file is in the same working directory.

## Reproducibility

- The local design script uses Halton draws with `set.seed(2024)` and multi-start seeds `2023 + i`.
- The Bayesian design script uses `kappa = 1.0` and `lam = 1` as the baseline prior settings, with `R_prior = 50` and `R_v = 250` Halton draws.
- Note that the parameter named `lambda` in the C++/R code is the small regularization constant used to avoid numerical singularity (set to `1e-10` in the paper), not the prior dispersion parameter \(\lambda\) (named `lam` in the R scripts).
- Due to the heuristic nature of the coordinate-exchange algorithm, the scripts use a multi-start strategy. The reported designs in the paper are obtained with fixed seeds and the settings above.

## Running

```R
# Local optimal designs
source("local_design_git.R")

# Bayesian optimal designs
source("bayesian_design_git.R")
