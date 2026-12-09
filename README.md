# Bayesian Model Selection for Nonhomogeneous Hidden Semi-Markov Models with a Random Number of Regimes

Julia code for the paper by Riccardo Racca, Martina Amongero, Marco Mingione and Gianluca Mastrantonio.

## Requirements

- Julia (the versions of all packages are fixed in the `Manifest.toml` files)
- R, called from Julia through `RCall`, with the packages `label.switching`, `mcclust` and `mcclust.ext` (the latter is available on GitHub, not on CRAN)

## Installation

From the root of the repository, run once

```julia
include("NP_NH_HSMM/NP_NH_HSMM_scripts/NP_NH_HSMM_setup.jl")
```

## Structure

- `NP_NH_HSMM/NP_NH_HSMM_mcmc/`: Julia package with the model and the MCMC algorithm
- `NP_NH_HSMM/NP_NH_HSMM_scripts/`: scripts that run the MCMC on simulated (`mainGen`) and real (`mainReal`) data
- `Processed_Data/`: processed red fox data used in the application
- `Raw_Data/`: original red fox data from the Movebank Data Repository
- root folder: scripts for preprocessing and for summarising the posterior draws

## Workflow

Simulation study: `NP_NH_HSMM_mainGen_AM.jl` → `concat_post_AM.jl` → `aggregate_post_AM.jl`, `aggregate_table_AM.jl`, `aggregate_regimes_AM.jl`.

Application: `data_load.jl` (optional, the processed data are included) → `NP_NH_HSMM_mainReal_AM.jl` → `concat_post_Real_AM.jl` → `decision_Real.jl`, `real_summary_AM.jl` → `figure_paper_AM.jl`.

## Data

The red fox data are released under CC0 1.0 by

Porteus TA, Short MJ, Hoodless AN, Reynolds JC (2024). Data from: Study "Red Fox (Vulpes vulpes) in UK wet grasslands". Movebank Data Repository. https://doi.org/10.5441/001/1.304

and described in

Porteus TA, Short MJ, Hoodless AN, Reynolds JC (2024). Movement ecology and minimum density estimates of red foxes in wet grassland habitats used by breeding wading birds. European Journal of Wildlife Research 70:8. https://doi.org/10.1007/s10344-023-01759-y

Weather covariates are retrieved from the Open-Meteo historical weather API and water bodies from OpenStreetMap.
