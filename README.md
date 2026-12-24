# Pretest and shrinkage estimation in right-censored partially linear additive models

R code for the paper

Yılmaz, E., Aydın, D. and Ahmed, S. E. Pretest and Shrinkage Estimation in Right-Censored Partially Linear Additive Models
with Low and High Dimensional Covariates.

The response is a censored log survival time. Censoring is handled by Kaplan-Meier weights and the additive part by smoothing
splines. For p < n the code gives the full model (FM), submodel (SM), pretest (PT), shrinkage (S) and positive-part shrinkage (PS)
estimators; for p > n the post-selection FM, SM, S and PS estimators.

## Files

- `code/functions_ch4.R`: estimators and tuning rules of the paper.
- `code/test_functions_ch4.R`: small checks of the functions.
- `code/sim_ch4.R`: simulation study (Section 7).
- `code/theorem4_exact_ratios.R`, `code/make_fig_sim_remse.R`: Theorem 4 values of Table 2 and Figure 1.
- `code/realdata_ch4.R`: data examples (Section 8), PBC and VDX data.
- `code/check_gcv_factor.R`: the two checks of Section 3.3.
- `data/README.md`: where the data come from.

## Requirements

R 4.3 or later, base R with the package `survival`; `Biobase` and `breastCancerVDX` (Bioconductor) once, to save the VDX data.

## How to run

Set the working directory to the folder `code`, then run:

1. `test_functions_ch4.R` (less than a minute).
2. `sim_ch4.R`: `quick_test <- TRUE` is a short code check; `quick_test <- FALSE` is the full study (about 4 hours on 4 cores).
   Results go to `results/simulation/`.
3. `theorem4_exact_ratios.R`, then `make_fig_sim_remse.R` (after the full study).
4. `realdata_ch4.R` (about 5 minutes on 4 cores; needs `vdx.rds`, see `data/README.md`). Results go to `results/realdata/`.
5. `check_gcv_factor.R` (optional, about 5 minutes).

Each simulation replication has its own seed, so the results do not depend on the number of cores.

## License

To be added.
