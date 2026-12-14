## Version 0.10.1

* Reject fractional process counts and negative censoring rates in GenData.
* Avoid splitting and recombining complete subject histories in FormatData.

## Version 0.10.0

* Preserve stratum and covariate alignment when long-format data are reordered. Accept subject-level baseline covariates keyed by subject ID, and validate that subjects stay in one arm and stratum and that each comparison stratum contains both arms.
* Require a censoring or death row when `cens_after_last = FALSE`. Reject recurrent events after the applicable terminal time. In multivariate histories, use the earliest applicable global or process-specific terminal row, with death taking precedence at a tie. Align the low-level curve and influence calculations for histories without a terminal row.
* Use common supported follow-up across contributing arms, strata, and event processes when `tau` is omitted. An explicit `tau` beyond common support or the observed follow-up range is accepted with a warning and constant continuation of the fitted curves.
* Use the supplied jump weights in univariate covariate adjustment. Account for process-specific eligibility in multivariate covariate adjustment by giving ineligible subjects zero influence on the eligible covariate mean.
* Permute treatment labels at the subject level within strata and include ties in two-sided Monte Carlo p-values. Center bootstrap tests for differences and log ratios at the observed contrast. Return missing bootstrap inference for a contrast with undefined draws while retaining available asymptotic results and unaffected bootstrap results.
* Correct pointwise standard errors for stratified MCFs. In univariate and multivariate plots, count subjects as at risk at their terminal time and remove them immediately afterward.
* Accelerate MCF tabulation and fixed-time influence calculations by grouping event times and reusing subject indices. Skip unused variance calculations in bootstrap and permutation draws while retaining the influence values needed for covariate adjustment.
* Add regression tests for these fixes and integration tests comparing AUMCF with AUCIC for first-event outcomes.


## Version 0.9.0

* Use exact empirical derivatives for MCF and AUMCF influence functions and pseudo-values, including tied event/death times and exhausted risk sets.
* Apply jump weights consistently to the AUMCF pseudo-value offset and allow pointwise MCF variances to decrease over time.
* Added finite-difference regression tests and simulation studies of bias, type I error, and high-frailty coverage as sample size increases.
* Added `PseudoReg` for identity-link MCF and AUMCF pseudo-value regression with HC3 and second-order-corrected covariance estimation.
* Added `CompareMvAUCs` for multivariate AUC contrasts with asymptotic and bootstrap inference.
* Added multivariate augmentation and process-specific eligibility weighting in influence functions.
* Extended `GenData` to simulate multiple recurrent event types with shared frailty.
* Added `PlotMvMCFs` and unified multivariate plotting via `PlotMCFs`.
* **Breaking change:** renamed univariate `weights` to `jump_weights` (argument and formatted data column).
* **Breaking change:** renamed multivariate contrast `weights` to `process_weights` in `CompareMvAUCs`.


## Version 0.8.4

* Reviewed code and added tests using Cursor.


## Version 0.8.3

* Updated augmentation weight.


## Version 0.8.2

* Added pseudo-value calcuation.


## Version 0.7.0

* Added the option to supply weights. 
* Added function for single-arm AUC calculation.


## Version 0.6.3

* Added ability to plot one sample mean cumulative function.
* Added plotting vignette.
