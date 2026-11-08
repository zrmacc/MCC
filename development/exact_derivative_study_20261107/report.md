# Exact empirical derivative update: simulation results

Completed fixed-budget study. The run generated 12,000 distinct datasets and produced 480 of 480 planned analysis batches. The tables contain 800,000 of 800,000 planned marginal/coefficient records.

The administrative cutoff was November 8, 2026, 8:00 a.m. PST (16:00 UTC). Summary completion: 2026-11-08 03:54:12 UTC. Total N denotes subjects across both arms. Every dataset was reused at horizons 2 and 3.5, for MCF and AUMCF, and in both package versions.

## Findings

Rejection and coverage rates below are conditional on evaluable inference. Failure counts, actual denominators, and all-attempted rejection bounds are retained in the linked tables. Bias summaries also retain valid point estimates from failed inference evaluations.

In the updated unweighted primary null study, treatment and interaction rejection rates ranged from 3.00% to 7.00%. Including the two targeted controls, the range was 3.00% to 7.00%. Across primary null cells, 5 of 64 cellwise Wilson intervals excluded 5%. These are descriptive multiple-cell comparisons, not a familywise significance assessment.

The largest absolute paired change in a null rejection rate was 0.20 percentage points. The paired table below distinguishes changed rejection decisions from Monte Carlo variation. Small differences or intervals containing zero do not establish equivalence or rule out modest deterioration.

Updated unweighted regression coverage across all four coefficients and scenarios ranged from 88.80% to 97.39%. The largest absolute bias divided by empirical SD was 0.139. These ranges include the intercept and high-frailty settings, rather than only the treatment coefficient.

Paired changes in unweighted coefficient coverage ranged from -0.42 to +0.60 percentage points. The strongest undercoverage occurred in high-frailty intercept and covariate coefficients and was also present in the baseline version. The updates therefore do not remove the existing normal-Wald calibration limitation.

Unweighted marginal point estimates agreed across versions to maximum absolute difference 0. Changes in their standard errors therefore reflect the inference updates rather than changes in the estimated marginal functional.

The weighted-AUMCF results and single-event variance control must be assessed against independent truth: reproducing the previous unweighted pseudo-value offset or cumulative-maximum variance would reproduce known bugs. For nonunit-weight AUMCF intercepts, baseline standardized biases ranged from -9.293 to -1.565; the updated range was -0.058 to 0.031.

## Null cells with the highest updated rejection rates

| Scenario | Total N | Horizon | Estimand | Term | Evaluable | Rejection [95% MC interval] |
| --- | --- | --- | --- | --- | --- | --- |
| N3 | 100 | 3.5 | AUMCF | A | 1000 | 7.00% [5.58%, 8.75%] |
| T2 | 100 | 3.5 | AUMCF | A | 500 | 7.00% [5.08%, 9.58%] |
| N3 | 100 | 3.5 | MCF | A | 1000 | 6.50% [5.13%, 8.20%] |
| T2 | 100 | 3.5 | MCF | A | 500 | 6.40% [4.57%, 8.90%] |
| T1 | 100 | 2 | MCF | A:Z | 500 | 6.20% [4.40%, 8.67%] |
| T2 | 100 | 2 | MCF | A | 500 | 6.20% [4.40%, 8.67%] |
| T2 | 100 | 3.5 | AUMCF | A:Z | 500 | 6.20% [4.40%, 8.67%] |
| N2 | 300 | 3.5 | MCF | A | 1000 | 6.10% [4.78%, 7.76%] |
| N3 | 100 | 2 | MCF | A | 1000 | 6.10% [4.78%, 7.76%] |
| T1 | 100 | 2 | AUMCF | A:Z | 500 | 6.00% [4.23%, 8.44%] |
| T2 | 100 | 2 | AUMCF | A | 500 | 6.00% [4.23%, 8.44%] |
| N2 | 100 | 3.5 | AUMCF | A | 959 | 5.94% [4.62%, 7.62%] |

[Complete type I error table, including both versions and weighted analyses](tables/type_I_error.csv)

## Largest paired changes in null rejection

| Scenario | N | Horizon | Estimand | Term | Updated - baseline (pp) | MCSE (pp) | 95% MC interval (pp) | Updated only | Baseline only |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| N2 | 100 | 2 | MCF | A:Z | -0.20 | 0.14 | [-0.48, +0.08] | 0 | 2 |
| N2 | 300 | 3.5 | MCF | A:Z | +0.20 | 0.14 | [-0.08, +0.48] | 2 | 0 |
| T1 | 100 | 3.5 | MCF | A | +0.20 | 0.20 | [-0.19, +0.59] | 1 | 0 |
| N2 | 100 | 3.5 | AUMCF | A | +0.10 | 0.18 | [-0.25, +0.46] | 2 | 1 |
| N0 | 100 | 3.5 | AUMCF | A:Z | -0.10 | 0.10 | [-0.30, +0.10] | 0 | 1 |
| N0 | 100 | 3.5 | MCF | A | +0.10 | 0.10 | [-0.10, +0.30] | 1 | 0 |
| N0 | 300 | 2 | AUMCF | A:Z | -0.10 | 0.10 | [-0.30, +0.10] | 0 | 1 |
| N1 | 100 | 2 | AUMCF | A | -0.10 | 0.10 | [-0.30, +0.10] | 0 | 1 |
| N1 | 100 | 3.5 | AUMCF | A:Z | -0.10 | 0.10 | [-0.30, +0.10] | 0 | 1 |
| N2 | 100 | 2 | AUMCF | A:Z | -0.10 | 0.10 | [-0.30, +0.10] | 0 | 1 |

Paired comparisons use the same generated subjects and event records. Positive rejection differences mean more rejections under the update. Normal Monte Carlo intervals for paired differences are descriptive; zero discordances yield zero estimated MCSE and do not prove zero population difference.

## Lowest updated coefficient coverage

| Scenario | N | Horizon | Estimand | Term | Updated coverage [95% MC interval] | Baseline coverage | Change (pp) | RMS SE / SD | z 2.5% | z 97.5% |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B3 | 100 | 2 | MCF | (Intercept) | 88.80% [85.73%, 91.27%] | 88.80% | +0.00 | 1.02 | -2.98 | 1.59 |
| B3 | 100 | 3.5 | MCF | Z | 88.80% [85.73%, 91.27%] | 89.00% | -0.20 | 1.04 | -3.1 | 1.42 |
| B3 | 100 | 2 | MCF | Z | 90.00% [87.06%, 92.33%] | 90.00% | +0.00 | 1.04 | -3.26 | 1.46 |
| B3 | 100 | 2 | AUMCF | Z | 90.00% [87.06%, 92.33%] | 89.80% | +0.20 | 1.08 | -3.26 | 1.38 |
| B3 | 100 | 3.5 | AUMCF | Z | 90.00% [87.06%, 92.33%] | 90.00% | +0.00 | 1.05 | -3.31 | 1.41 |
| B3 | 300 | 3.5 | MCF | Z | 90.00% [87.06%, 92.33%] | 90.00% | +0.00 | 1.02 | -2.87 | 1.63 |
| N3 | 100 | 2 | MCF | (Intercept) | 90.20% [88.20%, 91.89%] | 90.20% | +0.00 | 0.993 | -3.08 | 1.55 |
| N3 | 100 | 3.5 | MCF | (Intercept) | 90.60% [88.63%, 92.26%] | 90.60% | +0.00 | 0.98 | -3.21 | 1.57 |
| N3 | 100 | 3.5 | AUMCF | (Intercept) | 90.70% [88.74%, 92.35%] | 90.70% | +0.00 | 0.991 | -2.97 | 1.55 |
| B1 | 100 | 3.5 | AUMCF | Z | 90.80% [87.95%, 93.03%] | 90.60% | +0.20 | 1.02 | -2.47 | 1.68 |
| B3 | 100 | 3.5 | MCF | (Intercept) | 90.80% [87.95%, 93.03%] | 90.80% | +0.00 | 1.02 | -3.09 | 1.53 |
| B2 | 100 | 3.5 | MCF | (Intercept) | 91.00% [88.17%, 93.21%] | 91.00% | +0.00 | 0.954 | -2.57 | 1.76 |

High-frailty intercept asymmetry and coverage limitations were also present in earlier validation. Compare paired versions here before attributing a limitation to the derivative change. A well-scaled average SE does not by itself ensure symmetric studentized errors or nominal normal-Wald coverage.

## Largest updated standardized biases

| Scenario | N | Horizon | Estimand | Term | Population target | Bias | MCSE | Bias / SD |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| T2 | 100 | 2 | AUMCF | Z | 5.551e-17 | -0.01263 | 0.004074 | -0.1386 |
| T2 | 100 | 2 | AUMCF | A:Z | 0 | 0.01492 | 0.005837 | 0.1143 |
| T2 | 100 | 2 | MCF | Z | 5.551e-17 | -0.007743 | 0.003175 | -0.1091 |
| T2 | 100 | 3.5 | AUMCF | Z | -1.11e-16 | -0.01629 | 0.00685 | -0.1064 |
| T2 | 100 | 2 | MCF | (Intercept) | 0.5 | -0.006947 | 0.003173 | -0.0979 |
| B2 | 100 | 2 | AUMCF | A:Z | 0.02962 | 0.04341 | 0.02007 | 0.09671 |
| T2 | 100 | 2 | MCF | A:Z | 0 | 0.009077 | 0.004492 | 0.09036 |
| B2 | 100 | 2 | AUMCF | A | 0.07306 | 0.03626 | 0.01795 | 0.09034 |
| B2 | 100 | 3.5 | AUMCF | A:Z | 0.1361 | 0.1027 | 0.05371 | 0.08549 |
| N0 | 100 | 3.5 | MCF | A | 0 | -0.03269 | 0.01241 | -0.08326 |

[All coefficient and marginal summaries](tables/summary.csv)

[Weighted AUMCF intercept results](tables/report_weighted_intercept.csv)

## Single-event variance control

| Version | Horizon | Estimand | Analytic sampling variance | Empirical variance | Mean reported variance | Expected unadjusted plug-in variance |
| --- | --- | --- | --- | --- | --- | --- |
| baseline | 2 | MCF | 0.0025 | 0.0023286 | 0.0024877 | 0.002475 |
| baseline | 2 | AUMCF | 0.0041667 | 0.0036763 | 0.0041057 | 0.004125 |
| baseline | 3.5 | MCF | 0.0010938 | 0.001128 | 0.0025 | 0.0010828 |
| baseline | 3.5 | AUMCF | 0.012282 | 0.011561 | 0.012133 | 0.012159 |
| updated | 2 | MCF | 0.0025 | 0.0023286 | 0.0024767 | 0.002475 |
| updated | 2 | AUMCF | 0.0041667 | 0.0036763 | 0.0041057 | 0.004125 |
| updated | 3.5 | MCF | 0.0010938 | 0.001128 | 0.0010813 | 0.0010828 |
| updated | 3.5 | AUMCF | 0.012282 | 0.011561 | 0.012133 | 0.012159 |

For this complete-data control, the unadjusted mean-squared-IF variance has expectation (N-1)/N times the sampling variance. That ordinary finite-sample factor is distinct from the old cumulative-maximum adjustment. The MCF sampling variance decreases from 0.0025 at horizon 2 to 0.00109375 at horizon 3.5 for N=100.

## Validation, failures, and precision

| Independent check | Maximum error / bound | Numerical tolerance | Passed |
| --- | --- | --- | --- |
| population targets versus closed-form normal moments | 4.10874878509905e-15 | 1e-10 | TRUE |
| population quadrature and truncation refinement | 2.1538326677728e-14 | 1e-08 | TRUE |
| updated constant-weight identities | 5.39568389967826e-14 | 1e-09 | TRUE |
| unchanged unweighted marginal point estimates | 0 | 1e-12 | TRUE |
| T2 complete-data point estimates | 1.11646353155184e-15 | 1e-10 | TRUE |
| T2 complete-data variance and HC3 SE | 2.77555756156289e-16 | 1e-10 | TRUE |
| summary versus direct replicate calculations | 3.46944695195361e-16 | 1e-12 | TRUE |
| bound on omitted population target tails | 2.12683371184768e-28 | 1e-20 | TRUE |

Population targets were obtained by quadrature over the specified covariate distribution, including rate floors and event weights, with shared gamma frailty integrated analytically. Refinement changed integration tolerance and normal-tail truncation from +/-10 to +/-12. Closed-form normal-moment checks and an explicit tail bound provide independent controls. Targets for added recurrence at death include the Bernoulli-mark contribution; T2 uses analytic complete-data moments.

A structural audit checked all 12,000 generated datasets (2.3 million subjects): one terminal row per subject, no recurrence after follow-up, consistent covariates and stream identifiers, correct subject-specific rate floors and frailty multiplication, the marked recurrent events at death, and exactly one event per subject in T2.

[Generated-data audit and distribution diagnostics](checks/generation_summary.csv)

Regression analysis evaluations with incomplete coefficient inference: updated 83; baseline 83. Errors were retained rather than replaced. Bias uses valid point estimates, including separately labeled GenPseudo-plus-lm fallbacks where regression inference failed. Coverage and SE calibration use their actual inference-evaluable subsets. All-attempted rejection bounds are retained in the summary tables.

Specifically, 41 of 1000 N2 datasets at total N=100 had nobody observed through horizon 3.5; both MCF and AUMCF regression inference failed for those same datasets in both versions. An additional 1 T2 MCF regression evaluation(s) at horizon 3.5 had incomplete coefficient inference in each version, due to a zero estimated SE for the covariate coefficient. Undefined Wald tests were retained as inference failures, not counted as nonrejections. Marginal calculations remained finite in these datasets; risk-set counts are retained separately.

[Fit diagnostics and evaluable counts](tables/diagnostic_summary.csv)

[Operation-condition summary](tables/condition_summary.csv)

At a true 5% rejection probability, MCSE is about 0.69 percentage points for 1,000 evaluable replicates and 0.97 percentage points for 500. The fixed budget was not enlarged based on observed results. There is no binary statistical pass/fail threshold, no model-family extrapolation, and no claim that simulations establish the theorem's analytic assumptions.

## Execution and reproducibility

Package builds were isolated under libraries/baseline and libraries/updated; source snapshots and SHA-256 hashes are saved. The runner used 4 workers, with summed analysis-process elapsed time 2.07 hours and maximum observed child-process RSS 391.6 MiB. This RSS is the maximum for one child, not the sum across concurrent workers. L'Ecuyer-CMRG streams start from seed 2026110701, with one stored stream per dataset. The initial timing batches are included in the fixed budget, not additional replicates.

Implementation notes: infinite-interval quadrature initially encountered exponential overflow in extreme normal tails; finite-tail quadrature with a saved error bound resolved this before simulation generation. Partial-summary bookkeeping was corrected during development. The unavailable SVG graphics backend was replaced by PNG and vector PDF export; its default R plot output was relocated into checks, and implicit plot output was disabled. No subject samples were replaced or resimulated in response to an estimate, p-value, or coverage result.

[Frozen final plan](inputs/plan.md)

[Source manifest](inputs/manifest.json)

[Reproduction instructions](README.md)

After verification, generated subject records, replicate-level outputs, installed package copies, and temporary artifacts were removed at the user's request. Final aggregate results, figures, numerical checks, seeds, and source scripts remain. Reproducing replicate-level analyses requires regenerating the simulations; the saved final results are unchanged.

[Population targets and refinement changes](inputs/population_targets.csv)

[Combined vector figure atlas](figures/figure_atlas.pdf)

## Figures

### MCF regression estimation error

![MCF regression estimation error](figures/figure_1a_bias_MCF.png)

[Vector PDF](figures/figure_1a_bias_MCF.pdf)

### AUMCF regression estimation error

![AUMCF regression estimation error](figures/figure_1b_bias_AUMCF.png)

[Vector PDF](figures/figure_1b_bias_AUMCF.pdf)

### MCF coefficient coverage

![MCF coefficient coverage](figures/figure_2a_coverage_MCF.png)

[Vector PDF](figures/figure_2a_coverage_MCF.pdf)

### AUMCF coefficient coverage

![AUMCF coefficient coverage](figures/figure_2b_coverage_AUMCF.png)

[Vector PDF](figures/figure_2b_coverage_AUMCF.pdf)

### MCF treatment and interaction type I error

![MCF treatment and interaction type I error](figures/figure_3a_type_I_error_MCF.png)

[Vector PDF](figures/figure_3a_type_I_error_MCF.pdf)

### AUMCF treatment and interaction type I error

![AUMCF treatment and interaction type I error](figures/figure_3b_type_I_error_AUMCF.png)

[Vector PDF](figures/figure_3b_type_I_error_AUMCF.pdf)

### MCF standard-error calibration

![MCF standard-error calibration](figures/figure_4a_SE_calibration_MCF.png)

[Vector PDF](figures/figure_4a_SE_calibration_MCF.pdf)

### AUMCF standard-error calibration

![AUMCF standard-error calibration](figures/figure_4b_SE_calibration_AUMCF.png)

[Vector PDF](figures/figure_4b_SE_calibration_AUMCF.pdf)

### Weighted AUMCF N0 N 100

![Weighted AUMCF N0 N 100](figures/figure_5_weighted_AUMCF_N0_N100.png)

[Vector PDF](figures/figure_5_weighted_AUMCF_N0_N100.pdf)

### Weighted AUMCF N0 N 300

![Weighted AUMCF N0 N 300](figures/figure_5_weighted_AUMCF_N0_N300.png)

[Vector PDF](figures/figure_5_weighted_AUMCF_N0_N300.pdf)

### Weighted AUMCF N1 N 100

![Weighted AUMCF N1 N 100](figures/figure_5_weighted_AUMCF_N1_N100.png)

[Vector PDF](figures/figure_5_weighted_AUMCF_N1_N100.pdf)

### Weighted AUMCF N1 N 300

![Weighted AUMCF N1 N 300](figures/figure_5_weighted_AUMCF_N1_N300.png)

[Vector PDF](figures/figure_5_weighted_AUMCF_N1_N300.pdf)

### Analytic single-event variance control

![Analytic single-event variance control](figures/figure_6_decreasing_variance_control.png)

[Vector PDF](figures/figure_6_decreasing_variance_control.pdf)

### High-frailty intercept studentization

![High-frailty intercept studentization](figures/figure_7_high_frailty_studentization.png)

[Vector PDF](figures/figure_7_high_frailty_studentization.pdf)
