# Simulation plan for the exact empirical derivative update

Date: November 7, 2026. Status: final plan; these simulations have not been run.

## Objective and scope

Assess finite-sample bias, standard-error calibration, confidence-interval coverage, and type I error following three MCC changes: exact empirical derivatives for MCF and AUMCF pseudo-values, consistent use of jump weights in the AUMCF plug-in estimate, and removal of the cumulative-maximum adjustment to pointwise MCF variance. Evaluate marginal estimators and identity-link pseudo-value regression separately because the changes affect different computation paths.

Use one fixed simulation budget of 12,000 distinct datasets. Analyze the same datasets with the pre-change and updated implementations. Execute the specified studies without intermediate approval checkpoints, data-dependent replication extensions, or requirements that the updated implementation reproduce known incorrect behavior. Report all completed cells and failures. This is a focused statistical regression study, not a verification of the empirical-process assumptions or a guarantee of calibration in every population.

## Common design

Let N denote the total number of subjects, not the number per arm. Independently for each subject, generate A from Bernoulli(0.5) and Z from the standard normal distribution, independently of one another. Use W = (1, A, Z, AZ) and fit `PseudoReg(~ A * Z, ...)` with an intercept. Do not condition on equal arm sizes or redraw samples to balance treatment assignments.

Use administrative censoring at time 4 and fixed analysis horizons 2 and 3.5. Analyze both `type = "MCF"` and `type = "AUC"`; the latter denotes AUMCF, without division by the horizon. Reuse each dataset at both horizons and for both estimands. All inference uses two-sided normal Wald tests at level 0.05 and matching 95% confidence intervals. Do not select horizons from the observed data.

Except for the single-event control described below, conditional on covariates and frailty, simulate a homogeneous Poisson recurrent-event process with rate F times lambda and a death time with exponential rate F times delta. Generate these independently conditional on covariates and frailty. Set lambda and delta to their scenario-specific rates after applying the generator's lower rate floor of 0.05, and then multiply by frailty. For positive frailty variance v, draw F from Gamma(shape = 1/v, rate = 1/v); otherwise F = 1. Thus frailty has mean one and variance v and is shared by recurrence and death. Generate random censoring independently of covariates, frailty, recurrent events, and death, with the scenario-specific exponential rate. Rate zero means no random censoring. Observe recurrence through the minimum of death, random censoring, and time 4, and retain one censoring or death row per subject, including subjects with no recurrent events.

Use the current single-event-type `GenData()` path for these continuous-time scenarios, recording all arguments explicitly. In particular, supply the intercept and all three covariate coefficients rather than relying on defaults. Neither the generation nor the truth calculation may omit the rate floors.

## Study 1: Null calibration

The following rates are defined before frailty multiplication. Treatment affects neither process, so the population treatment and treatment-by-Z regression coefficients are zero even when the working conditional mean is nonlinear.

| ID | Configuration | Recurrent rate lambda(Z) | Death rate delta(Z) | Random censoring rate | Frailty variance v |
| --- | --- | --- | --- | --- | --- |
| N0 | No random censoring | 1 | 0.25 | 0 | 0 |
| N1 | Standard censoring with a prognostic covariate | max(1.5^Z, 0.05) | 0.25 | 0.25 | 0 |
| N2 | More deaths and censoring | max(1.5^Z, 0.05) | max(0.5 times 1.5^Z, 0.05) | 0.50 | 0 |
| N3 | Strong recurrence–death dependence | max(1.5^Z, 0.05) | max(0.25 times 1.5^Z, 0.05) | 0.25 | 3 |

Use N = 100 and 300, with 1,000 replicates per scenario/sample-size combination: 8,000 distinct datasets. The primary type I error outcomes are the separate Wald rejection rates for the treatment coefficient and treatment-by-Z coefficient. These are per-contrast rates; do not pool coefficients or interpret the probability of any rejection as a test at level 0.05. Report all four coefficients for bias and coverage.

Also assess the marginal MCF and AUMCF estimates against their population means. Their calibration tests are centered at the known, generally nonzero population value; do not test an event burden of zero.

## Study 2: Bias with nonzero treatment effects

For each row, apply the 0.05 rate floors after combining treatment and covariate effects and before multiplying by F. Random censoring has rate 0.25 in every configuration.

| ID | Configuration | Recurrent rate lambda(A,Z) | Death rate delta(A,Z) | Frailty variance v |
| --- | --- | --- | --- | --- |
| B1 | Treatment affects recurrence | max(0.75^A times 1.5^Z, 0.05) | 0.25 | 0 |
| B2 | Treatment affects death | max(1.5^Z, 0.05) | max(0.25 times 0.75^A, 0.05) | 0 |
| B3 | Treatment affects recurrence with strong dependence | max(0.75^A times 1.5^Z, 0.05) | 0.25 | 3 |

Use N = 100 and 300, with 500 replicates per scenario/sample-size combination: 3,000 distinct datasets. Assess marginal and coefficient bias, variance calibration, and coverage. Report power for testing the treatment coefficient against zero. Do not label rejection under a nonzero target as type I error. Report the interaction's population target explicitly rather than assuming that the absence of a generating log-rate interaction implies a zero additive-scale regression interaction.

Retain intercept results, particularly in B3. The earlier validation recorded substantial high-frailty MCF intercept undercoverage for both the old plug-in IF and the exact derivative construction. That prior finding motivates attention to skewness and studentization; it does not establish the calibration of this new scenario or constitute a failure caused by the update.

## Study 3: Targeted controls

Use N = 100 and 500 replicates for each of the following two configurations: 1,000 distinct datasets. Generate A and Z and fit the same model as above. Neither configuration has a treatment effect, so report treatment and interaction type I error as well as marginal and coefficient bias and coverage.

### T1: A recurrent event at death

Use N1, and independently assign each subject a Bernoulli(0.4) mark. A marked subject experiences one additional recurrent event at the latent death time. Include this extra event in the observed records only when death is observed by time 4. Preserve the original continuous death time exactly and store the recurrence before the death row at that shared time. The mark is independent of all other random variables. This construction tests the corrected recurrence-before-death convention without introducing atoms into the terminal-time distribution.

For a fixed covariate value, the additional conditional MCF is 0.4 times P(D <= t given W), and the additional conditional AUMCF is its integral through the analysis horizon. Include these contributions in the population targets; appending events while retaining N1's original truth would create spurious bias.

### T2: Decreasing pointwise variance

Generate one event time T per subject independently from Uniform(0,4), independently of A and Z. Every subject has exactly one recurrent event and a censoring row at time 4. There are no deaths or random censoring. Construct these records directly rather than using `GenData()`, whose positive death-rate floor would change the intended control.

For 0 < tau < 4, the individual complete-data outcomes are I(T <= tau) for MCF and (tau - T)_+ for AUMCF. Their population means and variances are

$$
\theta_\mu(\tau)=\tau/4,\qquad \operatorname{Var}\{I(T\le\tau)\}=(\tau/4)(1-\tau/4),
$$

$$
\theta_\alpha(\tau)=\tau^2/8,\qquad \operatorname{Var}\{(\tau-T)_+\}=\tau^3/12-\tau^4/64.
$$

Divide these individual variances by N to obtain the marginal estimator variances. The MCF variance decreases between the two analysis horizons, 2 and 3.5. Compare the reported variances with these analytic values and with the empirical sampling variances. Regression has the corresponding mean as its population intercept and all three slopes equal to zero. This is also a control for inference based on ordinary independent outcomes.

## Weighted-outcome analyses

Reuse all 4,000 N0 and N1 datasets from Study 1 at both horizons and for both estimands, with two additional weighting schemes. The first gives every recurrent event weight 2. The second gives every recurrent event for a subject weight g(Z) = 1 + 0.5 I(Z > 0). Keep terminal-row weights at 1; only recurrent-event weights contribute to the outcome. Pass weights explicitly through every applicable public API, including marginal AUMCF calculations. Weighted analyses are secondary and add no generated datasets.

For constant weight 2, compare directly with the unweighted analysis: point estimates and regression coefficients must double, SEs must double, covariance matrices must quadruple, and standardized tests must agree when their null targets are scaled accordingly. Record these numerical identities alongside sampling summaries.

For g(Z), the conditional population outcome is g(Z) times its unweighted counterpart. Compute new marginal and regression targets using this weighted conditional mean. Do not multiply the unweighted regression coefficients by an average weight. Treatment and interaction remain null because A is independent of Z and does not affect either process.

## Population targets

For the Poisson/death scenarios, define L_v(t; delta) = E[exp(-F delta t)]. It equals exp(-delta t) when v = 0 and (1 + v delta t)^(-1/v) when v > 0. Conditional on W, the population means are

$$
\mu(\tau\mid W)=\frac{\lambda(W)}{\delta(W)}\{1-L_v(\tau;\delta(W))\},
$$

$$
\alpha(\tau\mid W)=\frac{\lambda(W)}{\delta(W)}\left\{\tau-\int_0^\tau L_v(t;\delta(W))\,dt\right\}.
$$

These formulas integrate out the shared frailty. For T1, add the marked-death contributions specified above; for T2, use its explicit moments. Apply the appropriate event weight to the conditional mean before computing weighted targets. Random censoring does not enter these population event-burden targets.

For each scenario, horizon, estimand, and weighting scheme, compute the marginal target theta = E[theta(W)] and the regression target

$$
\beta_0=\{E(WW^\top)\}^{-1}E\{W\theta(W)\}.
$$

Use the specified Bernoulli/normal population distribution, not the realized covariates of each replicate. Sum over A and integrate over Z using deterministic quadrature, splitting at Z = 0 for the discontinuous weight and at rate-floor boundaries where relevant. Refine the quadrature once and save the change in every target; aim for agreement within 10^-8 times max(1, absolute target). Resolve a numerically inaccurate target within the affected calculation rather than withholding unrelated scenarios. Compute targets independently of the empirical pseudo-values. The generating log-rate coefficients are not substitutes for these projection coefficients.

## Implementations and analysis paths

Freeze the updated source, including its uncommitted changes, and the archived pre-change source at `development/proof_verification/runs/20261106T235111Z/snapshot/MCC`. Record source-file hashes for both; the package version and Git commit alone do not identify these implementations. Rebuild each from source into an isolated library and run them in separate R processes. Generate each dataset once with the recorded current DGP and read those same records and weights in both analysis processes. Do not regenerate datasets using each package version's random-number stream.

Sort the shared input records by subject, time, and terminal indicator, putting recurrent rows before a censoring or death row at the same time. Use this same ordering in both implementations so the baseline's row-order sensitivity does not confound the intended comparisons.

For marginal MCF, use `CalcMCF()` evaluated at the largest grid time no greater than the requested horizon, with zero MCF and zero variance before the first grid time. Its estimated variance is `var_mcf / N`, equivalently `se_mcf^2`. For marginal AUMCF, calculate the weighted-increment point estimate and use `VarAUC(..., jump_weights = ..., return_psi = TRUE)` to obtain variance `mean(psi^2) / N`. `VarAUC()` without `return_psi` returns the mean squared contribution, not the variance already divided by N. Preserve the requested horizon in AUMCF time weights. Use `PseudoReg()` and its reported HC3-plus-second-order covariance for regression; do not substitute the covariance from its embedded ordinary `lm` fit.

Compute marginal paths and contributions once per dataset, implementation, and weighting scheme where possible, then reuse them across horizons. Run one regression per horizon and estimand. The 12,000 unweighted datasets require 48,000 regression fits per implementation; the two extra weighting schemes on 4,000 existing datasets require another 32,000 fits. Thus the fixed budget is 80,000 regression fits per implementation, or 160,000 across both versions, plus marginal calculations. Record elapsed time and peak memory so this focused study's computational cost is explicit. No bootstrap, permutation, or exhaustive Hessian simulations are required.

The pre-change comparison is descriptive. Expect agreement of unweighted marginal point estimates, but allow the intended finite-sample changes in pseudo-values, regression estimates, and standard errors. For weighted AUMCF and decreasing MCF variance, assess the updated result against population truth and the analytic controls, rather than treating agreement with the old bug as desirable. A failure to build or evaluate the baseline should be logged and should not prevent the updated implementation's other analyses from completing.

## Summaries and Monte Carlo uncertainty

For every scenario/sample-size/horizon/estimand/weighting/implementation combination, report the number of attempted and evaluable analyses, marginal estimation results, and all four coefficient results. Use the relevant population target for every bias and coverage calculation.

Report mean error, its Monte Carlo SE, empirical SD, RMSE, RMS reported SE divided by empirical SD, and 95% confidence-interval coverage. Define RMS reported SE as sqrt(mean(SE^2)). Report absolute bias on the original scale and bias divided by empirical SD; do not use percentage bias for targets equal or close to zero. Report studentized-error quantiles at probabilities 0.025, 0.5, and 0.975. Retain the two Wald tail rejection rates separately to identify asymmetric calibration.

Use all valid point estimates for the primary bias, SD, and RMSE summaries. For the RMS-SE/SD ratio, calculate both quantities on the same inference-evaluable subset and report that subset's count. Use the inference-evaluable subset for coverage and studentized summaries as well. Define signed bias as mean(estimate - target) and report its magnitude separately as absolute bias.

For primary null contrasts and the targeted null controls, report the proportion with a two-sided p-value below 0.05 and its 95% Wilson binomial interval. For marginal tests, center the statistic at the population mean. In the nonnull study, report coverage of the true coefficient and treatment power against zero as distinct quantities. Coverage failure and rejection of the corresponding true point null are complementary summaries of the same Wald interval, not independent evidence.

For paired old/new comparisons, retain estimate and SE differences and the counts rejected by both versions, by neither, and by only one version. Estimate the rejection-rate difference from the replicate-level differences of rejection indicators and calculate its Monte Carlo SE as the sample SD of those differences divided by the square root of the paired evaluable count. Use analogous paired differences for bias and coverage. Report failures specific to each version alongside results restricted to paired evaluable datasets.

At a true rejection rate of 0.05, 1,000 replicates give Monte Carlo SE about 0.0069, and 500 give about 0.0097; approximate 95% half-widths are 1.35 and 1.91 percentage points. Use actual evaluable counts for the reported uncertainty. These runs can reveal material bias or calibration problems but will not resolve every difference of one percentage point. Report small or uncertain differences as such. Do not treat an interval containing 0.05, or a nonsignificant old/new difference, as proof of satisfactory calibration. The cellwise intervals are descriptive and carry no simultaneous-coverage claim across the study. Do not add a binary pass/fail tolerance or extend selected cells based on the results; any later expansion is a separate study.

## Failures and reproducibility

Preserve each generated dataset's identifier, scenario, N, replicate number, RNG stream, analysis horizon, estimand, weights, implementation, and result status. Use reproducible independent RNG streams indexed by scenario/sample size/replicate, with separate namespaces for this study and earlier verification work. Save the source manifest, R and dependency versions, generator arguments, population targets and refinement differences, and run configuration with the output.

Do not discard or replace samples with rank-deficient designs, exhausted risk sets, unit leverage, zero or nonfinite SEs, insufficient follow-up, or other errors. Store point-estimation success separately from inference success: a valid point estimate can contribute to bias summaries even when a Wald statistic is undefined. Report bias and coverage with their actual, potentially different evaluable denominators and label them conditional on evaluability. For each rejection rate, also report the all-attempted lower and upper bounds obtained by treating all unevaluable tests as nonrejections or rejections. Undefined SEs are failures, not automatic nonrejections. Retain warning categories and counts, separating numerical or statistical problems from existing deprecation warnings.

## Deliverables

Save configuration and population-target tables, replicate-level result files, failure and warning logs, and tidy summaries. Provide a concise report with bias, variance calibration, coverage, and type I error by configuration; paired old/new differences; weighted-scaling controls; and the analytic variance comparison for T2. Include plots of coefficient bias, rejection rates with Monte Carlo intervals, and empirical SD versus RMS reported SE, retaining intercept results and both estimands. Discuss evidence of improvement, deterioration, unchanged limitations, and uncertainty. Keep this study's output separate from prior verification runs and make no additional package, manuscript, or replication-output changes as part of executing the plan.
