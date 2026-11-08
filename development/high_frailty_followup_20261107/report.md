# High-frailty undercoverage: sample-size investigation

Completed targeted follow-up. The analysis contains 20,000 distinct datasets and 600,000 marginal/coefficient records. The fixed design adds 17,000 new datasets and reuses 3,000 original datasets; paired package versions are not counted as separate datasets. The fixed design uses 1,000 replicates per scenario/sample-size cell at total N=100, 300, 600, 1200, and 2400, for horizons 2 and 3.5 and both estimands. The inherited cutoff is November 8, 2026, 8:00 a.m. PST (16:00 UTC).

N3 has a prognostic covariate in both recurrence and death rates, with no treatment effect. B3 has a recurrent-event treatment rate ratio of 0.75 and covariate rate ratio 1.5, with covariate-independent death. Both use shared mean-one gamma frailty with variance 3 and independent exponential random censoring of rate 0.25. Both pre-change and exact-derivative implementations were evaluated on identical censored records. The complete-follow-up controls remove random censoring and use independent datasets.

## Does undercoverage diminish with N?

From N=100 to N=2400, estimated coverage increased in 16 of 16 targeted intercept/covariate cells; 12 cellwise Monte Carlo intervals for the change excluded zero in the direction of improvement. The observed endpoint changes ranged from +0.40 to +6.50 percentage points. These endpoint comparisons summarize the evidence without imposing monotonicity at intermediate sample sizes or making a simultaneous-inference claim.

At N=2400, coverage in these cells ranged from 93.8% to 95.7%. In 0 cells the upper end of the cellwise 95% Monte Carlo interval remained below 95%. An interval including 95% is not proof of exact nominal coverage, and larger samples do not guarantee satisfactory finite-sample behavior for every coefficient.

The simulations support diminishing undercoverage in these selected high-frailty settings. Improvement is clearest for the originally undercovered reference-arm intercepts and B3 covariate slopes; N3 covariate coverage was already closer to nominal. The evidence supports a finite-sample convergence pattern, not a proof of the asymptotic limit or a universal sample-size threshold.

The following tables retain the coefficients with the clearest original undercoverage. They show coverage and 95% Wilson Monte Carlo intervals, rather than treating an individual increase or an interval containing 95% as proof of asymptotic correctness. All four regression coefficients, marginal estimators, both horizons, and both implementations are retained in the linked tables and figures.

### Updated censored regression, horizon 2

| Scenario | Estimand | Coefficient | N=100 | N=300 | N=600 | N=1200 | N=2400 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| N3 | MCF | (Intercept) | 90.2% [88.2%, 91.9%] | 93.2% [91.5%, 94.6%] | 94.1% [92.5%, 95.4%] | 95.1% [93.6%, 96.3%] | 94.8% [93.2%, 96.0%] |
| N3 | MCF | Z | 93.7% [92.0%, 95.0%] | 94.5% [92.9%, 95.8%] | 94.2% [92.6%, 95.5%] | 95.4% [93.9%, 96.5%] | 95.2% [93.7%, 96.4%] |
| N3 | AUMCF | (Intercept) | 91.3% [89.4%, 92.9%] | 93.4% [91.7%, 94.8%] | 94.0% [92.4%, 95.3%] | 94.2% [92.6%, 95.5%] | 95.3% [93.8%, 96.4%] |
| N3 | AUMCF | Z | 93.3% [91.6%, 94.7%] | 94.9% [93.4%, 96.1%] | 94.1% [92.5%, 95.4%] | 95.3% [93.8%, 96.4%] | 95.2% [93.7%, 96.4%] |
| B3 | MCF | (Intercept) | 89.0% [86.9%, 90.8%] | 91.0% [89.1%, 92.6%] | 93.5% [91.8%, 94.9%] | 96.1% [94.7%, 97.1%] | 94.5% [92.9%, 95.8%] |
| B3 | MCF | Z | 88.3% [86.2%, 90.1%] | 91.4% [89.5%, 93.0%] | 92.0% [90.2%, 93.5%] | 92.6% [90.8%, 94.1%] | 93.8% [92.1%, 95.1%] |
| B3 | AUMCF | (Intercept) | 90.1% [88.1%, 91.8%] | 92.4% [90.6%, 93.9%] | 93.4% [91.7%, 94.8%] | 96.0% [94.6%, 97.0%] | 94.5% [92.9%, 95.8%] |
| B3 | AUMCF | Z | 88.2% [86.1%, 90.1%] | 93.0% [91.2%, 94.4%] | 91.5% [89.6%, 93.1%] | 92.6% [90.8%, 94.1%] | 94.3% [92.7%, 95.6%] |

### Updated censored regression, horizon 3.5

| Scenario | Estimand | Coefficient | N=100 | N=300 | N=600 | N=1200 | N=2400 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| N3 | MCF | (Intercept) | 90.6% [88.6%, 92.3%] | 93.5% [91.8%, 94.9%] | 92.8% [91.0%, 94.2%] | 94.9% [93.4%, 96.1%] | 94.8% [93.2%, 96.0%] |
| N3 | MCF | Z | 95.3% [93.8%, 96.4%] | 95.5% [94.0%, 96.6%] | 93.9% [92.2%, 95.2%] | 95.6% [94.1%, 96.7%] | 95.7% [94.3%, 96.8%] |
| N3 | AUMCF | (Intercept) | 90.7% [88.7%, 92.3%] | 94.0% [92.4%, 95.3%] | 94.2% [92.6%, 95.5%] | 94.8% [93.2%, 96.0%] | 94.0% [92.4%, 95.3%] |
| N3 | AUMCF | Z | 94.2% [92.6%, 95.5%] | 94.7% [93.1%, 95.9%] | 93.9% [92.2%, 95.2%] | 95.2% [93.7%, 96.4%] | 95.3% [93.8%, 96.4%] |
| B3 | MCF | (Intercept) | 89.4% [87.3%, 91.2%] | 92.1% [90.3%, 93.6%] | 92.7% [90.9%, 94.2%] | 95.0% [93.5%, 96.2%] | 95.4% [93.9%, 96.5%] |
| B3 | MCF | Z | 87.9% [85.7%, 89.8%] | 90.3% [88.3%, 92.0%] | 92.2% [90.4%, 93.7%] | 92.9% [91.1%, 94.3%] | 94.4% [92.8%, 95.7%] |
| B3 | AUMCF | (Intercept) | 90.3% [88.3%, 92.0%] | 91.8% [89.9%, 93.3%] | 93.5% [91.8%, 94.9%] | 96.6% [95.3%, 97.6%] | 94.6% [93.0%, 95.8%] |
| B3 | AUMCF | Z | 88.4% [86.3%, 90.2%] | 92.0% [90.2%, 93.5%] | 92.5% [90.7%, 94.0%] | 92.6% [90.8%, 94.1%] | 94.1% [92.5%, 95.4%] |

| Scenario | Estimand | Horizon | Coefficient | N=2400 minus N=100 | 95% Monte Carlo interval |
| --- | --- | --- | --- | --- | --- |
| B3 | AUMCF | 2 | (Intercept) | +4.40 pp | [+2.07, +6.73] pp |
| B3 | AUMCF | 2 | Z | +6.10 pp | [+3.64, +8.56] pp |
| B3 | MCF | 2 | (Intercept) | +5.50 pp | [+3.10, +7.90] pp |
| B3 | MCF | 2 | Z | +5.50 pp | [+3.01, +7.99] pp |
| B3 | AUMCF | 3.5 | (Intercept) | +4.30 pp | [+1.99, +6.61] pp |
| B3 | AUMCF | 3.5 | Z | +5.70 pp | [+3.24, +8.16] pp |
| B3 | MCF | 3.5 | (Intercept) | +6.00 pp | [+3.69, +8.31] pp |
| B3 | MCF | 3.5 | Z | +6.50 pp | [+4.03, +8.97] pp |
| N3 | AUMCF | 2 | (Intercept) | +4.00 pp | [+1.82, +6.18] pp |
| N3 | AUMCF | 2 | Z | +1.90 pp | [-0.14, +3.94] pp |
| N3 | MCF | 2 | (Intercept) | +4.60 pp | [+2.30, +6.90] pp |
| N3 | MCF | 2 | Z | +1.50 pp | [-0.51, +3.51] pp |
| N3 | AUMCF | 3.5 | (Intercept) | +3.30 pp | [+0.97, +5.63] pp |
| N3 | AUMCF | 3.5 | Z | +1.10 pp | [-0.85, +3.05] pp |
| N3 | MCF | 3.5 | (Intercept) | +4.20 pp | [+1.93, +6.47] pp |
| N3 | MCF | 3.5 | Z | +0.40 pp | [-1.42, +2.22] pp |

The change intervals use independent-replicate Monte Carlo SEs across sample sizes. They are descriptive cellwise intervals without multiplicity adjustment. The B3 N=100 and N=300 estimates combine the original 500 replicates with 500 new replicates; the original-versus-new table below separates this top-up from the sample-size comparison. Adjacent sample-size results need not be monotone because coverage is estimated with finite Monte Carlo precision.

[All coverage, tail, bias, SE, and score-concentration summaries](tables/summary.csv)

### Marginal estimators and null treatment contrasts

| Scenario | Marginal estimand | N=100 | N=300 | N=600 | N=1200 | N=2400 |
| --- | --- | --- | --- | --- | --- | --- |
| N3 | MCF | 92.1% [90.3%, 93.6%] | 92.9% [91.1%, 94.3%] | 94.9% [93.4%, 96.1%] | 94.9% [93.4%, 96.1%] | 94.3% [92.7%, 95.6%] |
| N3 | AUMCF | 93.2% [91.5%, 94.6%] | 93.4% [91.7%, 94.8%] | 95.1% [93.6%, 96.3%] | 95.8% [94.4%, 96.9%] | 95.3% [93.8%, 96.4%] |
| B3 | MCF | 91.8% [89.9%, 93.3%] | 93.8% [92.1%, 95.1%] | 94.5% [92.9%, 95.8%] | 95.5% [94.0%, 96.6%] | 94.4% [92.8%, 95.7%] |
| B3 | AUMCF | 91.8% [89.9%, 93.3%] | 93.5% [91.8%, 94.9%] | 95.3% [93.8%, 96.4%] | 95.0% [93.5%, 96.2%] | 95.7% [94.3%, 96.8%] |

These are marginal 95% interval coverages at horizon 3.5. Marginal estimators do not involve the reference-arm regression parameterization; their small-sample coverage must be assessed separately. Both horizons are retained in the complete summaries.

| Estimand | N3 null coefficient | N=100 | N=300 | N=600 | N=1200 | N=2400 |
| --- | --- | --- | --- | --- | --- | --- |
| MCF | A | 6.5% [5.1%, 8.2%] | 5.4% [4.2%, 7.0%] | 5.1% [3.9%, 6.6%] | 5.0% [3.8%, 6.5%] | 4.3% [3.2%, 5.7%] |
| MCF | A:Z | 3.0% [2.1%, 4.3%] | 5.2% [4.0%, 6.8%] | 5.0% [3.8%, 6.5%] | 3.6% [2.6%, 4.9%] | 5.2% [4.0%, 6.8%] |
| AUMCF | A | 7.0% [5.6%, 8.8%] | 5.1% [3.9%, 6.6%] | 5.1% [3.9%, 6.6%] | 4.8% [3.6%, 6.3%] | 6.2% [4.9%, 7.9%] |
| AUMCF | A:Z | 3.4% [2.4%, 4.7%] | 4.6% [3.5%, 6.1%] | 4.5% [3.4%, 6.0%] | 4.1% [3.0%, 5.5%] | 4.4% [3.3%, 5.9%] |

The N3 treatment and interaction targets are exactly zero. This table reports two-sided 5% Wald type I error and its 95% Monte Carlo interval at horizon 3.5, computed as one minus coverage. B3 has nonzero treatment projection coefficients and a generally nonzero additive interaction projection, so its rejection rates are not labeled type I error.

## What explains the small-sample behavior?

A normal-Wald interval depends on the distribution of the studentized error, not only on unbiased point estimation or the average SE scale. Positive association between estimation error and estimated SE means that negative errors tend to be divided by smaller SEs, while positive errors tend to be divided by larger SEs. This can produce a heavy negative studentized tail even when unstudentized errors are positively skewed and RMS SE is close to empirical SD. The diagnostics below assess this explanation; correlations are associations rather than a complete causal decomposition.

| Scenario | N | Term | Wald coverage | Constant-SD diagnostic | Bias / SD | RMS SE / SD | SE CV | Error-SE correlation | Lower / upper tail | Median largest variance share |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| N3 | 100 | (Intercept) | 90.6% | 95.6% | 0.042 | 0.98 | 0.337 | 0.829 | 9.0% / 0.4% | 0.346 |
| N3 | 100 | Z | 95.3% | 94.3% | -0.00178 | 1.04 | 0.478 | 0.34 | 3.8% / 0.9% | 0.375 |
| N3 | 300 | (Intercept) | 93.5% | 95.5% | -0.042 | 1.03 | 0.188 | 0.74 | 5.6% / 0.9% | 0.213 |
| N3 | 300 | Z | 95.5% | 95.0% | 0.0292 | 1.04 | 0.285 | 0.422 | 3.3% / 1.2% | 0.278 |
| N3 | 600 | (Intercept) | 92.8% | 94.7% | -0.0419 | 0.982 | 0.138 | 0.77 | 5.6% / 1.6% | 0.152 |
| N3 | 600 | Z | 93.9% | 94.8% | -0.00695 | 1 | 0.213 | 0.352 | 4.0% / 2.1% | 0.217 |
| N3 | 1200 | (Intercept) | 94.9% | 95.2% | 0.00669 | 1.03 | 0.0972 | 0.722 | 3.2% / 1.9% | 0.104 |
| N3 | 1200 | Z | 95.6% | 95.0% | -0.0208 | 1.02 | 0.153 | 0.337 | 3.5% / 0.9% | 0.167 |
| N3 | 2400 | (Intercept) | 94.8% | 95.1% | 0.00399 | 1.01 | 0.069 | 0.726 | 3.2% / 2.0% | 0.0688 |
| N3 | 2400 | Z | 95.7% | 95.4% | 0.0255 | 1.04 | 0.118 | 0.403 | 2.8% / 1.5% | 0.128 |
| B3 | 100 | (Intercept) | 89.4% | 95.2% | 0.00433 | 0.991 | 0.411 | 0.785 | 9.9% / 0.7% | 0.366 |
| B3 | 100 | Z | 87.9% | 95.3% | 0.0119 | 1.03 | 0.659 | 0.796 | 11.5% / 0.6% | 0.413 |
| B3 | 300 | (Intercept) | 92.1% | 95.4% | 0.0212 | 0.982 | 0.253 | 0.733 | 6.3% / 1.6% | 0.234 |
| B3 | 300 | Z | 90.3% | 95.7% | 0.0156 | 1.02 | 0.461 | 0.718 | 9.2% / 0.5% | 0.351 |
| B3 | 600 | (Intercept) | 92.7% | 95.4% | -0.023 | 0.947 | 0.169 | 0.765 | 5.9% / 1.4% | 0.174 |
| B3 | 600 | Z | 92.2% | 95.4% | -0.0522 | 1.01 | 0.358 | 0.724 | 7.4% / 0.4% | 0.3 |
| B3 | 1200 | (Intercept) | 95.0% | 95.4% | 0.0152 | 1.05 | 0.129 | 0.669 | 3.6% / 1.4% | 0.127 |
| B3 | 1200 | Z | 92.9% | 95.1% | -0.0141 | 0.987 | 0.313 | 0.695 | 6.5% / 0.6% | 0.247 |
| B3 | 2400 | (Intercept) | 95.4% | 95.3% | 0.0427 | 1.01 | 0.0936 | 0.696 | 2.6% / 2.0% | 0.088 |
| B3 | 2400 | Z | 94.4% | 95.2% | 0.0411 | 0.998 | 0.234 | 0.664 | 4.4% / 1.2% | 0.202 |

The constant-SD diagnostic replaces replicate-specific SEs by the empirical sampling SD within a cell. It uses simulation truth and a common SD estimated from the same Monte Carlo replicates. It is neither an implementable interval nor an independently calibrated oracle benchmark; ordinary binomial intervals are deliberately not attached to it. Error-SE correlation can remain positive as N increases: shrinking relative SE variation, rather than vanishing correlation, is what makes this source of studentization distortion less important.

Across the targeted censored regression cells, absolute estimated bias was at most 0.0611 sampling SD. For the B3 MCF covariate slope at horizon 3.5, SE CV declined from 0.659 to 0.234, while the median largest subject variance share declined from 41.3% to 20.2%. Thus variance contributions remain concentrated even in the largest samples. At N=2400, B3 AUMCF slope tail errors were still 4.8% and 1.1%, versus nominal 2.5% each. Two-sided coverage approaching 95% should not be confused with symmetric or fully calibrated one-sided tails.

The interaction model also matters. It is equivalent to separate arm-specific regressions with intercepts alpha_0 and alpha_1 and slopes gamma_0 and gamma_1: the reported intercept is alpha_0, the Z coefficient is gamma_0, treatment is alpha_1-alpha_0, and interaction is gamma_1-gamma_0. The reference-arm coefficients are therefore estimated from an OLS regression with roughly N/2 rows, although censored pseudo-responses depend on the pooled sample. Under N3, treatment is null and swapping arm labels reverses treatment and interaction estimates while preserving their SEs. Their null studentized distributions are symmetric in law, unlike the reference-arm coefficients. This explains why substantial asymmetry can be coefficient-specific rather than a failure affecting every Wald contrast equally.

This reparameterization is explanatory, not an interval correction. Transforming an alternative parameterization back to the original reference-arm coefficients reproduces the original estimates and covariance, so centering treatment alone cannot repair coverage for those original targets.

The two high-frailty scenarios have different covariate-tail behavior. In N3 the rate ratio lambda/delta is at most 4, so the conditional MCF is bounded by 4. In B3 death rate is independent of Z and the conditional MCF is proportional to the floored log-linear recurrent rate. Large positive Z can therefore create more concentrated outcome and regression-score contributions in B3. The observed variance-share trends and differing coverage curves should be interpreted in that light, not attributed to frailty alone.

### Context: undercoverage is not exclusive to high frailty

| Original scenario | N | Estimand | Coefficient | Replicates | Coverage [95% MC interval] |
| --- | --- | --- | --- | --- | --- |
| B1 | 100 | MCF | (Intercept) | 500 | 94.0% [91.6%, 95.8%] |
| B1 | 100 | MCF | Z | 500 | 91.6% [88.8%, 93.7%] |
| B1 | 100 | AUMCF | (Intercept) | 500 | 94.0% [91.6%, 95.8%] |
| B1 | 100 | AUMCF | Z | 500 | 90.8% [87.9%, 93.0%] |
| B1 | 300 | MCF | (Intercept) | 500 | 94.6% [92.3%, 96.3%] |
| B1 | 300 | MCF | Z | 500 | 92.6% [90.0%, 94.6%] |
| B1 | 300 | AUMCF | (Intercept) | 500 | 94.8% [92.5%, 96.4%] |
| B1 | 300 | AUMCF | Z | 500 | 92.8% [90.2%, 94.8%] |

B1 has the same recurrent-event and death rate specifications as B3 but zero shared-frailty variance. These original-study results use 500 replicates per cell and are contextual, not additional follow-up observations. They show why a blanket explanation in terms of frailty alone would be incomplete: some reference-arm covariate undercoverage was already present without shared frailty. The targeted larger-N and complete-follow-up comparisons assess the behavior of the selected high-frailty settings directly.

## Complete-follow-up controls

With no random censoring, exact derivative pseudo-values equal observed individual complete-data MCF or AUMCF outcomes and the second-order contribution is zero. These controls use ordinary OLS with HC3 on independent outcomes. They test whether pseudo-value dependence and censoring are necessary for the coverage pattern, without proposing an alternative interval for censored data. All population targets remain unchanged. The independently checked public-package identities are reported below.

| Scenario | Estimand | Term | N=100 | N=300 | N=600 | N=1200 | N=2400 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| N3 | MCF | (Intercept) | 92.5% [90.7%, 94.0%] | 95.2% [93.7%, 96.4%] | 93.9% [92.2%, 95.2%] | 95.1% [93.6%, 96.3%] | 95.5% [94.0%, 96.6%] |
| N3 | MCF | Z | 93.8% [92.1%, 95.1%] | 93.7% [92.0%, 95.0%] | 94.8% [93.2%, 96.0%] | 95.4% [93.9%, 96.5%] | 95.7% [94.3%, 96.8%] |
| N3 | AUMCF | (Intercept) | 92.1% [90.3%, 93.6%] | 95.0% [93.5%, 96.2%] | 94.8% [93.2%, 96.0%] | 94.9% [93.4%, 96.1%] | 95.1% [93.6%, 96.3%] |
| N3 | AUMCF | Z | 93.0% [91.2%, 94.4%] | 92.8% [91.0%, 94.2%] | 94.3% [92.7%, 95.6%] | 95.5% [94.0%, 96.6%] | 95.6% [94.1%, 96.7%] |
| B3 | MCF | (Intercept) | 89.7% [87.7%, 91.4%] | 94.6% [93.0%, 95.8%] | 94.1% [92.5%, 95.4%] | 94.2% [92.6%, 95.5%] | 94.3% [92.7%, 95.6%] |
| B3 | MCF | Z | 88.3% [86.2%, 90.1%] | 90.0% [88.0%, 91.7%] | 91.7% [89.8%, 93.3%] | 92.9% [91.1%, 94.3%] | 93.4% [91.7%, 94.8%] |
| B3 | AUMCF | (Intercept) | 90.6% [88.6%, 92.3%] | 94.0% [92.4%, 95.3%] | 93.9% [92.2%, 95.2%] | 93.3% [91.6%, 94.7%] | 94.3% [92.7%, 95.6%] |
| B3 | AUMCF | Z | 89.9% [87.9%, 91.6%] | 90.4% [88.4%, 92.1%] | 91.7% [89.8%, 93.3%] | 92.8% [91.0%, 94.2%] | 93.8% [92.1%, 95.1%] |

Undercoverage persists for ordinary HC3 regression on independent complete-data outcomes. For the B3 MCF covariate slope at horizon 3.5, coverage increases from 88.3% [86.2%, 90.1%] at N=100 to 93.4% [91.7%, 94.8%] at N=2400; the latter cellwise Monte Carlo interval still excludes 95%. Censoring and pseudo-value dependence are therefore not necessary for this pattern, and even N=2400 does not uniformly eliminate undercoverage. Differences between controls and censored analyses do not identify an additive causal contribution of censoring, because removing censoring also changes the information available and the sampling distribution.

## Original and independent B3 small-sample replication

| N | Estimand | Coefficient | Cohort | Replicates | Coverage [95% MC interval] |
| --- | --- | --- | --- | --- | --- |
| 100 | MCF | (Intercept) | fresh | 500 | 88.0% [84.9%, 90.6%] |
| 100 | MCF | Z | fresh | 500 | 87.0% [83.8%, 89.7%] |
| 100 | AUMCF | (Intercept) | fresh | 500 | 89.0% [86.0%, 91.5%] |
| 100 | AUMCF | Z | fresh | 500 | 86.8% [83.6%, 89.5%] |
| 300 | MCF | (Intercept) | fresh | 500 | 91.8% [89.1%, 93.9%] |
| 300 | MCF | Z | fresh | 500 | 90.6% [87.7%, 92.9%] |
| 300 | AUMCF | (Intercept) | fresh | 500 | 90.8% [87.9%, 93.0%] |
| 300 | AUMCF | Z | fresh | 500 | 92.0% [89.3%, 94.1%] |
| 100 | MCF | (Intercept) | inherited | 500 | 90.8% [87.9%, 93.0%] |
| 100 | MCF | Z | inherited | 500 | 88.8% [85.7%, 91.3%] |
| 100 | AUMCF | (Intercept) | inherited | 500 | 91.6% [88.8%, 93.7%] |
| 100 | AUMCF | Z | inherited | 500 | 90.0% [87.1%, 92.3%] |
| 300 | MCF | (Intercept) | inherited | 500 | 92.4% [89.7%, 94.4%] |
| 300 | MCF | Z | inherited | 500 | 90.0% [87.1%, 92.3%] |
| 300 | AUMCF | (Intercept) | inherited | 500 | 92.8% [90.2%, 94.8%] |
| 300 | AUMCF | Z | inherited | 500 | 92.0% [89.3%, 94.1%] |

The scenarios were selected because of their original coverage findings. Reporting original and fresh replicates separately prevents regression to the mean from being mistaken for an effect of increasing N. The pooled small-sample summaries use all specified replicates; no unfavorable replicates were discarded or replaced.

| Estimand | Horizon | Coefficient | Fresh low-N replicates | Large-N replicates | Fresh N=2400 minus fresh N=100 | 95% MC interval |
| --- | --- | --- | --- | --- | --- | --- |
| AUMCF | 2 | (Intercept) | 500 | 1000 | +5.50 pp | [+2.41, +8.59] pp |
| AUMCF | 2 | Z | 500 | 1000 | +7.90 pp | [+4.57, +11.23] pp |
| MCF | 2 | (Intercept) | 500 | 1000 | +5.30 pp | [+2.23, +8.37] pp |
| MCF | 2 | Z | 500 | 1000 | +7.20 pp | [+3.86, +10.54] pp |
| AUMCF | 3.5 | (Intercept) | 500 | 1000 | +5.60 pp | [+2.52, +8.68] pp |
| AUMCF | 3.5 | Z | 500 | 1000 | +7.30 pp | [+3.99, +10.61] pp |
| MCF | 3.5 | (Intercept) | 500 | 1000 | +7.40 pp | [+4.27, +10.53] pp |
| MCF | 3.5 | Z | 500 | 1000 | +7.40 pp | [+4.13, +10.67] pp |

This last comparison uses only the independent new B3 small-sample replicates and the fresh N=2400 replicates. It avoids including the original low-coverage observations that motivated selection of B3, at the cost of wider Monte Carlo uncertainty from 500 rather than 1,000 low-N replicates.

In this independent replication comparison, coverage changes ranged from +5.30 to +7.90 percentage points; 8 of 8 cellwise Monte Carlo intervals for the change excluded zero in the direction of improvement. This comparison is stronger evidence about the sample-size trend than the selected original observations alone.

## Paired package comparison and validation

The maximum absolute paired old/new regression-coverage difference was 0.10 percentage points. Each difference is based on identical censored records, with the original baseline imported for the inherited cases and both packages run on the fresh cases. The paired table retains discordance counts and Monte Carlo SEs; absence of observed discordance is not proof of exact equality or equivalence.

[Paired old/new coverage and estimate comparisons](tables/paired_implementations.csv)

| Check | Error / discrepancy | Tolerance | Passed |
| --- | --- | --- | --- |
| variance contribution identity | 1.60982338570648e-14 | 1e-09 | TRUE |
| replay record count | 0 | 0 | TRUE |
| inherited updated estimates reproduced | 0 | 1e-12 | TRUE |
| inherited updated SEs reproduced | 0 | 1e-12 | TRUE |
| complete-data identity count | 0 | 0 | TRUE |
| complete-data OLS coefficients | 2.37877652582359e-14 | 1e-09 | TRUE |
| complete-data HC3 covariance | 1.99840144432528e-15 | 1e-09 | TRUE |
| complete-data second-order term vanishes | 3.46656617118664e-15 | 1e-08 | TRUE |
| direct replicate summary controls | 4.33680868994202e-17 | 1e-12 | TRUE |
| coverage attempts per cell | 0 | 0 | TRUE |
| total result records | 0 | 0 | TRUE |
| unique dataset count | 0 | 0 | TRUE |
| subject variance shares in unit interval | 0 | 1e-12 | TRUE |
| post-save script-error replay rows | 0 | 0 | TRUE |
| post-save replay all fields agree | 0 | 0 | TRUE |
| post-save replay estimates and SEs | 0 | 1e-12 | TRUE |

The combined results contain 0 invalid point-estimate records and 0 undefined inference records. Actual attempted and evaluable denominators, all-attempted coverage bounds, and operation conditions are retained in the saved output. The original study and its package libraries were not modified. No package inference was tuned to the observed results.

Execution note: a validation-only edit to the running R script caused four post-save parsing errors. The complete atomic output files were retained and checked against the planned inputs; the affected batches were independently replayed from the same saved data using the stable script. These replays do not add Monte Carlo observations. A numerical comparison of all result fields, estimates, and SEs is retained. Process logs and batch files were subsequently removed with the raw simulation artifacts at the user's request.

[Post-save batch replay verification](checks/post_save_numeric_replay.csv)

## Artifacts and reproducibility

[Prespecified follow-up protocol](protocol.md)

[Scripts and reproduction instructions](README.md)

After verification, generated subject records, replicate-level outputs, cached inherited results, installed package copies, and temporary artifacts were removed at the user's request. Final aggregate results, figures, numerical checks, seeds, and source scripts remain. The reported counts describe the completed execution; reproducing replicate-level calculations requires regenerating the simulations.

[Sample-size coverage changes and Monte Carlo uncertainty](tables/coverage_change_100_to_2400.csv)

[Complete-data package/OLS identity checks](checks/complete_data_identities.csv)

[Inherited-result replay check](checks/replay_identity.csv)

[Combined vector figure atlas](figures/figure_atlas.pdf)

## Figures

### AUMCF coverage at horizon 2

![AUMCF coverage at horizon 2](figures/figure_1_coverage_AUMCF_tau2.png)

[Vector PDF](figures/figure_1_coverage_AUMCF_tau2.pdf)

### AUMCF coverage at horizon 3.5

![AUMCF coverage at horizon 3.5](figures/figure_1_coverage_AUMCF_tau3_5.png)

[Vector PDF](figures/figure_1_coverage_AUMCF_tau3_5.pdf)

### MCF coverage at horizon 2

![MCF coverage at horizon 2](figures/figure_1_coverage_MCF_tau2.png)

[Vector PDF](figures/figure_1_coverage_MCF_tau2.pdf)

### MCF coverage at horizon 3.5

![MCF coverage at horizon 3.5](figures/figure_1_coverage_MCF_tau3_5.png)

[Vector PDF](figures/figure_1_coverage_MCF_tau3_5.pdf)

### SE variability, dependence, and variance concentration

![SE variability, dependence, and variance concentration](figures/figure_2_studentization_diagnostics.png)

[Vector PDF](figures/figure_2_studentization_diagnostics.pdf)

### Lower and upper Wald tail errors

![Lower and upper Wald tail errors](figures/figure_3_tail_errors.png)

[Vector PDF](figures/figure_3_tail_errors.pdf)

### Wald and empirical-SD diagnostic coverage

![Wald and empirical-SD diagnostic coverage](figures/figure_4_constant_SD_diagnostic.png)

[Vector PDF](figures/figure_4_constant_SD_diagnostic.pdf)

### B3 studentized-error quantile comparison

![B3 studentized-error quantile comparison](figures/figure_5_studentized_quantiles.png)

[Vector PDF](figures/figure_5_studentized_quantiles.pdf)
