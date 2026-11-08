# High-frailty undercoverage follow-up

The final [HTML report](report.html), [Markdown report](report.md), and [vector figure atlas](figures/figure_atlas.pdf) investigate coverage as total N increases from 100 to 300, 600, 1200, and 2400. The [protocol](protocol.md) defines the fixed scenarios, 1,000 replicates per cell, horizons, controls, diagnostics, and interpretation limits.

The completed analysis used 20,000 distinct datasets: 3,000 inherited, 7,000 fresh censored, and 10,000 independent complete-follow-up controls. Paired package evaluations and verification replays are not additional Monte Carlo datasets. All 600,000 marginal/coefficient records were evaluable. Inherited results reproduce exactly; the 40 prespecified complete-data package/OLS identities passed.

## Retained results

At the user's request, generated subject records, per-replicate estimates, cached inherited results, fitted batch outputs, process logs, and temporary rendering artifacts were removed after verification. Final aggregate tables, figures, numerical checks, RNG streams, configuration, targets, and scripts remain. The [cleanup inventory](../simulation_cleanup.json) records removed paths and sizes. Historical completion and validation files describe the completed execution. `checks/execution_artifact_manifest.json` records the pre-cleanup artifact hashes; `checks/artifact_manifest.json` hashes retained artifacts.

Four processes originally reported script-tail errors after saving complete atomic batches, following a validation-only edit while workers were active. Independent replays reproduced all saved result fields exactly. The final comparison is retained in `checks/post_save_numeric_replay.csv`; repeated computations did not add statistical observations. The initial and final worker-source hashes document that estimator and generator formulas did not change. The protocol's arm-parameterization interpretation was expanded during the investigation, while the sample-size grid, replicate counts, RNG streams, targets, and stopping rule remained fixed.

## Reproduction

The follow-up depends on the original study's complete generated data, replicate results, and isolated baseline/updated libraries. These were intentionally removed. First regenerate that study into `development/reproduction/exact_derivative_study_20261107`, following its [instructions](../exact_derivative_study_20261107/README.md). Then copy this follow-up's `scripts` into a sibling `development/reproduction/high_frailty_followup_20261107/scripts` and create its `inputs`, `data`, `results`, `tables`, `checks`, `figures`, and `logs` directories. Copy `protocol.md` and `README.md` to that new follow-up directory.

Set `MCC_STUDY_DEADLINE_UTC` to the reproduction's new UTC deadline; the historical cutoff was November 8, 2026, 16:00 UTC. Run the copied scripts from the package root:

```bash
Rscript development/reproduction/high_frailty_followup_20261107/scripts/configure.R development/reproduction/high_frailty_followup_20261107
python3 development/reproduction/high_frailty_followup_20261107/scripts/run.py --workers 4
python3 development/reproduction/high_frailty_followup_20261107/scripts/finalize.py
```

Configuration reconstructs the fresh L'Ecuyer-CMRG streams from seed 2026110803 and reuses the regenerated original study. The runner uses four isolated R workers and paired identical censored inputs. Complete-data controls use ordinary OLS/HC3, checked against the public package on prespecified replicates. Required R packages match the original study; PDF assembly requires `pypdf`, Pillow, and Poppler. Set `MCC_STUDY_ARTIFACT_PYTHON` to a Python executable providing those packages when the original host runtime is unavailable.

Replicate-dependent plotting and numerical checks require full regeneration. Final reports can be rebuilt directly from retained aggregate tables using `scripts/report.py`. The historical `scripts/final_audit.py` and `scripts/verify_parent.py` check report links and retained original-study hashes; their execution-time provenance remains in the archived manifests. No package inference was tuned to the observed coverage.
