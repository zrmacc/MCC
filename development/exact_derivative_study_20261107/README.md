# Exact empirical derivative simulation study

The final report is [report.html](report.html), with [Markdown source](report.md) and a [14-figure vector atlas](figures/figure_atlas.pdf). The fixed study completed 12,000 datasets, 160,000 regression evaluations across two package versions, and 800,000 marginal/coefficient records. The design and interpretation are recorded in [the frozen plan](inputs/plan.md).

## Retained artifacts

At the user's request, generated subject records, per-replicate estimates, cached fits, installed libraries, process logs, and temporary rendering files were removed after verification. Aggregate results in `tables`, final figures in `figures`, numerical and completion checks in `checks`, RNG streams and targets in `inputs`, and source scripts remain. `snapshots` retains portable baseline and updated package source, without compiled binaries or session histories. Package source corresponds to the completed study; the baseline matches commit `5dbe0a02f5d5a520497b4501439f58fed61c22c1`.

[The cleanup inventory](../simulation_cleanup.json) records removed paths and sizes. `checks/execution_artifact_manifest.json` is the historical pre-cleanup manifest; `checks/artifact_manifest.json` hashes the retained artifacts. Historical completion and validation counts describe the completed execution, not raw files currently retained. Final statistical estimates and figures were not changed by cleanup.

## Reproduction

R requires MCC's declared dependencies plus `data.table`, `jsonlite`, `ggplot2`, `ragg`, and `testthat`. Python orchestration uses the standard library; PDF assembly requires `pypdf`, Pillow, and Poppler. The original cutoff was November 8, 2026, 16:00 UTC. A new reproduction must set `MCC_STUDY_DEADLINE_UTC` to its new execution deadline.

Generate into a new output directory; do not overwrite these final results. From the package root, run setup with explicit frozen sources:

```bash
python3 development/exact_derivative_study_20261107/scripts/setup.py \
  --run development/reproduction/exact_derivative_study_20261107 \
  --updated-source development/exact_derivative_study_20261107/snapshots/updated \
  --baseline-source development/exact_derivative_study_20261107/snapshots/baseline
python3 development/reproduction/exact_derivative_study_20261107/scripts/run.py --workers 4
python3 development/reproduction/exact_derivative_study_20261107/scripts/finalize.py
```

Setup generates the original L'Ecuyer-CMRG streams from seed 2026110701, configuration, targets, and isolated libraries. The runner generates observations once and supplies identical records to both implementations. Original statistical analysis and plotting scripts remain available, but rebuilding replicate-dependent summaries and boxplots requires a full regenerated run. The retained aggregate tables suffice to rebuild the final HTML/Markdown report with `scripts/report.py`.

Numerical checks, MC uncertainty, missing-inference denominators, and limitations are documented in the report. No simulation cell was enlarged or unfavorable replicate replaced in response to the results. The final source-retention cleanup is separate from the statistical analysis.
