# Analysis archive: excluding current infections

Self-contained re-analysis requested in the project meeting of **4 December 2026**.
Nothing in this folder modifies or depends on the earlier results in `../R/` and
`../output/`; the two analyses can be compared side by side.

## Why

The concern raised in the meeting was that the performance reported by Longley et
al. (2020) — and reproduced by us — may be driven largely by participants who
carry a **current** *P. vivax* infection. Those individuals are trivially
detectable with a standard diagnostic test, so including them inflates the
apparent value of a serological panel whose stated purpose is to detect **recent
(past)** exposure. Re-evaluating the panels once they are removed is the primary
novelty claimed for our own paper.

## Definition

**Current infection = `T_last_Pv == 0`** (agreed with N. Sepúlveda, 4 Dec 2026).

All such participants are by construction also `target == 1`, so the exclusion
removes positives only and lowers prevalence in every endemic cohort.

| Cohort | N (full) | positives | removed | N (excl.) | positives (excl.) | % of positives removed |
|---|---|---|---|---|---|---|
| Brazil | 928 | 203 | 40 | 888 | 163 | 19.7 |
| Solomon Islands | 860 | 265 | 93 | 767 | 172 | 35.1 |
| Thailand | 829 | 72 | 25 | 804 | 47 | 34.7 |
| Malaria-naive controls | 370 | 0 | 0 | 370 | 0 | — |
| Pooled (3 endemic) | 2617 | 540 | 158 | 2459 | 382 | 29.3 |

Source table: `output/csv/exclusion_audit.csv`

The 370 malaria-naive controls are blood donors from four panels, identifiable
from the `sampleid` prefix: `ARC` Australian Red Cross (100), `BRC` Brazilian
Red Cross (96), `TRC` Thai Red Cross (72), `VBD` Volunteer Blood Donor Registry,
Melbourne (102). They are **not** French — an earlier description in this project
said so in error. Longley et al. report 274 negative controls in their validation
phase, so our file is not the identical set; the discrepancy is unresolved and
should be checked against the supplementary material.

## Layout

```
analysis_noactive/
├── README.md                     this file
├── R/
│   ├── mps_engine.R              shared MPS search, 10-fold CV, transfer helpers
│   ├── 00_prep_noactive.R        builds both datasets + exclusion audit
│   ├── 01_fixed_panel_benchmark.R  pre-specified panels, FULL vs NOACTIVE
│   ├── 02_mps_noactive.R         full depth-4 MPS discovery, both arms
│   ├── 03_stability_and_comparison.R  antibody stability + comparison figures
│   └── 04_correlation_structure.R  antibody correlation, clustering, distance to Longley 8
├── data/                         data_full.rds, data_noactive.rds, w_features.rds
├── output/csv/                   result tables
├── output/figures/               figures
└── logs/                         stdout of each run
```

## Reproducing

Run from the project root, in order:

```bash
Rscript analysis_noactive/R/00_prep_noactive.R
Rscript analysis_noactive/R/01_fixed_panel_benchmark.R
nohup Rscript analysis_noactive/R/02_mps_noactive.R \
    > analysis_noactive/logs/02_mps_noactive.log 2>&1 &
# wait for the above to finish, then:
Rscript analysis_noactive/R/03_stability_and_comparison.R
Rscript analysis_noactive/R/04_correlation_structure.R
```

Script 02 takes roughly 1.5–2 hours; random forest dominates the runtime. It
checkpoints `mps_summary_full_vs_noactive.csv` after every model.

## Settings

Identical in both arms, so any difference is attributable to the exclusion and
not to an implementation change.

| Parameter | Value |
|---|---|
| Panel depth | 4 antibodies |
| Branching rule | cumulative coverage, `P* = 0.50`, `max_branch = 2` |
| Bootstrap resamples per step | 15, each 75 % of rows |
| Path de-duplication | `condense = TRUE` (feature **sets**, order ignored) |
| Evaluation | 10-fold CV, `set.seed(42)` |
| Search seed | `set.seed(2026)` |
| Operating point | Youden J |
| Model families | logistic regression, rpart, balanced random forest (OOB-scored during search) |

## Two corrections to the earlier analysis

**1. Missing-data handling in the control cohort (affects a published claim).**
287 of the 370 malaria-naive controls are missing *only* the `WxA`–`WxE` and `W45`
assays. The earlier code took complete cases over all 65 antibodies, which
discarded those 287 controls even though none of the benchmarked panels uses
those assays. The previously reported *"100 % specificity on 370 malaria-naive
controls, 0 false positives"* was in fact computed on **83** controls.

Scripts here take complete cases over **the proteins a panel actually uses**, so
all 370 controls are retained. With the full control set no panel achieves 100 %
specificity — see `output/csv/control_specificity_full_vs_noactive.csv`.

**2. Uncertainty is now reported.** Every AUC carries a DeLong 95 % confidence
interval. Earlier conclusions rested on differences of ~0.01 AUC with no
interval; most of those intervals overlap substantially.

## Known limitation

Paths are selected on a cohort and then scored by 10-fold CV on that **same**
cohort. This is not nested CV, so absolute AUCs are optimistic for the
MPS-derived panels. The comparison between arms remains valid because the same
optimism applies to both. Pre-specified panels in `01_fixed_panel_benchmark.R`
are free of this bias and are the more defensible basis for any claim that one
panel beats another.

## Outputs

| File | Contents |
|---|---|
| `csv/exclusion_audit.csv` | who is removed, per cohort |
| `csv/fixed_panel_benchmark_full_vs_noactive.csv` | pre-specified panels, both arms, AUC + 95 % CI |
| `csv/auc_delta_full_vs_noactive.csv` | AUC change caused by the exclusion |
| `csv/control_specificity_full_vs_noactive.csv` | specificity on all 370 controls |
| `csv/{full,noactive}_{cohort}_{model}_step4_cv_results.csv` | every MPS path found |
| `csv/mps_summary_full_vs_noactive.csv` | best path per cohort × model × arm |
| `csv/mps_best_path_delta.csv` | best-path AUC change + panel overlap between arms |
| `csv/antibody_selection_frequency.csv` | how often each antibody is selected |
| `csv/root_antibody_stability.csv` | root antibody distribution |
| `csv/antibody_cluster_annotation.csv` | per antibody: cluster, univariate AUC, correlation with W50/W01, selection share |
| `csv/antibody_cluster_summary.csv` | cluster sizes, within-cluster correlation, share of panel slots |
| `csv/antibody_substitution_map.csv` | nearest-neighbour substitutes for every selected antibody |
| `csv/antibody_distance_to_longley8.csv` | per selected antibody: can any published protein stand in for it? |
| `csv/path_distance_to_longley8.csv` | all 208 paths: overlap with the published panel, closeness, AUC |
| `csv/path_overlap_with_longley8.csv` | distribution of how many of a path's 4 proteins are Longley's |
| `figures/fixed_panel_benchmark_full_vs_noactive.png` | pre-specified panels, both arms, with CIs |
| `figures/mps_best_path_full_vs_noactive.png` | MPS best panels, both arms, with CIs |
| `figures/antibody_selection_frequency.png` | antibody stability across all paths |
| `figures/antibody_correlation_heatmap.png` | 65x65 Spearman heat map, clustered |
| `figures/antibody_dendrogram.png` | antibody dendrogram with cluster boxes |
| `figures/antibody_distance_to_longley8.png` | can the published eight stand in for what MPS selects? |
| `figures/path_distance_to_longley8.png` | path closeness to the published panel vs AUC |

See `FINDINGS.md` for the interpretation.
