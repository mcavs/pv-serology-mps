# Model Path Selection (MPS) for *Plasmodium vivax* Serological Exposure

[![R](https://img.shields.io/badge/Language-R-blue.svg)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

This repository contains the data processing pipelines, Model Path Selection (MPS) algorithms, benchmarking scripts, and high-resolution figures for analyzing *Plasmodium vivax* serological exposure markers.

---

## Overview

Serological exposure markers (SEMs) provide an effective strategy for identifying individuals with recent *Plasmodium vivax* blood-stage infections (within the previous 9 months) who are likely carriers of clinically silent liver-stage hypnozoites.

While seminal studies (*Longley et al., Nature Medicine, 2020*) proposed an **8-protein panel**, conventional variable selection approaches constrain discovery to a single rigid model. Here, we apply **Model Path Selection (MPS)** (*Kissel & Mentch, 2021*) to enumerate **counterfactual, interchangeable biomarker paths** that achieve diagnostic accuracy equivalent to the published panel with half as many antibodies — and, just as importantly, to quantify how many *other* panels do equally well.

### Cohorts Analyzed

Counts below are for the current analysis (`analysis_noactive/`); the figure in brackets is the cohort after current infections (`T_last_Pv == 0`) are excluded.

- **Brazil (Amazon Cohort):** $N = 928$, 203 positive → [$N = 888$, 163 positive]
- **Solomon Islands (Pacific Cohort):** $N = 860$, 265 positive → [$N = 767$, 172 positive]
- **Thailand (Southeast Asia Cohort):** $N = 829$, 72 positive → [$N = 804$, 47 positive]
- **Pooled (3 endemic cohorts):** $N = 2,617$, 540 positive → [$N = 2,459$, 382 positive]
- **Malaria-Naive Negative Controls:** $N = 370$ (0 positive - true negative verification). Blood donors from four panels, identified by `sampleid` prefix: Australian Red Cross (100), Brazilian Red Cross (96), Thai Red Cross (72), Volunteer Blood Donor Registry Melbourne (102).

---

## Key Findings

All AUCs below are 10-fold cross-validated with DeLong 95 % confidence intervals, computed on the cohorts with current *P. vivax* infections excluded. Full detail and interpretation: [`analysis_noactive/FINDINGS.md`](analysis_noactive/FINDINGS.md).

**1. Equivalence at half the panel size.**
A 4-antibody panel matches the published 8-protein panel. Under random forest on the pooled cohort, `W50 + W11 + W36 + W01` gives **0.840 (95 % CI 0.819-0.862)** against **0.830 (0.807-0.853)** for Longley's eight. Differences across all cohorts are ~0.01 AUC with interval widths of +/-0.03 to 0.06, so the intervals overlap almost completely. The defensible claim is **equivalence, not superiority** - halving assay cost at no measurable loss.

**2. No single panel is "the" panel (Rashomon effect).**
Across 24 searches (3 model families x 4 cohorts x 2 arms) MPS found **208 distinct paths** (107 and 101 in the two arms), in which **52-56 different antibodies** appear at least once. Only two are consistently selected: **W50 (19 % of all panel slots)** and **W01 (14 %)**; everything else is below 5 %. Two panels differing only in the random seed - `W50 + W11 + W36 + W01` and `W50 + W01 + W11 + W51` - perform identically. Any named 4-protein panel should therefore be reported as *one representative member of an equivalence class*, not as a discovered optimum.

**3. A substitution map for assay designers.**
The 65 antibodies are all positively correlated (mean |rho| = 0.44); one dominant "has been exposed" axis is read out 65 times. Average-linkage clustering isolates a block of 21 antibodies that absorbs **57.5 %** of all panel slots and contains six of Longley's eight proteins. Within it, antibodies are mutually substitutable at equivalent performance - W50 can be replaced by W58 (rho = 0.73), W01 by W55 (0.71). This is information no single-model selection method produces, and it is directly actionable for multiplex assay design. See [`analysis_noactive/output/csv/antibody_substitution_map.csv`](analysis_noactive/output/csv/antibody_substitution_map.csv).

**4. Performance survives the removal of current infections.**
Participants with a current blood-stage infection are detectable with an ordinary diagnostic test, so including them inflates the apparent value of a panel meant to detect *past* exposure. Excluding them removes 29 % of all positives yet costs only **0.01-0.04 AUC** under random forest. The serological signal for genuinely past exposure is real, which is a robustness result in favour of the published panels rather than a reversal of them.

### Revision history

The November 2026 analysis (`R/`, `output/`) reported two stronger claims that the December re-analysis does not support, and they have been withdrawn:

| Claim (Nov 2026) | Status |
| :--- | :--- |
| 4-protein panel *outperforms* the 8-protein panel | Withdrawn - all confidence intervals overlap; the claim is equivalence |
| 100 % specificity, 0 false positives on 370 controls | Withdrawn - computed on 83 of the 370 controls (see below); no panel reaches 100 % |

The specificity error came from taking complete cases over all 65 antibodies, which silently discarded the 287 controls missing *only* the `WxA`-`WxE` and `W45` assays - assays that none of the benchmarked panels uses. Scripts in `analysis_noactive/` take complete cases over the proteins a panel actually uses.

---

## Repository Structure

```
├── R/                                     # R analysis and modeling scripts
│   ├── 01_data_prep.R                     # Raw CSV harmonization and target creation
│   ├── 02_run_mps_logistic_regression.R   # Brazil Logistic Regression MPS
│   ├── 03_run_mps_decision_tree.R         # Brazil Decision Tree MPS
│   ├── 04_run_mps_random_forest.R         # Brazil Random Forest MPS
│   ├── 05_run_solomon_mps.R               # Solomon Islands MPS models
│   ├── 06_run_thailand_mps.R              # Thailand MPS models
│   ├── 07_cross_cohort_validation.R       # Out-of-domain transfer & control specificity
│   ├── 09_generate_clean_combined_plots.R # 3x3 model comparison matrix generator
│   ├── 10_run_mps_step4_and_step5.R       # Step 4 and Step 5 depth progression engine
│   ├── 11_benchmark_longley_vs_mps.R      # Head-to-head benchmark against Longley 8-panel
│   ├── 12_run_pooled_global_mps_step4.R   # Global pooled cohort (N=2,490) MPS engine
│   └── 13_generate_step_progression_matrices.R # Step 3 vs 4 vs 5 alluvial visualizer
├── datasets/                              # Raw cohort CSV files
├── data_clean/                            # Harmonized RDS datasets and feature sets
├── output/
│   ├── csv/                               # 10-fold CV results, transfer matrices & benchmarks
│   └── figures/                           # High-resolution (300 DPI) publication alluvial & ROC figures
├── papers/                                # Reference literature (Longley et al. 2020; Mentch et al. 2026)
├── analysis_noactive/                     # CURRENT analysis (Dec 2026) - see below
│   ├── R/                                 # mps_engine.R + scripts 00-04
│   ├── output/csv/                        # 23 result tables, all AUCs with DeLong CIs
│   ├── output/figures/                    # 5 figures incl. correlation heat map & dendrogram
│   ├── README.md                          # settings, reproduction, known limitations
│   └── FINDINGS.md                        # interpreted results - read this first
└── README.md                              # Project overview and reproduction guidelines
```

### Which analysis is current?

- **`R/` + `output/`** — the original analysis (November 2026). All participants included.
- **`analysis_noactive/`** — the re-analysis requested in the project meeting of **4 December 2026**: current *P. vivax* infections (`T_last_Pv == 0`) excluded, DeLong confidence intervals on every AUC, antibody correlation structure, and a substitution map. **Current results live here**; read `analysis_noactive/FINDINGS.md` first. It is self-contained and does not modify anything under `R/` or `output/`.

---

## Reproduction

### 1. Requirements
Install the required R packages:
```r
install.packages(c("tidyverse", "pROC", "randomForest", "rpart", "ggalluvial", "patchwork", "scales"))
```

### 2. Current analysis (December 2026)

Run from the project root, in order. Script 02 takes roughly 1.5-2 hours; random forest dominates the runtime.

```bash
Rscript analysis_noactive/R/00_prep_noactive.R          # builds both arms + exclusion audit
Rscript analysis_noactive/R/01_fixed_panel_benchmark.R  # pre-specified panels, FULL vs NOACTIVE
Rscript analysis_noactive/R/02_mps_noactive.R           # full depth-4 MPS discovery (slow)
Rscript analysis_noactive/R/03_stability_and_comparison.R
Rscript analysis_noactive/R/04_correlation_structure.R
```

Note that `analysis_noactive/data/*.rds` is not tracked in this repository; `00_prep_noactive.R` regenerates it from `datasets/`.

### 3. Original analysis (November 2026)

Retained for reference. Superseded by the above - see *Revision history*.

```bash
# Data harmonization
Rscript R/01_data_prep.R

# Run Step 4 & Step 5 comprehensive MPS across all cohorts
Rscript R/10_run_mps_step4_and_step5.R

# Run head-to-head benchmark vs Longley et al. 8-protein panel
Rscript R/11_benchmark_longley_vs_mps.R

# Run global pooled MPS (N=2,490)
Rscript R/12_run_pooled_global_mps_step4.R

# Generate publication-ready 3x3 step progression figures
Rscript R/13_generate_step_progression_matrices.R
```

---

## Key Results Summary

Random forest, 10-fold cross-validation, **current infections excluded**, with DeLong 95 % confidence intervals. Source: [`analysis_noactive/output/csv/fixed_panel_benchmark_full_vs_noactive.csv`](analysis_noactive/output/csv/fixed_panel_benchmark_full_vs_noactive.csv).

| Cohort | Longley 8-protein | MPS global 4-protein | Verdict |
| :--- | :---: | :---: | :--- |
| **Pooled ($N = 2{,}459$)** | 0.830 (0.807-0.853) | 0.840 (0.819-0.862) | Equivalent |
| **Brazil ($N = 888$)** | 0.817 (0.782-0.853) | 0.813 (0.778-0.848) | Equivalent |
| **Solomon Islands ($N = 767$)** | 0.820 (0.779-0.862) | 0.812 (0.770-0.854) | Equivalent |
| **Thailand ($N = 804$)** | 0.836 (0.770-0.902) | 0.853 (0.787-0.919) | Equivalent |

Every pair of intervals overlaps across more than 90 % of its width. Specificity on the full set of 370 malaria-naive controls, at a 0.50 cut-off:

| Model | Longley 8-protein | MPS global 4-protein |
| :--- | :---: | :---: |
| Random forest | 97.3 % (10 FP) | 96.2 % (14 FP) |
| Logistic regression | 99.7 % (1 FP) | 99.7 % (1 FP) |

### Known limitation

In `analysis_noactive/`, MPS paths are selected on a cohort and then scored by 10-fold CV on that **same** cohort. This is not nested CV, so absolute AUCs for MPS-discovered panels are optimistic. The comparison between arms remains valid because the same optimism applies to both. The pre-specified panels in `01_fixed_panel_benchmark.R` are free of this bias and are the defensible basis for any claim that one panel matches another.

---

## References
- **Longley, R. J. et al.** (2020). *Development and validation of serological markers for detecting recent Plasmodium vivax infection.* **Nature Medicine**, 26(5), 741–749.
- **Kissel, N., & Mentch, L.** (2021). *Forward Stability and Model Path Selection.* **arXiv:2104.14441**. Method source; implementation at [github.com/nkissel/MPS](https://github.com/nkissel/MPS).
- **Mentch, L., Dukart, A., Cecil, R., Wheeler, B., Buysse, D. J., & Wallace, M. L.** (2026). *Considering counterfactual prediction models in sleep research: A demonstration of incident stroke prediction in an observational cohort study.* **Sleep Health**. Applied demonstration of MPS.
