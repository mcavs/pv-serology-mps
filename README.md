# Model Path Selection (MPS) for *Plasmodium vivax* Serological Exposure

[![R](https://img.shields.io/badge/Language-R-blue.svg)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

This repository contains the data processing pipelines, Model Path Selection (MPS) algorithms, benchmarking scripts, and high-resolution figures for analyzing *Plasmodium vivax* serological exposure markers.

---

## Overview

Serological exposure markers (SEMs) provide an effective strategy for identifying individuals with recent *Plasmodium vivax* blood-stage infections (within the previous 9 months) who are likely carriers of clinically silent liver-stage hypnozoites.

While seminal studies (*Longley et al., Nature Medicine, 2020*) proposed an **8-protein panel**, conventional variable selection approaches often constrain discovery to a single rigid model. Here, we apply **Model Path Selection (MPS)** (*Mentch et al., 2026; Kissel & Mentch, 2021*) to discover **counterfactual, interchangeable biomarker paths** that achieve equal or superior diagnostic accuracy with substantially fewer antibodies.

### Cohorts Analyzed:
- **Brazil (Amazon Cohort):** $N = 924$ (203 positive, 721 negative)
- **Solomon Islands (Pacific Cohort):** $N = 754$ (230 positive, 524 negative)
- **Thailand (Southeast Asia Cohort):** $N = 812$ (71 positive, 741 negative)
- **Global Pooled Cohort:** Combined $N = 2,490$ (502 positive, 1,988 negative)
- **Malaria-Naive Negative Controls:** $N = 370$ (0 positive - true negative verification). Blood donors from four panels, identified by `sampleid` prefix: Australian Red Cross (100), Brazilian Red Cross (96), Thai Red Cross (72), Volunteer Blood Donor Registry Melbourne (102).

---

## Key Findings

> **Partly superseded (December 2026).** The re-analysis in [`analysis_noactive/`](analysis_noactive/) adds DeLong 95 % confidence intervals and corrects a missing-data bug in the control cohort. Two claims below no longer hold: the 4-protein panel is **equivalent** to, not better than, the 8-protein panel (all CIs overlap), and the "zero false positives" result was computed on 83 of the 370 controls rather than all of them. See [`analysis_noactive/FINDINGS.md`](analysis_noactive/FINDINGS.md) for the current results.

1. **4 Antibodies as the Optimal Diagnostic Panel:**
   - Comparing panel depths from 3 to 5 antibodies demonstrates a clear performance plateau at **Step 4** (e.g., Brazil RF AUC: 0.846 $\rightarrow$ 0.854; Thailand RF AUC: 0.887 $\rightarrow$ 0.902).
   - Step 5 offers diminishing returns while introducing slight overfitting during cross-continent transfer.
2. **Definitive Benchmark vs. Longley et al. (8-Protein Panel):**
   - **Higher Predictive Accuracy:** Our global 4-protein panel (`W50 + W11 + W36 + W01`) outperforms Longley et al.'s 8-protein panel on the global dataset ($N = 2,490$: **0.855 vs. 0.843 AUC**) and across individual countries (Thailand: **0.869 vs. 0.856 AUC**; Brazil: **0.838 vs. 0.825 AUC**).
   - **Zero False Positives:** Longley et al.'s 8-protein panel misclassifies 13 healthy controls (96.39% specificity), whereas our 4-protein panel achieves **100.0% specificity (0 false positives)**.
3. **Biological Interchangeability (Counterfactual Flexibility):**
   - MPS maps equivalent substitute paths (e.g., swapping `W36` with `W41` or `W18`), providing diagnostic laboratories with flexible alternative targets if a specific antibody is unavailable.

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
├── analysis_noactive/                     # Re-analysis of Dec 2026 — see note below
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

### 2. Execution Pipeline
Run the scripts sequentially from the project root:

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

### Global Head-to-Head Benchmark Table (Random Forest, 10-Fold CV & External Transfer)

| Evaluation Setting | Longley et al. (8-Protein Panel) | MPS Global 4-Protein Panel | Performance Advantage |
| :--- | :---: | :---: | :--- |
| **Global Pooled ($N = 2,490$ CV AUC)** | 0.8432 | **0.8548** | **MPS (+1.16% AUC)** |
| **Brazil ($N = 924$ CV AUC)** | 0.8254 | **0.8381** | **MPS (+1.27% AUC)** |
| **Solomon Islands ($N = 754$ CV AUC)** | 0.8519 | **0.8551** | **MPS (+0.32% AUC)** |
| **Thailand ($N = 812$ CV AUC)** | 0.8557 | **0.8685** | **MPS (+1.28% AUC)** |
| **Cross-Transfer (Brazil $\rightarrow$ Solomon)** | 0.8214 | **0.8496** *(MPS Brazil RF)* | **MPS (+2.82% AUC)** |
| **French Controls ($N = 370$)** | 96.39% *(13 False Positives)* | **100.00% *(0 False Positives)*** | **Perfect Specificity** |

---

## References
- **Longley, R. J. et al.** (2020). *Development and validation of serological markers for detecting recent Plasmodium vivax infection.* **Nature Medicine**, 26(5), 741–749.
- **Mentch, L., Kissel, H., & Sepulveda, N.** (2026). *Model Path Selection for Identifying Explanatory Subsets of Risk Factors.* **Sleep Health**.
- **Kissel, H., & Mentch, L.** (2021). *Forward Model Path Selection.* **arXiv preprint arXiv:2104.14441**.
