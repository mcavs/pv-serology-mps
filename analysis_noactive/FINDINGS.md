# Findings: excluding current infections

All analyses complete. AUCs are 10-fold cross-validated with DeLong 95 %
confidence intervals. Current infection = `T_last_Pv == 0`.

---

## 1. Removing current infections costs less than feared

Random forest, pre-specified panels:

| Cohort | Panel | All participants | Current infections excluded | Δ AUC |
|---|---|---|---|---|
| Brazil | Longley 8 | 0.830 | 0.817 | −0.012 |
| Brazil | MPS global 4 | 0.840 | 0.813 | −0.028 |
| Solomon | Longley 8 | 0.853 | 0.820 | −0.032 |
| Solomon | MPS global 4 | 0.852 | 0.812 | −0.040 |
| Thailand | Longley 8 | 0.861 | 0.836 | −0.025 |
| Thailand | MPS global 4 | 0.867 | 0.853 | −0.014 |
| Pooled | Longley 8 | 0.841 | 0.830 | −0.012 |
| Pooled | MPS global 4 | 0.859 | 0.840 | −0.019 |

Losses are **0.01–0.04 AUC** under random forest, larger (up to 0.06) under
logistic regression. Even in Solomon Islands, where 35 % of positives are removed,
performance stays above 0.81.

**Interpretation.** Current infections are *not* the main driver of panel
performance. The serological signal for genuinely past exposure survives. This is
a positive result for the project and directly answers the concern raised in the
meeting — but it also means the exclusion is not, on its own, a dramatic novelty.
The honest framing is: *the published panels remain valid once trivially
detectable current infections are removed, with a modest and quantified cost.*

## 2. The "4 beats 8" claim does not survive the exclusion

Random forest, MPS global 4-protein panel vs Longley 8-protein panel:

| Cohort | All participants | Current infections excluded |
|---|---|---|
| Brazil | MPS +0.011 | **Longley +0.005** |
| Solomon | MPS −0.000 | **Longley +0.008** |
| Thailand | MPS +0.006 | MPS +0.017 |
| Pooled | MPS +0.017 | MPS +0.010 |

Once current infections are removed the advantage flips in two of four
comparisons. In every single comparison, in both arms, the two panels' **95 %
confidence intervals overlap almost completely** (typical width ±0.03–0.06,
differences ~0.01).

**Interpretation.** The defensible claim is **equivalence, not superiority**:
four antibodies match the performance of eight. That is still a strong,
publishable result — halving assay cost at no measurable loss — but
"outperforms" cannot be supported by these data.

## 3. Correction: the "zero false positives" result was an artifact

287 of the 370 malaria-naive controls are missing *only* the `WxA`–`WxE` and `W45`
assays. The earlier code filtered complete cases across all 65 antibodies,
discarding those 287 controls even though no benchmarked panel uses those
assays. The previously reported *"100 % specificity on 370 controls, 0 false
positives"* was computed on **83** controls.

With all 370 controls retained (complete cases taken over each panel's own
proteins), at a 0.50 cut-off:

| Model | Panel | All participants | Current infections excluded |
|---|---|---|---|
| Random forest | Longley 8 | 97.6 % (9 FP) | 97.3 % (10 FP) |
| Random forest | MPS global 4 | 97.3 % (10 FP) | 96.2 % (14 FP) |
| Logistic regression | Longley 8 | 98.1 % (7 FP) | 99.7 % (1 FP) |
| Logistic regression | MPS global 4 | 99.5 % (2 FP) | 99.7 % (1 FP) |

**Interpretation.** No panel reaches 100 % specificity on the full control set.
The MPS panel is comparable to Longley's, slightly better under logistic
regression and slightly worse under random forest. The claim that our panel
eliminates the false-positive risk — and the downstream clinical argument about
unnecessary G6PD-related drug exposure — must be withdrawn.

## 4. The MPS re-discovery confirms the loss is modest — and exposes a deeper issue

Running the full depth-4 MPS search again in both arms (3 model families ×
4 cohorts × 2 arms = 24 searches, 428 paths):

| Model | Cohort | Best panel AUC, all | Best panel AUC, excl. | Δ |
|---|---|---|---|---|
| Random forest | Brazil | 0.849 | 0.827 | −0.022 |
| Random forest | Solomon | 0.876 | 0.840 | −0.036 |
| Random forest | Thailand | 0.899 | 0.894 | −0.004 |
| Random forest | Pooled | 0.855 | 0.843 | −0.012 |
| Logistic regression | Pooled | 0.826 | 0.805 | −0.020 |
| Decision tree | Pooled | 0.804 | 0.768 | −0.037 |

Consistent with section 1: a modest, quantified cost.

**But the panel's composition is not reproducible.** Across the 12
cohort × model comparisons, the best panel found in the two arms was
**identical exactly once**; the median overlap is **2 of 4 proteins**. The
pooled random-forest panel illustrates the problem:

- originally published: `W50 + W11 + W36 + W01`
- this run, all participants: `W50 + W01 + W11 + W51`
- this run, current infections excluded: `W50 + W30 + W56 + W01`

The first two differ only in the search seed. Across all 428 discovered paths,
**52–56 distinct antibodies** appear in at least one panel. Only two are
consistently chosen:

| Antibody | Share of all panel slots (all) | Share (excl.) |
|---|---|---|
| **W50** | 20.3 % | 19.1 % |
| **W01** | 13.1 % | 14.1 % |
| W30 | 4.9 % | 4.2 % |
| W40 | 3.3 % | 5.2 % |
| everything else | ≤ 3 % each | ≤ 2.7 % each |

W50 is the root antibody in 63/124 paths with all participants and 55/124
after exclusion.

**Interpretation.** This is not a defect — it is precisely the Rashomon effect
MPS exists to reveal, and it reproduces under both arms. But it means the paper
cannot present a specific four-protein panel as *the* answer. The defensible
claims are: a stable **W50 + W01 core**, plus two further slots that are
genuinely interchangeable among many antibodies at equivalent performance. That
is a more useful message for assay designers than a single fixed panel, because
it tells them what they may substitute when an antigen is unavailable.

## 5. The correlation structure explains the interchangeability

Spearman correlations among all 65 antibodies, pooled endemic cohorts, current
infections excluded (`figures/antibody_correlation_heatmap.png`,
`figures/antibody_dendrogram.png`):

- **Every antibody pair is positively correlated.** Mean |rho| = **0.44**; there
  is not a single meaningful negative correlation in the matrix. The assays do
  not measure 65 independent things — they measure one dominant "has been
  exposed" axis, read out 65 times.
- The structure is **unchanged by the exclusion**: the FULL and NOACTIVE
  correlation matrices agree at r = **0.999**.

Average-linkage clustering on `1 - rho` splits the antibodies into two large
blocks plus three near-singletons:

| Cluster | n | mean within-cluster rho | median univariate AUC | share of all MPS panel slots |
|---|---|---|---|---|
| 6 — the informative block | 21 | 0.55 | **0.654** | **57.5 %** |
| 3 — the weak block | 37 | 0.52 | 0.555 | 36.0 % |
| 4 | 4 | 0.47 | 0.553 | 4.5 % |
| 1 (W34), 2 (W21), 5 (W27) | 1 each | — | 0.51–0.63 | 2.2 % combined |

**Cluster 6 is the answer.** It contains W50 (univariate AUC 0.777, the single
best antibody), W01 (0.698), W30, W40, W02, W39, W08, W58 — i.e. **six of the
eight Longley proteins and both members of the stable MPS core**. Its members
are mutually correlated at rho ≈ 0.6–0.73 while each carries a genuine
univariate signal. That is the exact condition under which many different
4-subsets perform identically: once W50 and W01 are in the panel, slots 3 and 4
are being filled from a pool of ~20 mutually substitutable antibodies that add
almost the same information.

Nearest-neighbour substitutes for the most frequently selected antibodies
(`csv/antibody_substitution_map.csv`):

| Selected | % of slots | Closest substitutes (rho) |
|---|---|---|
| W50 | 19.1 | W58 (0.73), W20 (0.70), W55 (0.67) |
| W01 | 14.1 | W55 (0.71), W30 (0.71), W60 (0.71) |
| W40 | 5.2 | W30 (0.68), W55 (0.65), W60 (0.64) |
| W30 | 4.2 | W55 (0.72), W01 (0.71), W16 (0.71) |
| W36 | 2.5 | W26 (0.74), W51 (0.71), W30 (0.68) |

Note that W50 and W01 correlate with each other at only **0.53** — low for this
matrix. They survive every search precisely because they are the two strongest
antibodies that are *not* redundant with one another.

**Interpretation.** The Rashomon effect in section 4 is not noise in the search:
it is a direct consequence of a correlation matrix with one dominant axis and a
block of ~20 strong, mutually redundant readouts. This is the mechanistic
explanation the meeting asked for, and it converts the "unstable panel" problem
into a concrete deliverable — a substitution table telling an assay designer
which antigens may replace which at equivalent performance.

## 6. What this means for the manuscript

Three statements in the summary already sent to N. Sepúlveda need revision
before they enter the draft:

1. *"Higher accuracy with 50 % fewer antigens"* → **equivalent** accuracy with
   50 % fewer antigens.
2. *"Zero false positives vs 13 for the 8-protein panel"* → withdraw; the
   comparison rested on a reduced control set, and no panel is error-free.
3. *"Removing current infections is the primary novelty"* → keep the analysis,
   but frame the result as robustness evidence rather than as a reversal of the
   published findings.

A fourth statement should be added rather than revised:

4. Any named four-protein panel must be presented as *one representative
   member of an equivalence class*, not as a discovered optimum. Report the
   W50 + W01 core and the substitution map around it.

The surviving contributions are solid, and arguably stronger than the original
framing:

- **Equivalence at half the panel size.** Four antibodies match eight; assay
  cost halves at no measurable loss.
- **Quantified robustness.** Performance survives the removal of current
  infections, with the cost measured per cohort rather than assumed.
- **A substitution map.** MPS shows which antibodies are interchangeable at
  equivalent performance — information no single-model selection method
  produces, and directly actionable for multiplex assay design.

Remaining analysis:

- **Ensembling**, to test N. Sepúlveda's hypothesis that the original
  eight-protein requirement is an artifact of combining weaker classifiers.
  The correlation result in section 5 makes this more interesting: if the
  antibodies are largely redundant, an eight-protein ensemble should add little
  over a four-protein one.
