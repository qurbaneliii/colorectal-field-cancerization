# Metrics before and after

Before is `876f52c`. After is this branch. Both were computed from raw CEL files.

**No fix changed a model, a prediction or a threshold.** The changes are labels, dropped genes and missing context.

## Headline metrics: unchanged

| Metric | Before | After |
|---|---|---|
| Task B nested panel: ROC AUC / macro-F1 / Brier | 1.000 / 1.000 / 0.027 | same |
| Task B Elastic Net, all genes: macro-F1 | 0.993 | same |
| Task A Elastic Net: macro-F1 | 0.959 | same |
| Task C nested panel: ROC AUC / Brier | 0.991 / 0.021 | same |
| External Task C at 0.41: ROC AUC / macro-F1 | 0.983 / 0.828 | same |
| External sensitivity / specificity | 1.000 / 0.558 | same |
| External Brier / calibration slope / intercept | 0.053 / 2.620 / -2.066 | same |
| Task C threshold | 0.41 | same |
| Panels | CLC, DYNC1H1, FOS, VIP, SNORA12; FOXQ1, CEMIP, ETV4 | same |

## Task B threshold metrics: corrected (A03)

Healthy had been used as the positive class. These are the same predictions with adjacent-normal as positive.

| Scenario | Metric | Before | After |
|---|---|---|---|
| Demographics and composition removed | Sensitivity | 0.920 | **0.827** |
| | Specificity | 0.827 | **0.920** |
| | PPV | 0.730 | **0.953** |
| | NPV | 0.953 | **0.730** |
| | PR-AUC | 0.876 | **0.968** |
| | Calibration intercept | -0.787 | **0.787** |
| Demographics removed | Sensitivity / specificity | 0.960 / 0.990 | **0.990 / 0.960** |
| Demographics only | Sensitivity / specificity | 0.520 / 0.735 | **0.735 / 0.520** |
| | PR-AUC | 0.579 | **0.767** |

PR-AUC rises only because the positive class is now the larger one. The model is not better.

## Field signature: corrected (A19)

| Quantity | Before | After | Why |
|---|---|---|---|
| Genes that could be tiered | 15,879 | 18,490 | Gene names no longer lost in a join |
| Tier 1 genes | 101 | 107 | AXDND1, GUCY1B1, MTCL1, NXPE2, PALM2AKAP2 and RSRP1 added. None lost |
| Tier 2 genes | 1,370 | 1,547 | Same |
| Tier 1 kept after composition adjustment | 74 (73.3%) | 77 (72.0%) | Slightly lower share |
| Stress genes found among tested genes | 22 of 24 | 24 of 24 | CCN1 and CCN2 recovered |
| Raw against deposited fold changes, Spearman | 0.9955 | 0.9999 | Part of the old disagreement was the naming error |
| Shared pathway terms after QC exclusion | 1 of 5 | 2 of 20 | Intended depth used (A14). Agreement is low |

The adjusted differential-expression count is unchanged at 1,580.

## New context

| Quantity | Value | Meaning |
|---|---|---|
| 24 stress genes alone, Task B | macro-F1 0.992, AUC 0.997 | Handling response nearly equals the panel |
| 16 muscle and nerve markers alone | 0.956, 0.993 | So does sampling depth |
| VIP alone / FOS alone | 0.977 / 0.955 | One gene is nearly enough |
| Random five-gene panels, median of 200 | 0.756, 0.842 | Many genes carry the difference |
| Panel reselected without stress or marker genes | 1.000 | Stress genes are sufficient, not necessary |
| Panel reselected inside each residualized fold | 0.843 | Compare with 0.850 for the fixed panel |
| Exact 95% intervals, Task B recall | 98/98: 0.963-1; 50/50: 0.929-1 | Replaces zero-width intervals |
| Locked Task B panel in GSE161023, 106 cancer and 7 cancer-free patients | AUC 0.476 (0.261-0.709) | Not shown, and inconclusive with 7 controls |
| Tier 1 kept after adding muscle and nerve scores | 66 of 107 | "Composition robust" was too strong |
| Tier 1 kept after also adding the stress score | 62 of 107 | |
| Tier 1 kept after plate adjustment | 107 of 107 | Array batch is not the cause |
| Best ten GSE44076 single genes, external AUC | 0.696 to 0.989; 3 reach 0.983 | Compact model has no clear advantage |

## Is the perfect score caused by leakage?

No evidence of it. Labels were shuffled 100 times, and gene selection and tuning were repeated each time (Elastic Net,
one five-fold repeat; panel-size choice was not repeated). Mean macro-F1 was 0.492 and the maximum 0.625, against 0.993 with true labels.
Files are in `evidence/`.
