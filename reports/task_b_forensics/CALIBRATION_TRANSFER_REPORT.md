# Calibration and transport

## Fully cross-fitted development calibration

Each held-out calibration subset was excluded from its own feature selection, preprocessing reference, hyperparameter search and classifier fit. A Platt map was trained on the resulting cross-fitted outer-training log odds and applied once per external-to-training outer fold. No GSE4107 outcome entered fitting, method selection or cutoff selection.

| Procedure on repeat-mean GSE44076 Task B scores | AUC | Brier | Log loss | Balanced accuracy |
|---|---:|---:|---:|---:|
| Native logistic, 0.50 | 1.000 | 0.00555 | 0.03044 | 0.9949 |
| Native logistic, cross-fitted cutoff | 1.000 | 0.00555 | 0.03044 | 0.9949 |
| Cross-fitted Platt, 0.50 | 1.000 | 0.00234 | 0.01204 | 1.0000 |
| Cohort-RMA QC intensity summaries, 0.50 | 0.9055 | 0.14420 | 0.49234 | 0.8684 |

Paired conditional differences, Platt minus native, were −0.00321 (95% bootstrap interval −0.00934 to +0.00132) for Brier and −0.01840 (−0.03211 to −0.00681) for log loss. The filtered QC model uses sample median and IQR from the archived cohort-normalized matrix. It is a nuisance-associated sensitivity with a transductive input. Offset estimates and Wilson bin intervals are descriptive. Smooth calibration slopes are not estimable at separation. [Prediction results](../../results/NEST-CAL-B-02/summary.csv) · [Paired intervals](../../results/NEST-CAL-B-02/paired_calibration.csv)

## Previously exposed GSE4107

The four-gene reduced-panel refit matched all historical lock fields except the model-card hash. The recovered original card at `8452768` and the current card differ only in software versions, the analysis source hash and repository commit. Genes, estimator parameters and training sample roster match. The public matrix and platform annotation match the previous input digests, and the retrieved GEO sample SOFT has a new digest. Its 22 samples and procurement labels were verified and joined after scoring.

The maximum external score was 0.01197, below the locked 0.50 cutoff. There were 12 false-negative cases and 10 true-negative controls. The same evaluation had AUC 0.99167, AP 0.99359, trapezoidal PR area 0.99332, macro-F1 0.3125 and Brier 0.54216. Both groups' score distributions shifted strongly downward relative to the fitted development data. Median log odds fell by 8.708 for cases and 7.383 for controls. Class-specific CLC and DYNC1H1 within-array ranks dropped across both groups. A fitted offset of approximately +8.31 log odds characterizes underprediction on this selected sample. Its uncertainty is conditional on the frozen predictions. The descriptive slope is sensitive to few observations and is not a calibration update.

A high ranking metric can survive a global score displacement. The observed platform, sample composition, MAS5 versus primary deposited preprocessing, demographic differences and collection characteristics co-vary. This sensitivity establishes the score-scale failure, while its mechanistic allocation is unresolved. SNORA12 is missing from the usable panel. There is no untouched calibration set or eligible confirmatory cohort, so the locked cutoff remains unchanged. The supplied threshold curve is descriptive only. [Score digest and card verification](../../results/GSE4107-REPLAY-02/run.json) · [Rank shifts](../../results/GSE4107-SHIFT-02/assay_rank_shift.csv) · [Offset interval](../../results/GSE4107-SHIFT-02/calibration_interval.csv)
