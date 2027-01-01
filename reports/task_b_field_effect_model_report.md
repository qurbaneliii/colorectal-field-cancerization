# Task B field-effect model report

Task B (healthy versus adjacent-normal) was the primary predictive endpoint of the first stage.
It is now a retired predictor, kept as a negative benchmark, because its label is also the collection method.
Every outer split preserved donor/patient groups. Within each outer-training
partition, feature ranking and panel-size evaluation were repeated in grouped
inner folds; the smallest panel satisfying the configured macro-F1 tolerance,
balanced-accuracy floor, and calibration-loss limit was selected before the
outer test fold was evaluated once.

- Deterministic outer repeats: 3
- Outer folds per repeat: 5
- Mean nested-policy outer-fold macro-F1: 1.0000
- Fixed panel after composition and demographic adjustment, macro-F1: 0.8497
- Final full-development panel: CLC, DYNC1H1, FOS, VIP, SNORA12
- Panel-size origin: GSE44076 grouped inner CV only
- Independent healthy-versus-adjacent validation: unavailable. An exploratory check in GSE161023 was inconclusive
- Acquisition confounding: Every healthy training sample is a colonoscopy biopsy and every adjacent-normal sample is a surgical margin. The class cannot be separated from the collection method, so the score must not be read as a cancer-specific field effect.
- Intended use: Benchmark for confounding by collection method. Not for prediction, for claims about field cancerization or for clinical use.

Correct calls per class with exact Clopper-Pearson 95% intervals, each donor counted once:

| tissue_class    |   correct |   patients |   recall |   ci_lower |   ci_upper |
|:----------------|----------:|-----------:|---------:|-----------:|-----------:|
| adjacent_normal |        98 |         98 |        1 |   0.963058 |          1 |
| healthy         |        50 |         50 |        1 |   0.928878 |          1 |

Patient/donor-bootstrap intervals of aggregated repeated OOF predictions:

| task                | estimand                                     | metric      |      mean |   median |   standard_deviation |   ci_lower |   ci_upper |   bootstrap_iterations | analysis_provenance   |
|:--------------------|:---------------------------------------------|:------------|----------:|---------:|---------------------:|-----------:|-----------:|-----------------------:|:----------------------|
| task_b_field_effect | patient_bootstrap_of_aggregated_repeated_oof | roc_auc     | 1         | 1        |          3.00116e-17 |  1         |  1         |                   1000 | raw_cel_rma           |
| task_b_field_effect | patient_bootstrap_of_aggregated_repeated_oof | pr_auc      | 1         | 1        |          8.03301e-17 |  1         |  1         |                   1000 | raw_cel_rma           |
| task_b_field_effect | patient_bootstrap_of_aggregated_repeated_oof | brier_score | 0.0267885 | 0.026674 |          0.00215564  |  0.0228925 |  0.0312873 |                   1000 | raw_cel_rma           |
| task_b_field_effect | patient_bootstrap_of_aggregated_repeated_oof | log_loss    | 0.164543  | 0.164377 |          0.0068046   |  0.152586  |  0.178205  |                   1000 | raw_cel_rma           |

Metrics whose bootstrap has no width are left out, because resampling error-free
predictions cannot show uncertainty. All intervals treat the fitted models as fixed.
None covers confounding by collection method or transport to a new cohort.
