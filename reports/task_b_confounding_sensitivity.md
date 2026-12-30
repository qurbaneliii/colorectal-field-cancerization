# Task B confounding sensitivity

> **Correction, 29 December 2026.** In the table below, sensitivity, specificity,
> predictive values, `pr_auc` and the calibration intercept treat *healthy* as the
> positive class. Values for the cancer-associated class are in
> [restated_confounding_metrics.csv](../results/TASK-B-ARCHIVE-03/restated_confounding_metrics.csv).
> AUC, macro-F1, balanced accuracy, Brier score and log loss are unaffected.

Task B is the primary healthy-versus-adjacent endpoint. All molecular
sensitivity analyses use the five-gene panel locked by grouped inner CV. The
    covariate residualizers are fitted on each outer-training fold and applied to
    the held-out fold. The panel itself was selected with all donors, so these
    estimates are conditional on it and optimistic. The composition
    sensitivity standardizes the ten MCP-counter scores within each training fold,
    learns only 2 principal components there, and applies
    that fixed transformation to the held-out fold before residualization. The
    demographic-only model uses age, sex, and left/right location. The matching analysis uses
one-to-one, without-replacement same-sex matching within a
10-year age caliper.

- Locked panel: CLC, DYNC1H1, FOS, VIP, SNORA12
- Primary fixed-panel aggregated OOF macro-F1: 1.0000
- Matched subset: 88 samples (44 per class)
- Custom-QC exclusion sensitivity: 147 samples; reselected panel
  (5 genes): CLC, DYNC1H1, FOS, VIP, APOLD1
- Independent Task B validation: unavailable
- Positive class for sensitivity, specificity, predictive values and PR-AUC:
  adjacent-normal
- The panel was selected on all 148 donors, so fixed-panel scores are conditional
  on that selection
- No scenario here addresses collection method: every healthy sample is a
  colonoscopy biopsy and every adjacent sample is a surgical margin
- Interpretation: internally validated association model; not clinically ready

## Aggregated repeated OOF estimates

| scenario                                 |   n_samples |   n_patients | panel_genes_locked   | positive_class   |   f1_macro |   f1_weighted |   balanced_accuracy |   log_loss |   precision_adjacent_normal |   recall_adjacent_normal |   f1_adjacent_normal |   precision_healthy |   recall_healthy |   f1_healthy |   roc_auc |   pr_auc |   brier_score |   sensitivity |   specificity |   negative_predictive_value |   positive_predictive_value |   calibration_intercept |   calibration_slope |
|:-----------------------------------------|------------:|-------------:|:---------------------|:-----------------|-----------:|--------------:|--------------------:|-----------:|----------------------------:|-------------------------:|---------------------:|--------------------:|-----------------:|-------------:|----------:|---------:|--------------:|--------------:|--------------:|----------------------------:|----------------------------:|------------------------:|--------------------:|
| age_sex_location_residualized            |         148 |          148 | True                 | adjacent_normal  |   0.977234 |      0.979679 |            0.974898 |   0.206645 |                    0.979798 |                 0.989796 |             0.984772 |            0.979592 |             0.96 |     0.969697 |  0.993469 | 0.996322 |     0.0461847 |      0.989796 |          0.96 |                    0.979592 |                    0.979798 |               0.182279  |             3.41526 |
| age_sex_matched_fixed_panel              |          88 |           88 | True                 | adjacent_normal  |   1        |      1        |            1        |   0.202858 |                    1        |                 1        |             1        |            1        |             1    |     1        |  1        | 1        |     0.0373315 |      1        |          1    |                    1        |                    1        |               0.0502956 |            10.2422  |
| borderline_sample_excluded_fixed_panel   |         147 |          147 | True                 | adjacent_normal  |   1        |      1        |            1        |   0.131913 |                    1        |                 1        |             1        |            1        |             1    |     1        |  1        | 1        |     0.0184442 |      1        |          1    |                    1        |                    1        |               0.45916   |             7.71161 |
| composition_and_demographic_residualized |         148 |          148 | True                 | adjacent_normal  |   0.849703 |      0.86123  |            0.873265 |   0.373888 |                    0.952941 |                 0.826531 |             0.885246 |            0.730159 |             0.92 |     0.814159 |  0.93898  | 0.968022 |     0.111635  |      0.826531 |          0.92 |                    0.730159 |                    0.952941 |               0.787392  |             2.01061 |
| demographic_only                         |         148 |          148 | False                | adjacent_normal  |   0.626036 |      0.663733 |            0.627347 |   0.642498 |                    0.75     |                 0.734694 |             0.742268 |            0.5      |             0.52 |     0.509804 |  0.682041 | 0.766506 |     0.225326  |      0.734694 |          0.52 |                    0.5      |                    0.75     |               0.632357  |             1.78235 |
| primary_fixed_panel                      |         148 |          148 | True                 | adjacent_normal  |   1        |      1        |            1        |   0.131182 |                    1        |                 1        |             1        |            1        |             1    |     1        |  1        | 1        |     0.0182343 |      1        |          1    |                    1        |                    1        |               0.404288  |             7.6561  |

Gene coefficients and selection frequencies for the confounding scenarios are
reported separately. Those scenarios keep the primary panel locked, so
coefficient shrinkage to zero is their predefined gene-level sensitivity
measure. The QC-only analysis additionally repeats full-development grouped
inner-CV panel selection after omitting the borderline array; it is reported as
a sensitivity panel and never replaces the primary model.
