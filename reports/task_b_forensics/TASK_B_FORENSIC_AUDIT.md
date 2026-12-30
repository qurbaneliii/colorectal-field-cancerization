# Forensic audit of Task B predictions

Updated 29 December 2026. This version replaces the 6 December text and keeps its findings unless stated.

**Verdict.** The perfect ROC and precision–recall curves are genuine properties of the stored held-out
scores. They describe how well two groups that were also collected differently can be told apart. One
reporting error was confirmed and corrected. It does not change any AUC.

## What the 148 records are

148 different donors with one normal-mucosa specimen each: 50 healthy donors sampled at colonoscopy and 98
colorectal cancer patients sampled at the surgical margin. They are not 148 patients with repeated
samples, and not 148 external cases. The prediction table has 444 rows because each donor is scored once
in each of three repeats of five-fold cross-validation. The figure plots each donor's mean score.

## Canonical prediction table

The held-out scores existed only in GitHub artifacts that expire on 5 January 2027. The Task B rows are now
kept in [TASK-B-ARCHIVE-03](../../results/TASK-B-ARCHIVE-03/run.json) with source digests. Two hosted bundles
from different commits hold byte-identical copies.

| File | Content |
|---|---|
| `nested_panel_outer_predictions.csv` | The 444 scores behind the figure |
| `fold_assignments.csv` | Training and test donors for all 15 folds |
| `task_b_confounding_oof_predictions.csv` | Scores for the six confounding scenarios |
| `nested_cv_predictions.csv`, `nested_panel_selection_decisions.csv`, `elastic_net_fold_coefficients.csv`, `nested_cv_feature_selections.csv` | Full-gene model scores and training decisions |

The complete hosted metric folder, including Tasks A and C and all candidate panel sizes, is kept
compressed in [HOSTED-METRICS-03](../../results/HOSTED-METRICS-03/run.json). Each file still matches the digest
sealed by its original run.

A test recomputes the headline metrics from the Task B files and checks that every fold has disjoint donors.

## Recomputed metrics

[TASK-B-RECHECK-03](../../results/TASK-B-RECHECK-03/metric_reconciliation.csv) recalculates metrics with
formulas written separately from the project code. It makes 2,719 comparisons against stored tables. None
fails, and the largest difference is 2.4e-15.

| Procedure | AUC | Brier | Log loss | Errors at 0.50 |
|---|---:|---:|---:|---|
| Archived five-gene policy, joint RMA | 1.000 | 0.02684 | 0.16476 | None |
| NEST-CAL-B-02, training-only reference | 1.000 | 0.00555 | 0.03044 | One CRC-associated donor missed in all three repeats |
| Same scores after cross-fitted Platt scaling | 1.000 | 0.00234 | 0.01204 | One control wrong in two of three repeats |

Averaging a donor's three scores hides the last error, so the donor-level balanced accuracy reads 1.000.
Zero errors do not prove perfection. The exact 95% lower limits are 0.963 for 98 of 98 cases and 0.929 for
50 of 50 controls, before any allowance for selection or cohort differences.

The corrected pipeline was also rebuilt from the raw CEL files with the pinned R 4.5.1, affyio 1.78.0 and
preprocessCore 1.70.0. The feature cache matched the recorded digest. All eight NEST-CAL-B-02 tables and
all four DEV-PM-01 tables were reproduced byte for byte.

## Confirmed error: "sensitivity" described healthy donors

`classification_metrics` took the second class in alphabetical order as positive. For Task B that is
`healthy`, so sensitivity, specificity, predictive values, average precision and the calibration-intercept
sign described detection of healthy donors. AUC, macro-F1, balanced accuracy, Brier score and log loss do
not depend on the choice. The manuscript does not quote the affected values. The earlier replays passed
because they used the same convention.

The code now needs a declared case class and new metric tables record it. Historical tables are unchanged.
Corrected values are in
[restated_confounding_metrics.csv](../../results/TASK-B-ARCHIVE-03/restated_confounding_metrics.csv).

| Scenario | Sensitivity, was → is | Specificity, was → is | Average precision, was → is |
|---|---|---|---|
| Age, sex and side residualized | 0.960 → 0.990 | 0.990 → 0.960 | 0.991 → 0.996 |
| Composition and demographics residualized | 0.920 → 0.827 | 0.827 → 0.920 | 0.876 → 0.968 |
| Demographics only | 0.520 → 0.735 | 0.735 → 0.520 | 0.579 → 0.767 |

Average precision depends on prevalence. The floor is 0.662 for cancer-associated cases and 0.338 for
healthy donors, so the two columns are not comparable.

## Tracing the figure

| Link | Status |
|---|---|
| Curves drawn from held-out donor means of `nested_panel_outer_predictions.csv` | Confirmed by both hosted bundles |
| Figure script and case class (`build_publication_figures.py`, `adjacent_normal`) | Confirmed |
| Calibration panel matches the tracked figure data | Confirmed within 2.2e-16 |
| Original source file with digest `5a10dc54…` | **Not recovered.** 1,568 blobs in Git history were searched with three line-ending forms |

Any perfectly separated scores give the same ROC and precision–recall curves. Only the calibration panel
shows that the recovered file is the numerical source. The file bytes behind the tracked digest remain
unknown.

## Regression tests

`tests/test_prediction_integrity.py` drives the real auditor with corrupted synthetic bundles: altered
labels, leaked donors, training rows reported as held out, stale figures, wrong probabilities and reversed
class order. Each must be rejected. It also checks that recorded runs match their code and inputs.

## Limits

These checks establish that the arithmetic, donor grouping and labels are right. They say nothing about
why the groups differ. See [identifiability](CONFOUNDING_IDENTIFIABILITY_REPORT.md) and
[root causes](ROOT_CAUSE_ANALYSIS.md).
