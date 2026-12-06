# Task B follow-up model card

- **Intended scope**. Retrospective score evaluation for GSE44076 surgical normal tissue from CRC cases versus colonoscopic healthy controls. Procurement and label are exactly aliased.
- **Estimator**. Fit-selection policy over compact logistic models with single-array PM statistics and a training-only quantile reference. L2 at C 1 was chosen in each measured outer fit. Panels vary by fold. Every Platt input was derived with its own held-out score fit and supervised tuning.
- **Prediction evidence**. The 148 Task B donors are evaluated in three repeats of five outer folds. The paper reports donor-repeat mean scores separately from per-fold metrics.
- **Readiness**. Native and calibrated development scores are same-cohort estimates. There is no independent matched-cohort assessment, final deployment model, clinical probability or screening cutoff.
- **Transport comparator**. The previous four-gene GSE4107 refit uses a fixed within-sample common rank universe and historical 0.50 cutoff. It does not evaluate the new Platt policy. Exact five-gene compatibility is blocked.
- **Inputs and outputs**. [This experiment's run manifest](../../results/NEST-CAL-B-02/run.json) · [Fold models](../../results/NEST-CAL-B-02/models.csv) · [Per-fit donor boundaries](../../results/NEST-CAL-B-02/fit_boundaries.csv) · [Previous Task C model card](../study_release/MODEL_CARD.md)
