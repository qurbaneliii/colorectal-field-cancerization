# Final Task B forensic research report

> Superseded on 29 December 2026 by [FINAL_RESEARCH_V2_REPORT](FINAL_RESEARCH_V2_REPORT.md). Kept as a record.
> Two statements below are corrected there: batch information does exist in the CEL files, and threshold
> metrics in the older confounding tables described healthy donors.

ROC-AUC and average precision of exactly 1.000 were properties of the reproduced grouped out-of-fold scores in GSE44076. Numerical agreement holds for every outer fold and for the donor average. The image is consistent with two exact hosted bundles, but its older source hash has not been recovered. There was no confirmed label, identity or plotting error in those bundles. The first replay detected a precision-contract issue in the audit itself, corrected by recognizing float32 output. Joint cohort RMA was confirmed as a transductive step.

The main scientific explanation supported by the data is that the model separates the observed surgical CRC-associated and colonoscopic healthy cohorts, which differ completely in acquisition. High stress-only and composition-only discrimination, an independent handling score, and attenuation under composition residualization support plausible nuisance or mediation pathways. Which portion reflects cancer-specific biology is unidentifiable. No model adjustment can fill the missing crossed cells.

| Evaluation | Protocol | Verified result |
|---|---|---|
| Original compact Task B | Joint cohort RMA and donor-grouped held-out predictions | AUC and AP 1.000, Brier 0.02684, 50 TN and 98 TP |
| New NEST-CAL-B-02 | Single-array PM and training-only reference, nested panel selection | Native AUC 1.000, Brier 0.00555 |
| New fully cross-fitted Platt | Same outer folds and native model, training-exclusive calibration | AUC 1.000, Brier 0.00234, log loss 0.01204; improvement in same-cohort log loss |
| Exposed GSE4107 | Locked four-gene deposited-expression refit and 0.50 cutoff | AUC 0.99167, balanced accuracy 0.50, Brier 0.54216, all 22 scores below cutoff |
| Independent handling reference | 14 paired surgical normal donors, late versus early ex vivo | Transferred Task B handling-score AUC 0.630, within-CRC score association |
| Surgical spatial sensitivity | 32 paired rectal-cancer donors, proximal versus 1 cm | FOS rank difference and Holm P=0.0158; the covered-gene score not significant at 0.05 |

The archived and new development predictions differ in normalization, estimator procedure and score aggregation context. This table is evidence of retained discrimination, not an isolated comparison of normalizers or an estimate of population-level improvement. GSE4107 is not an independent test of the corrected calibrated model. No deployment threshold, cancer-specific field-effect inference, longitudinal progression or clinical claim follows.

## Before and after

| Area | Recovered historical procedure | Executed follow-up |
|---|---|---|
| Provenance | The tracked figure retained a historical source hash. | Both hosted exports passed exact input-bundle and internal file checks. Their numerical curve coordinates agree with the tracked figure data. Older tracked input bytes are still missing. |
| Preprocessing and model | Cohort-wide RMA with a compact feature-selected classifier. | Sample-local perfect-match summaries, training-only quantile reference, grouped model selection by log loss and regularized logistic fitting. |
| Calibration and evaluation | Held-out predictions and archived calibration bins. | Every calibration holdout was omitted from its own upstream tuning and preprocessing. Native and calibrated procedures were compared on the same outer groups. |
| Evidence across cohorts | Exposed GSE4107 reduced-panel comparator. | Verified unchanged label roster and input pins, sealed scores before evaluation, recalculated metrics and separated assay-rank diagnostics from model scoring. |
| Scope | Very high empirical association with the Task B label. | Same-cohort association survives a corrected procedure. Procurement overlap and clinically usable external probabilities remain unverified. |

## What produced the perfect metrics

The recorded case probabilities were strictly higher than all control probabilities under the audited grouped evaluation. In GSE44076 the label separates two completely different acquisition groups. The two indicator columns are equal, the design rank is two of three, and neither acquisition stratum contains both classes. Age, sex and side add variation without repairing the alias. Acquisition is structurally inseparable from disease in this dataset. The amount of the observed rank separation attributable independently to either factor is unidentifiable. [Design and DAG](CONFOUNDING_IDENTIFIABILITY_REPORT.md) · [Root causes](ROOT_CAUSE_ANALYSIS.md)

## Errors, leakage and correction

No confirmed error in the original archived classifications, positive-class index, group IDs or held-out metrics explained the high discrimination. The new audit initially rejected valid float32 probability pairs at its overly strict tolerance. The corrected check retains validation for invalid probabilities and accepts the original exported precision. Historical RMA was fit to the whole cohort before grouping, constituting preprocessing exposure. Correcting it through sample-local CEL extraction and split-trained references preserved perfect within-cohort rank discrimination. The supervised compact selection boundaries and donor groups passed the audited checks. The held-out scope of the corrected pipeline covers calibration, ranking, normalization and tuning. [Forensic audit](TASK_B_FORENSIC_AUDIT.md) · [Leakage audit](DATA_LEAKAGE_AUDIT.md) · [Fit ledger](../../results/NEST-CAL-B-02/fit_boundaries.csv)

## Sensitivities, uncertainty and external evidence

The prior stress-only and composition-only AUCs were 0.9973 and 0.9857, while training-local composition residualization yielded 0.8869. An archived cohort-RMA QC baseline AUC of 0.9055 demonstrates technical predictability under that representation. These predictors do not identify an independent nuisance coefficient. The paired conditional log-loss change for cross-fitted Platt was −0.01840, with 95% interval −0.03211 to −0.00681. The paired Brier interval included zero. In 19 artificial unstratified label shuffles the corrected learning procedure did not recover observed performance. This finite engineering control and the identification simulation do not test cancer specificity. [Benchmark](CONFOUNDING_EXPERIMENTS.csv) · [Robustness](ROBUSTNESS_REPORT.md)

Independent handling and surgical spatial contrasts support limited biological and technical triangulation. The full spatial panel, donor-level single-cell confirmation and an adenoma trajectory remain untested. The design simulation was sufficient to expose the identifiability problem and a physical model would require separately measured parameters. The previously exposed GSE4107 comparator transports rank separation and fails its fixed threshold. There is no external estimate for the new calibrated model. GSE166427 overlaps development, and the potentially acquisition-matched JGAD000785 candidate is pending access, independent donor and assay eligibility. [Biology](BIOLOGICAL_INTERPRETATION.md) · [External eligibility](EXTERNAL_VALIDATION_REPORT.md) · [Calibration](CALIBRATION_TRANSFER_REPORT.md)

## Software and remaining publication decisions

A passing hosted archive replay, exact stored run manifests, tested training boundaries, and three evidence figures accompany the results. The figures regenerate with byte-identical PNGs under the tested environment. Pin the original legacy figure source if the bytes can be recovered. Acquisition-matched primary validation, an untouched external evaluation of the corrected score, measured nuisance variation and human review remain necessary for stronger claims. [Experiment registry](EXPERIMENT_REGISTRY.csv) · [Integration audit](PR_AUDIT.md) · [Manuscript evidence](../../manuscript/task-b-forensics.md) · [Artifact manifest](ARTIFACT_MANIFEST.csv)

**Scientific verdict.** Externally evaluated retrospective cohort-association model with transport limitations. The reproducible contribution is the separation of prediction integrity, acquisition identifiability, handling sensitivity and score-scale transfer failure. Submission as cancer-specific validation is blocked. A methods-focused manuscript can be considered after independent human review, reporting verification and final author approval. [Readiness gates](PUBLICATION_READINESS.md) · [Simulated review](PEER_REVIEW_REPORT.md) · [Reproduction](RUNBOOK.md)
