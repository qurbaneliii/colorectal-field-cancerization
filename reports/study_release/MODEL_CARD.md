# Model and use record

| Artifact | Intended endpoint and attributes |
|---|---|
| DEV-PM-01 | Donor-grouped comparison of two development endpoints. Train-only gene discovery, PM interpolation or rank summaries, nested regularization and thresholds. Fold policies identify selected genes and split-specific reference digests. Models are research evaluations with overlapping training sets across repeats. |
| C2-PM-L2-01 | Retrospective GPL96 primary tumor versus normal colon. Refitted on 196 GSE44076 paired cancer specimens. CEMIP and ETV4 in that order. Balanced L2 logistic regression with stored mean, scale and coefficients. Inclusive historical 0.41 threshold. |
| Historical Task C | FOXQ1, CEMIP and ETV4 paired development model, then separate CEMIP/ETV4 Elastic Net transport refit. Exact three-gene transport is ineligible on GPL96 because FOXQ1 is missing. |
| Historical Task B | CLC, DYNC1H1, FOS, VIP and SNORA12. Adjacent surgical mucosa versus colonoscopy healthy mucosa. A matched endoscopic application requires an empirical assay bridge and an approved independent cohort. |

The C2-PM-L2-01 bundle binds its reference, CDF, mapping, extract code, rank universe, numeric classifier and development roster. See the model bundle and score manifest for per-component checksums. The full bundle can be regenerated as documented in the runbook. FDA or clinical decisions, probability transfer to other patient populations and prospective screening are outside the intended research use.

Independent Task B scoring remains blocked. The synthetic eligibility-to-evaluator test verifies alignment, scaler arithmetic, compatible endpoint, platform and explicit canonical donor exclusion. The controlled dataset and assay bridge are unavailable. The historical combined evaluator remains a compatibility entry point for precomputed expression.

[Development policies](../../results/DEV-PM-01/policies.csv) · [Model lock](../../results/TRANSPORT-PM-01/bundle.json) · [Transport score lineage](../../results/TRANSPORT-PM-01/scores.json)
