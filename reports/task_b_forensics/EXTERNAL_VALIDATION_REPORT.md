# External evidence and validation status

Updated 29 December 2026.

**Verdict.** Task B has no independent validation. The only external Task B cohort scored so far was already
known to the project and has the same collection problem. No cohort that would fix this is openly available.

| Cohort | Endpoint | Status | What it shows |
|---|---|---|---|
| GSE4107 | Task B, four genes | Previously exposed sensitivity analysis, not validation | 22 donors. AUC 0.992 with the deposited matrix and 0.983 with raw RMA. At the locked 0.50 cutoff no patient is called positive, so sensitivity is 0. The collection contrast is the same as in development ([source](https://pubmed.ncbi.nlm.nih.gov/17317818/), [transfer report](CALIBRATION_TRANSFER_REPORT.md)) |
| GSE41258 | Task C, tumour against normal | A different endpoint | 233 specimens from 190 donors. It says nothing about healthy against cancer-associated normal mucosa ([model card](../study_release/MODEL_CARD.md)) |
| GSE37175, GSE90627 | Handling and location | Exploratory | Surgical tissue only, no healthy donors |
| JGAD000785 | Task B with matched collection | BLOCKED | Controlled access. Up to 17 healthy and 53 CRC donors with usable biopsies, 7 and 28 at the sigmoid. SNORA12 not measurable ([access and feasibility](IKUTA_ACCESS_AND_FEASIBILITY.md)) |

## Gate

| Requirement for validation | JGAD000785 |
|---|---|
| Same collection method in both groups | PASS |
| Donor-level independence from development | PARTIAL (plausible, needs identity check) |
| Hospital recorded and not aliased | PASS (public, unbalanced, estimable) |
| Library batch and extraction kit recorded | BLOCKED (not published) |
| Original five-gene model can be computed | FAIL |
| Precision target (interval width 0.20 or less) | FAIL (about 0.26 at best, assuming AUC 0.70) |
| Legal access | BLOCKED (approved institutional application needed) |

A future test must fix the genes, normalisation, model and cutoff before labels are joined to expression.
Public differential-expression tables from the same donors were used for a direction check. They gave no
clear support for the GSE44076 directions ([IKUTA-DEG-03](../../results/IKUTA-DEG-03/direction_concordance.csv)).
Those lists are now known to the project and may not be used to choose genes for a test in those donors.

See the [registry](DATASET_ELIGIBILITY_REGISTRY.csv), [search log](DATASET_SEARCH_LOG.md) and
[precision planning](../study_release/VALIDATION_PRECISION.md).
