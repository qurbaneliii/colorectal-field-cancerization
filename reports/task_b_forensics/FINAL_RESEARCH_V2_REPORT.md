# Task B forensic report, version 2

29 December 2026. Supersedes [version 1](FINAL_RESEARCH_REPORT.md).

## Conclusion

A gene-expression score separates normal mucosa of colorectal cancer patients from mucosa of healthy
donors in GSE44076 with an AUC of 1.000. The number is correct. It is not evidence of field cancerization.
Every patient sample came from surgery and every healthy sample from colonoscopy, so the data cannot say
whether cancer or collection produced the difference.

Tests for the ordinary technical explanations came back negative: plotting, labels, donor leakage,
overfitting, normalisation and array batch. Two contributors related to collection have support: tissue
handling and cell composition. Published results from a study that used biopsies in both groups do not
clearly show the same gene directions.

## Main results

| Question | Answer | Status |
|---|---|---|
| What are the 148 records? | 148 donors with one specimen each (50 healthy, 98 patients), scored three times | CONFIRMED |
| Are the stored metrics right? | 2,719 recalculations agree. The corrected pipeline was rebuilt from raw CEL files, and 16 tables from three experiments came out byte-identical | CONFIRMED |
| Was there a reporting error? | Yes. Threshold metrics treated healthy donors as positive. Fixed in code. AUC is not affected | CONFIRMED |
| Is the original figure source recovered? | Its values, yes. The exact file behind the recorded digest, no | INCONCLUSIVE |
| Is overfitting the cause? | No sign of it. Training and held-out balanced accuracy are 0.9996 and 0.9949 | REFUTED UNDER TESTED CONDITIONS |
| Is joint normalisation the cause? | No. Swapping the reference changed none of 444 calls | REFUTED UNDER TESTED CONDITIONS |
| Is array batch the cause? | No. Three plates hold both classes, and a model trained on two plates scores the third with AUC 1.000 | REFUTED UNDER TESTED CONDITIONS |
| Do handling and composition contribute? | Yes, but neither is shown to be the whole explanation | SUPPORTED |
| Is the five-gene panel special? | Only partly. Random five-gene panels have a median AUC of 0.81 | CONFIRMED |
| Is there a cancer-specific field effect? | Cannot be determined here | NOT IDENTIFIABLE |
| Do the gene directions hold with matched collection? | 69% agreement against 65% expected, P = 0.056. None of 101 field genes is in the primary list | INCONCLUSIVE, leaning against |
| Is there independent validation? | No | BLOCKED |

## Gates

| Gate | Status | Reason |
|---|---|---|
| 1 Prediction integrity | PARTIAL | All values reconcile. The original source bytes are missing |
| 2 Data provenance | PARTIAL | Donors, arrays, plates and digests are verified. The older raw-archive digest, handling times and extraction batches are unavailable |
| 3 Leakage control | PASS | For the nested policies. Fixed-panel scenarios are labelled as conditional |
| 4 Preprocessing | PARTIAL | Four references compared. SCAN not run, and no fRMA vectors exist for this array |
| 5 Overfitting | PASS | Below the limit fixed beforehand |
| 6 Identifiability of a cancer effect | FAIL | Exact alias of class and collection |
| 7 Biological interpretation | PARTIAL | Contributors supported, cause unknown |
| 8 Independent validation | BLOCKED | No accessible cohort with matched collection |
| 9 JGAD000785 legal access | BLOCKED | Needs an approved institutional application |
| 10 JGAD000785 scientific fit | FAIL | For the original protocol: 7 healthy sigmoid donors, and SNORA12 not measurable |
| 11 Reproducibility | PARTIAL | The corrected pipeline reproduces exactly. Joint RMA and 28 full-data tests were not rerun |
| 12 Clinical use | NOT APPLICABLE | No clinical claim is made |

## What may and may not be claimed

**May.** The observed groups differ strongly and reproducibly. The analysis is free of donor leakage. Perfect
discrimination can arise in a design where disease and collection cannot be separated.

**May not.** That the panel detects field cancerization, that it would work in patients, that any adjustment
removed the collection effect, or that GSE4107, GSE41258 or the Ikuta tables validate it.

## Limits of this audit

- Every new analysis reuses the same 148 donors. Agreement between them is not replication.
- Some of the recheck rules were written after the relevant numbers had been noticed. The
  [plan](RECHECK_PLAN.md) says which.
- The training-versus-held-out comparison cannot expose overfitting when both sides are perfect. The
  composition-adjusted policy, below the ceiling, gives the more informative test.
- The Ikuta comparison rests on published lists of large effects from 14 patients who also differ from the
  controls in age and hospital.
- The audit was performed by an automated assistant. No independent human reviewer has checked it.

## Next step

Data, not modelling. The useful experiment is normal mucosa taken by colonoscopy from patients and healthy
donors at the same site, with hospital and batch recorded. JGAD000785 is the nearest existing source, and
an eligible investigator would have to apply. A draft is ready
([access and feasibility](IKUTA_ACCESS_AND_FEASIBILITY.md)).

## Evidence

| Topic | Document |
|---|---|
| Predictions, metrics, figure trace | [TASK_B_FORENSIC_AUDIT](TASK_B_FORENSIC_AUDIT.md) |
| Leakage and overfitting | [DATA_LEAKAGE_AUDIT](DATA_LEAKAGE_AUDIT.md) |
| Preprocessing routes | [PREPROCESSING_COMPARISON](PREPROCESSING_COMPARISON.md) |
| Design, batch and causal diagram | [CONFOUNDING_IDENTIFIABILITY_REPORT](CONFOUNDING_IDENTIFIABILITY_REPORT.md) |
| Competing causes | [ROOT_CAUSE_ANALYSIS](ROOT_CAUSE_ANALYSIS.md) |
| Genes and mechanisms | [BIOLOGICAL_INTERPRETATION](BIOLOGICAL_INTERPRETATION.md) |
| Validation status and cohorts | [EXTERNAL_VALIDATION_REPORT](EXTERNAL_VALIDATION_REPORT.md), [registry](DATASET_ELIGIBILITY_REGISTRY.csv) |
| Experiments, figures, decisions | [EXPERIMENT_REGISTRY](EXPERIMENT_REGISTRY.csv), [FIGURE_REGISTRY](FIGURE_REGISTRY.csv), [DECISION_LOG](DECISION_LOG.md) |
| Status and resume point | [RESEARCH_STATE](RESEARCH_STATE.md) |
