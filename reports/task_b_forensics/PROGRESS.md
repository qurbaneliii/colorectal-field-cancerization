# Task B investigation progress

> Status on 6 December 2026. Current gates are in [FINAL_RESEARCH_V2_REPORT](FINAL_RESEARCH_V2_REPORT.md#gates) and the resume point is in [RESEARCH_STATE](RESEARCH_STATE.md).

The initial recovery recorded main at `876f52c0cff4d3614de2dced9253559a1f31dacd` and started this isolated branch at integration revision `61262fb673cf07e892a792a7673f12f242f06585`. This is a retrospective follow-up. The [analysis plan](STATISTICAL_ANALYSIS_PLAN.md) and [exploratory amendments](EXPLORATORY_ADDITIONS.md) define the applicable success criteria.

| Phase | Status | Executed evidence and boundary |
|---|---|---|
| 0 Recovery | Complete | Recovered reports, verified prior full-data pipeline runs, scoped stacked integration. [Research state](RESEARCH_STATE.md) |
| 1 Prediction forensics | Partial | Recovered, checksum-verified and re-scored both hosted bundles. Older tracked figure-source hash remains unmatched. [Audit](TASK_B_FORENSIC_AUDIT.md) |
| 2 Root causes | Complete for identifiable comparisons | Checked competing explanations with positive, negative and unresolved findings. [Matrix](ROOT_CAUSE_ANALYSIS.md) |
| 3 Causal structure | Complete | Computed exact alias, rank deficiency and overlap. The target causal comparison requires new data. [Design](CONFOUNDING_IDENTIFIABILITY_REPORT.md) |
| 4 Leakage | Complete for audited scope | Reconciled historical held-out identity and documented global RMA exposure. Tested fit scope for corrected procedure. [Leakage audit](DATA_LEAKAGE_AUDIT.md) |
| 5 Preprocessing | Partial | Reproduced historical RMA and ran sample-local PM, training-reference and rank controls. Established SCAN and fRMA were preflighted and require separate executed comparison. [Benchmark](PREPROCESSING_BENCHMARK.csv) |
| 6 Confounding | Partial | Executed or retained metadata, stress, composition, residualization, QC, handling and identifiability controls. Within-acquisition case permutations are degenerate. Individual clinical handling is absent. [Experiments](CONFOUNDING_EXPERIMENTS.csv) |
| 7 Cohort discovery | Partial | Verified public handling and spatial inputs. No untouched acquisition-matched Task B cohort verified. [Registry](DATASET_ELIGIBILITY_REGISTRY.csv) |
| 8 Conditional scenarios | Partial | Executed retrospective, restricted within-case and exposed transport scenarios. Truly acquisition-matched Task B testing is blocked on assay, procurement, independence and access. [External report](EXTERNAL_VALIDATION_REPORT.md) |
| 9 Architecture | Complete for evaluated scope | Used compact regularized models and retained previously measured alternatives. No post-hoc expansion to select a winner. [Benchmark](MODEL_BENCHMARK.csv) |
| 10 Nested evaluation | Complete | Fifteen grouped outer splits, calibration holdouts and nested tuning. Saved score and fit ledgers. [Run](../../results/NEST-CAL-B-02/run.json) |
| 11 Transfer | Partial | Re-ran the exposed GSE4107 sensitivity after the assay score lock. Full five-gene and new calibrated-model transport remain unmeasured. [Transfer](CALIBRATION_TRANSFER_REPORT.md) |
| 12 Robustness | Partial | Conditional intervals, donor shuffles, learning and synthetic identifiability controls. New-cohort variance and a rigorous new permutation reference distribution remain unmeasured. [Robustness](ROBUSTNESS_REPORT.md) |
| 13 Biology | Partial | Compared selected genes, external delay and surgical FOS contrasts, and reviewed prior enrichment. Full spatial score, adenoma effect and cell-specific replication remain open. [Biology](BIOLOGICAL_INTERPRETATION.md) |
| 14 Physics | Complete decision | Simple design simulation answered the estimability question. No biophysical model has identifiable parameters from these observations. [Robustness](ROBUSTNESS_REPORT.md) |
| 15 Contribution | Complete | Specified a retrospective validation-methods contribution and falsification design. [Contribution](SCIENTIFIC_CONTRIBUTION.md) |
| 16 Engineering | Complete for evaluated scope | Versioned reruns, score locking, fit ledgers, fold checks and reproducible figures. Raw input preparation stays in the existing raw pipeline. [Runbook](RUNBOOK.md) |
| 17 Integration | Ready for review | Isolated follow-up stacked on the reviewed baseline. Protected history and unrelated worktrees were preserved. [PR audit](PR_AUDIT.md) |
| 18 Scientific QA | Complete for evaluated scope | Regression tests for false perfect scores, group isolation, assay matching and stale evidence. Exact archive replay passed on the hosted runner. [Lineage](ARTIFACT_LINEAGE.md) |
| 19 Publication evidence | Complete | Verified figures, benchmark tables, source prediction lineage and claim matrix. [Evidence manuscript](../../manuscript/task-b-forensics.md) |
| 20 Adversarial review | Partial | Internal stress review recorded. Independent human peer review remains pending. [Review](PEER_REVIEW_REPORT.md) |
| 21 Manuscript readiness | Partial | Methods-focused evidence package prepared. Cancer-specific and clinical claims remain blocked. [Readiness gates](PUBLICATION_READINESS.md) |

## Continuation dependencies

Run the [reproduction commands](RUNBOOK.md) from this version. To resolve the remaining historical lineage question, obtain the original prediction CSV bytes with the tracked source digest through an authorized archive. Match the byte hash before updating the figure ledger. An untouched Task B cohort needs documented procurement overlap, independent donors, normal histology, sufficient sample counts, an acceptable feature assay including any required snoRNA, and authorized access. Use the frozen primary decision rules in the [earlier SAP](../study_release/SAP.md). Independent review and journal-specific formatting require the authors' submission decision.
