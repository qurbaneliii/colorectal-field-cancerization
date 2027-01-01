# Publication-readiness acceptance report

This report records acceptance gates, not scientific narrative. PASS requires an
executed, inspected, non-empty artifact; code presence alone is insufficient.

| Gate | Status | Executed evidence | Remaining action |
|---|---|---|---|
| A. Data integrity | PASS | Metadata/CEL audit, 246 GSE44076 arrays, 390 GSE41258 arrays, 98 complete pairs, canonical external patient-tissue table | None |
| B. Raw-array QC | PASS | All-array densities, custom diagnostics, two arrayQualityMetrics reports, GPL96 NUSE, exclusion sensitivity | None |
| C. Differential expression | PASS | Full-rank U0/U1/U2 and patient-fixed-effect limma outputs with BH FDR and provenance | None |
| D. Confounding and biology | PARTIAL | Second-stage tests in matched-collection and within-patient cohorts (`reports/phase_iv/`); demographic, subgroup, MCP-counter, stress, QC, preprocessing, trajectory, and tier-specific enrichment sensitivities | Collection method is aliased with Task B class, and stress or depth markers nearly match the panel. No analysis of this cohort can resolve this. The bowel-position model is in doubt: its direction, its marker genes and its dependence on single patients are open findings F1-F3 |
| E. Modeling and external boundaries | PASS | Grouped nested selection; Task B was the first-stage primary endpoint and is now a retired predictor and negative benchmark; Task C secondary; locked GSE44076 threshold; exact model versus transport-refit distinction | Independent Task B cohort remains unavailable |
| F. Uncertainty | PARTIAL | Separate fold and aggregated-OOF estimands, 1,000 group bootstraps, task-specific 1,000-permutation tests of a fixed-setting Elastic Net and, for Tasks B and C, of the full nested policy, calibration | The P value of the adenoma classifier ignores model selection (F6), and the position-adjusted shift depends on one patient (F3) |
| G. Reproducibility | PARTIAL | Locked Python/R files and a checksummed result inventory. On 1 January 2027 a [full raw-data run](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/53132685860) of commit `a550ceb` passed all 22 stages and 233 tests, including those that need the raw data, and reproduced the reported results. Later commits do not change the analysis | The run used the archives that GEO serves now. They differ from the archives of the first analysis, which are no longer available, so that difference stays unexplained ([raw-CEL audit](ai_audit/15_raw_reproduction_continuation.md)) |
| H. Manuscript content | PARTIAL | Complete sections built around confounding, 3 main tables, 3 main figures, 21 supplementary figure sets, numbered references. `make submission-package` builds the PLOS ONE files and a completed TRIPOD+AI checklist | The text omits counter-evidence (F4) and two directly relevant papers (F5), and its account of bowel position depends on F1-F3 |
| I. Authorship and declarations | PARTIAL | The manuscript records the sole author, independent affiliation, correspondence, author contributions, funding, and competing interests | An ethics statement and a disclosure of AI use are drafted in `config/plos_one/`. The author must confirm or complete every passage marked there; the final build stops while one remains |
| J. Independent Task B validation | BLOCKED | GSE44076 case status is aliased with acquisition protocol. The cohort registry lists no eligible open cohort | Obtain approved Type I JGAD000785 access and verify cohort eligibility, sampling distance, and sites |

Overall decision: **not ready: F1-F5 open**. The findings register (`docs/FINDINGS.md`) gives the
evidence for each finding. This replaces the verdict of 1 January 2027 that only the author's
declarations were missing. Gate J is a limit of the available data, and gate G stays partial only
because of the first analysis's archives.
