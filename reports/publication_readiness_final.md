# Publication-readiness acceptance report

This report records acceptance gates, not scientific narrative. PASS requires an
executed, inspected, non-empty artifact; code presence alone is insufficient.

| Gate | Status | Executed evidence | Remaining action |
|---|---|---|---|
| A. Data integrity | PASS | Metadata/CEL audit, 246 GSE44076 arrays, 390 GSE41258 arrays, 98 complete pairs, canonical external patient-tissue table | None |
| B. Raw-array QC | PASS | All-array densities, custom diagnostics, two arrayQualityMetrics reports, GPL96 NUSE, exclusion sensitivity | None |
| C. Differential expression | PASS | Full-rank U0/U1/U2 and patient-fixed-effect limma outputs with BH FDR and provenance | None |
| D. Confounding and biology | PARTIAL | Second-stage tests in matched-collection and within-patient cohorts (`reports/phase_iv/`); demographic, subgroup, MCP-counter, stress, QC, preprocessing, trajectory, and tier-specific enrichment sensitivities | Collection method is aliased with Task B class, and stress or depth markers nearly match the panel. No analysis of this cohort can resolve this. The within-patient gradient is partly bowel position |
| E. Modeling and external boundaries | PASS | Grouped nested selection; Task B was the first-stage primary endpoint and is now a retired predictor and negative benchmark; Task C secondary; locked GSE44076 threshold; exact model versus transport-refit distinction | Independent Task B cohort remains unavailable |
| F. Uncertainty | PASS | Separate fold and aggregated-OOF estimands, 1,000 group bootstraps, task-specific 1,000-permutation tests of a fixed-setting Elastic Net and, for Tasks B and C, of the full nested policy, calibration | Prospective uncertainty remains unavailable |
| G. Reproducibility | PARTIAL | Locked Python/R files and a checksummed result inventory | See the [raw-CEL audit](ai_audit/15_raw_reproduction_continuation.md) for current input and execution evidence. Historical TAR identity remains unresolved. |
| H. Manuscript content | PASS | Complete sections built around confounding, 3 main tables, 3 main figures, 18 supplementary figure sets, numbered references | Submission metadata is tracked separately |
| I. Authorship and declarations | PARTIAL | The manuscript records the sole author, independent affiliation, correspondence, author contributions, funding, and competing interests | The author must confirm these fields and add an ethics statement for the reuse of public data |
| J. Independent Task B validation | BLOCKED | GSE44076 case status is aliased with acquisition protocol. The cohort registry lists no eligible open cohort | Obtain approved Type I JGAD000785 access and verify cohort eligibility, sampling distance, and sites |

Overall decision is **partial publication readiness**. Review the raw-CEL
audit for the run-specific gates and historical archive identity.
