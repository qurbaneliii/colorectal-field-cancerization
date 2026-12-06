# Root-cause evidence matrix

| Hypothesis | Status | Evidence and decision boundary |
|---|---|---|
| H01 Incorrect plotting or probabilities | Refuted under tested conditions | Both pinned hosted bundles reproduce the Git-tracked curve coordinates, positive-class convention, AUC, AP and calibration bins. Original tracked source bytes differ. |
| H02 Patient-level leakage | Refuted under tested conditions | All 15 archive folds had disjoint donors and matched saved held-out identities. Three repeats were averaged per donor. |
| H03 Global supervised feature selection | Refuted for the audited compact outer fits | The code ranks on outer training. Global descriptive differential expression and final panel refit are separate stages. The fully cross-fitted follow-up isolates each calibration evaluation from all training and tuning. |
| H04 Cohort-wide preprocessing | Confirmed for historical RMA | Normalization used all arrays before splitting. AUC remains 1.0 under the independent PM representation with fold-trained reference, so cohort-wide RMA is not necessary for perfect ranking here. |
| H05 Acquisition protocol | Confirmed complete alias | 50/50 controls use colonoscopy and 98/98 CRC-associated specimens use resection. Rank 2/3 and no shared acquisition stratum. Its standalone effect magnitude is unidentifiable. |
| H06 Ischemia and handling | Supported as a plausible contributor | Stress-only AUC 0.9973 in DEV-PM-01. A 14-pair GSE37175 ex vivo delay signature gives Task B AUC 0.630. Duration, procedure and disease are not independently observed here. |
| H07 Cell composition | Supported | Composition-proxy AUC 0.9857 and fold-local residualized AUC 0.887 in DEV-PM-01. Filtering marker genes alone preserved discrimination. Proxy scores concern RNA patterns rather than directly measured cell fractions. |
| H08 Demographics/anatomy | Supported as a partial predictor | Metadata-only AUC 0.696 with age, sex and coarse side. No diagnosis-by-procurement overlap remains even after matching age, sex and side. |
| H09 Platform and technical quality | Supported as shift, cause unallocated | Two cohort-RMA intensity summaries gave AUC 0.906. GSE4107 gene ranks and score log odds differed strongly within both classes. Platform, processing and cohort differ simultaneously. |
| H10 Overfitting | Inconclusive beyond development | Learning remains high on the fixed development design with as few as 30 training donors. Negative-control refits do not reproduce observed discrimination. Generalization under a common procurement protocol remains unmeasured. |
| H11 Cancer-specific field effect | Not identifiable | Case and acquisition coefficients are not separately estimable. Within-case FOS spatial differences support local heterogeneity under surgical sampling and cannot establish the missing cancer-free contrast. |
| H12 Calibration and cutoff transport | Confirmed in exposed GSE4107 | Four-gene AUC 0.9917 and no positive calls at 0.50. Both class distributions concentrate far below cutoff. Platt improvement is measured within GSE44076 only. |
| H13 Artifact provenance | Confirmed unresolved historical bytes | Exact hosted sources verified and numerical curve coordinates match. The old tracked source digest remains unmatched. |
| H14 Interactions | Inconclusive | Multiple predictive proxies coexist. The exact acquisition alias precludes isolating their causal contributions. |

[Design](CONFOUNDING_IDENTIFIABILITY_REPORT.md) · [Prediction audit](TASK_B_FORENSIC_AUDIT.md) · [Prior matched sensitivities](../../results/VERIFY-PM-01/task_b_subsets.csv) · [Transport](CALIBRATION_TRANSFER_REPORT.md)
