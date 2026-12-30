# Verdict on manuscript claims

"Weaken" and "remove" describe the text at `876f52c`. The last column says what the branch now does.

| # | Claim in the audited manuscript | Verdict | Reason | On this branch |
|---|---|---|---|---|
| 1 | All arrays, pairs and exclusions were reconciled to GEO | **Supported** | Re-parsed independently with no differences | Kept |
| 2 | Adjacent and healthy samples differ in expression after age and sex adjustment (1,580 genes) | **Supported** | Independent fit gives 1,579 | Kept, described as surgical against biopsy tissue |
| 3 | There is a high-confidence field signature | **Weaken** | Real group difference, but 101 was a miscount (A19), and "field" is not shown | Now 107 genes. Acquisition sensitivity added |
| 4 | The signature is "composition robust" | **Weaken** | Muscle and nerve were never measured. Retention falls further when they are added | Both figures reported |
| 5 | Task B classification is near-perfect in internal validation | **Supported as arithmetic** | Recomputed and rerun identically | Kept with exact intervals |
| 6 | The Task B panel detects a field effect | **Remove** | Class equals collection method. Stress genes alone reach macro-F1 0.992. The signal was not shown in GSE161023 (AUC 0.476, 7 controls, inconclusive) | Text says it cannot be attributed to field cancerization |
| 7 | Residualization and matching support robustness | **Weaken** | They address demographics only and use a panel chosen on all donors | Condition stated, 0.843 added |
| 8 | Stress genes are a small part of the findings | **Weaken** | FOS is in the primary panel | Disclosed in abstract, results and discussion |
| 9 | Task B sensitivity, specificity, predictive values and PR-AUC in the tables | **Remove the old values** | Healthy was treated as positive | Regenerated |
| 10 | Task C ranks tumor above normal on another platform (AUC 0.983) | **Supported** | Recomputed; patient-level interval is valid | Kept |
| 11 | Threshold and calibration transport are incomplete | **Supported** | Specificity 0.558, slope 2.62 | Kept |
| 12 | The external estimand, threshold rule and Tier 1 rule were prespecified | **Remove** | Git history shows they were changed after external results existed | Removed. Order of events stated |
| 13 | The compact models are useful as compact models | **Weaken** | Single genes chosen on GSE44076 match them | Baselines added |
| 14 | Extracellular-matrix and stromal enrichment | **Supported as description** | Deeper surgical sampling could also produce it, and muscle terms appear among the provisional genes | Kept as association |
| 15 | Permutation p = 0.001 | **Supported, conditional** | Tuning was not repeated in each permutation. A smaller test that repeats it agrees | Already stated in Methods |
| 16 | No clinical readiness or causal claim | **Supported** | Correct and stated consistently | Kept |

## One-sentence version the data support

Surgical-margin mucosa from cancer patients and biopsy mucosa from healthy donors have clearly different
expression in GSE44076, and this cohort cannot tell whether cancer or collection method is the cause.
