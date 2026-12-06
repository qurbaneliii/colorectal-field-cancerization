# Scientific hypotheses and decisions

The retrospective estimand is separation of two observed normal-mucosa cohorts. The acquisition-matched estimand requires an eligible healthy and cancer-associated contrast with common collection, handling and sites. Use the unchanged [analysis plan](STATISTICAL_ANALYSIS_PLAN.md) and [causal assumptions](CAUSAL_ASSUMPTIONS.md).

| Hypothesis | Prediction and falsification |
|---|---|
| Perfect archived metrics result from data leakage or artifact mismatch | Recompute and match per-repeat, per-fold and donor predictions. Any incorrect label mapping or train/test identity invalidates the affected score. Observed checks passed within the exact hosted evidence; earlier tracked digests remain unresolved. |
| Joint RMA is required for perfect separation | Fit verified local CEL statistics with a reference trained within each split. AUC 1.0 after refitting refutes necessity for this retrospective dataset. |
| Handling signatures carry some of the same variation | Derive feature directions solely from paired normal-tissue handling cohorts, then score Task B. Concordance supports sensitivity to mechanisms related to handling. Direct attribution requires crossed or paired procurement designs. |
| Transport error is a probability-scale problem | Preserve exact rank universe and cutoff, compare ranking and the observed class-score distributions separately. The exposed four-gene sensitivity supports severe cutoff transfer failure. |
| Cancer-associated biology persists at common acquisition | Test the prespecified locked assay and endpoint in an independently eligible acquisition-matched cohort. This is currently blocked. |

Full cohort differential expression and downstream enrichment are descriptive biological evidence and cannot be used to select features inside grouped validation.
