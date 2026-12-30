# What each preprocessing route estimates

Updated 29 December 2026. Numbers are summarised in [PREPROCESSING_BENCHMARK.csv](PREPROCESSING_BENCHMARK.csv).
Every route below uses the same donors, so agreement between routes is not independent evidence.

| Route | What it computes | Uses held-out arrays? | Task B result | Valid use |
|---|---|---|---|---|
| Joint RMA (published analysis) | Background correction, a shared quantile target and probe effects fitted to all 246 arrays | Yes, expression only | AUC 1.000 | Retrospective comparison within this archive. A new sample cannot be scored without refitting |
| Training-only quantile reference (`FrozenQuantile`) | Per-array background-corrected probe ranks, median per probeset, mapped to a quantile target from training donors | No | AUC 1.000 | Held-out scoring on the same array type |
| Within-sample ranks | The same per-array ranks with no reference | No | AUC 1.000, slightly worse log loss | Scoring when no reference is available. Discards absolute intensity |
| Deposited GEO matrix | The authors' joint RMA | Yes | Agrees with recomputed RMA to rounding level in the checked arms | Checking the published source |
| Fold-local composition residualisation | Removes the linear part of ten cell-marker scores, fitted on training donors | No | Pooled AUC 0.887 | A sensitivity analysis. It answers a different question |
| Pooled quantile reference (test only) | The training-only route with test arrays allowed into the target | Yes, expression only | No change in any call | Measuring the effect of joint normalisation |

## Names

`FrozenQuantile` is a custom method. It is not fRMA: it has no pre-trained probe-effect or variance
vectors. No fRMA vector package for HG-U219 was found in the Bioconductor 3.21 catalogue. SCAN.UPC passed
a design check and was not run. No result here may be described as fRMA or SCAN.

## What the comparison shows

- **The signal does not depend on one normaliser.** Discrimination is unchanged across joint, training-only
  and reference-free routes. *CONFIRMED* in this cohort.
- **Joint normalisation is improper but not the cause.** Holding everything else fixed, adding held-out Task B
  arrays to the reference moved no probability by more than 0.0009.
  *REFUTED UNDER TESTED CONDITIONS* as the cause of the perfect score.
- **Brier score and log loss differ between the archived and corrected analyses.** Normalisation, panel policy
  and estimator all changed at once, so the difference cannot be credited to preprocessing.
- **Residualisation lowers discrimination.** This shows that the score shares variation with cell-marker
  expression. It cannot show whether that variation is biology or collection, because each class was
  collected in only one way.

No route removes the acquisition alias. All of them transform measurements after collection, and none
supplies a surgical sample from a healthy donor or a biopsy from a cancer patient.

## Reproduction status

The raw-CEL route was rebuilt with the pinned package versions on 29 December 2026. The cache index matched
`a734fa0a…` and all downstream tables were byte-identical. Joint RMA was not rerun in this session; two
earlier hosted runs reproduce it. The 28 tests marked `full_data` were not run because they need its
outputs.
