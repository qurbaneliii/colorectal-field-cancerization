# Leakage and overfitting audit

Updated 29 December 2026. Sources: [TASK-B-RECHECK-03](../../results/TASK-B-RECHECK-03/run.json),
[TASK-B-GAP-03](../../results/TASK-B-GAP-03/run.json) and
[TASK-B-ARCHIVE-03](../../results/TASK-B-ARCHIVE-03/run.json).

**Verdict.** No donor, label or tuning leakage was found in the audited held-out predictions. Two forms of
non-independence are confirmed. Neither explains the perfect score.

| Check | Status | Evidence |
|---|---|---|
| Same donor in training and test | REFUTED UNDER TESTED CONDITIONS | All 15 folds have disjoint donors, and held-out rows match the fold file |
| Duplicate donors or arrays | REFUTED UNDER TESTED CONDITIONS | 148 unique donor codes and 246 unique CEL digests |
| Gene ranking, tuning or threshold seeing the test fold | REFUTED UNDER TESTED CONDITIONS | Code review and [fit ledger](../../results/NEST-CAL-B-02/fit_boundaries.csv) for the compact and corrected procedures |
| Joint RMA across all arrays before splitting | CONFIRMED | Transductive: test arrays influence the normalisation target. No labels are used |
| Published five-gene panel chosen on all 148 donors | CONFIRMED | Affects every "fixed panel" or "locked panel" scenario, as explained below |

## Scenarios that use a panel chosen on the whole cohort

CLC, DYNC1H1, FOS, VIP and SNORA12 were selected with all 148 donors. The confounding scenarios then kept
that panel fixed and refitted only the weights inside each fold. Their residualisers are fold-local, but
the genes had already seen every held-out donor. Results such as macro-F1 0.977 after demographic
adjustment and 0.850 after composition adjustment are therefore conditional on the panel and optimistic by
an unknown amount. The fully nested composition adjustment gives AUC 0.887 from pooled donor means and 0.856 as
the mean over folds. The headline AUC of 1.000 comes from the nested policy, which reselected genes in
each fold, and is not affected.

## How much joint normalisation matters

With folds, genes rule, tuning and classifier fixed, only the quantile reference was changed
([table](../../results/TASK-B-GAP-03/route_comparison.csv)).

| Reference built from | Fold AUC | Largest change in a held-out probability | Changed calls of 444 |
|---|---:|---:|---:|
| Training donors only | 1.000 | – | – |
| All 148 Task B donors | 1.000 | 0.0009 | 0 |
| All 246 arrays | 1.000 | 0.088 | 0 |
| None, within-sample ranks | 1.000 | 0.331 | 0 |

Letting test arrays into the reference is improper but has almost no effect here. This isolates the
reference step only. It does not test RMA's joint probe-effect fit.

## Overfitting

| Evidence | Result |
|---|---|
| Training against held-out, native policy | AUC 1.000 and 1.000. Balanced accuracy 0.9996 and 0.9949. Log loss 0.022 and 0.031 |
| Training against held-out, composition-residualized policy | AUC 0.867 and 0.856. Balanced accuracy 0.801 and 0.791. Log loss 0.447 and 0.469 |
| Inner validation against outer test | Outer loss is lower in all five nested arms and in the archived panel (0.166 against 0.208) |
| Hybridisation plate held out | AUC 1.000 for each of three plates. Balanced accuracy 1.000, 0.984 and 1.000 |
| Shuffled labels | 0 of 19 refits reached the observed AUC |
| Random five-gene panels | Median held-out AUC 0.81. 24% reach 0.90 |

The rule fixed beforehand called overfitting material if held-out AUC fell by more than 0.02 or balanced
accuracy by more than 0.05. Neither policy meets it. The native policy is at the ceiling on both sides, so
its ranking cannot reveal overfitting. The residualized policy is below the ceiling and shows a small
ordinary drop.

**Conclusion: overfitting within the cohort is REFUTED UNDER TESTED CONDITIONS as the cause of the perfect
score.** The separation is widespread in the data: 565 of 18,490 genes reach an AUC of 0.90 on their
own. That is a different problem from overfitting. A model can be free of internal overfitting and still
have learned how these specimens were collected. Generalisation to another cohort remains INCONCLUSIVE.

## Calibration boundaries

NEST-CAL-B-02 repeats gene selection inside each calibration subset and never passes the outer fold to
tuning. GSE4107 was seen before and stays out of all method choices. No independent Task B test outcome
exists. The archive stores probabilities as float32, so class columns are checked to sum to one within two
float32 epsilons.
