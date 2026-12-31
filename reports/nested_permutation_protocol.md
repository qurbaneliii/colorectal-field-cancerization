# Protocol: permutation test of the full nested procedure

> **Completion note, 31 December 2026.** The run finished on 30 December 2026: 1,000 of 1,000 permutations for Task B and
> for Task C, with p = 0.000999 for each. The [result](../results/nested_permutation/README.md) replaces the status below
> for Tasks B and C. Task A is still NOT RUN. The settings in this protocol were not changed.

**Status: the owner approved the full run for Tasks B and C on 30 December 2026, after the settings below were
committed. Task A is NOT RUN. Until a complete result is in `results/nested_permutation/`, Tasks B and C are NOT RUN.**

## Why it is needed

The published p value (0.001) comes from `scripts/run_permutation_tests.py`. That script tests one Elastic Net on
one set of outer folds, with hyperparameters taken from the observed labels. The headline Task B and Task C results
come from a different procedure: nested tuning, gene ranking and panel-size selection. The p value does not
apply to them.

## Procedure

`scripts/run_nested_permutation_test.py` permutes the labels and then repeats every step:

1. Draw three repeats of five donor-grouped outer folds from the permuted labels.
2. Tune the Elastic Net in four grouped inner folds.
3. Rank genes and choose the panel size in the inner folds with the published rule.
4. Refit on the outer training donors and score the held-out donors.

The statistic is the mean outer-fold macro-F1 over 15 folds. The observed labels go through the same code.

| Setting | Value |
|---|---|
| Permutations | 1,000 per task, fixed before the run |
| Task B null | Labels permuted across donors |
| Task C null | Tumor and adjacent labels swapped within patients |
| p value | (1 + null scores at or above the observed score) / 1,001 |
| Smallest possible p value | 0.000999 |
| Random numbers | `numpy.random.default_rng([44076, task index, iteration])` |

A partial run writes the status `PARTIAL` and no p value. The number of permutations must not change after null
scores have been seen.

## Cost

Timed on 4 CPU cores with the matrix deposited in GEO, which has the same samples as the raw-CEL matrix. These trial
scores are for timing only and are not evidence.

| Task | Runs timed | Time per run, 4 at once | 1,000 permutations on 4 cores |
|---|---:|---:|---:|
| B, healthy or adjacent | 12 | 34 s | about 2.4 hours |
| C, tumor or adjacent | 4 | 40 s | about 2.8 hours |
| A, three classes | 4 | 51 s | about 3.8 hours |

The code gave the published observed scores in these trials: 1.000 for Task B and 0.990 for Task C.
Task A gave 0.939 against 0.948 with the raw-CEL matrix.

The approved run uses the `nested-permutation` option of the full raw-data workflow. It rebuilds the raw-CEL matrix once
and splits each task into eight fixed blocks of permutations. A merge step rejects repeated permutations and mixed
matrices.

## What it cannot show

A small p value would mean that the panel policy finds a real association with the label. In Task B the label is also
the collection method, so the test cannot separate cancer from collection.
