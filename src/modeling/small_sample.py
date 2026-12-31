"""Intervals for results without errors, where a bootstrap has no width."""
from __future__ import annotations

from scipy.stats import binomtest


def perfect_auc_interval(n_case: int, n_control: int) -> tuple[float, float]:
    """Exact 95% interval for an ROC-AUC of 1.000 from independent samples.

    Every bootstrap resample of perfectly separated groups is also separated, so its interval
    has zero width. The smaller group size gives the number of case-control pairs that share
    no sample. All of them were ranked correctly, and the ROC-AUC is the chance that one such
    pair is. The Clopper-Pearson interval for n of n therefore holds for any score
    distribution. It ignores the remaining pairs, so it is conservative.
    """
    pairs = min(n_case, n_control)
    interval = binomtest(pairs, pairs).proportion_ci(method="exact")
    return float(interval.low), float(interval.high)
