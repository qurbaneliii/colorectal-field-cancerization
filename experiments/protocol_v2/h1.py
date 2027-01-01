"""Protocol v2, H1: near-minus-far shift next to a rectal tumor minus the difference between healthy segments."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "phase_iv"))
import core  # noqa: E402

OUTCOMES = ["explained", "partly explained", "not explained", "inconclusive"]
NEAR = {"near", "rectum"}


# ---- Score ----
def score(expression: pd.DataFrame, genes: pd.DataFrame) -> pd.Series:
    """Tumor-direction score of each sample: mean percentile inside the common background, reversed for falling genes."""
    background = expression.loc[expression.index.intersection(genes.index)]
    direction = genes["direction"][genes["direction"].ne(0)]
    return core.signed_score(core.percentile(background), direction)[0]


def person_differences(values: pd.Series, samples: pd.DataFrame, far: str) -> pd.Series:
    """Near site minus `far`, one value per person: duplicates averaged, sites paired within a visit, visits averaged."""
    table = samples[samples["site"].isin(NEAR | {far})].copy()
    table["side"] = np.where(table["site"].isin(NEAR), "near", "far")
    table["value"] = values.reindex(table["sample"]).to_numpy()
    if table["value"].isna().any():
        raise ValueError("A planned sample has no value")
    sites = table.groupby(["person", "visit", "side"])["value"].mean().unstack("side").dropna()
    return (sites["near"] - sites["far"]).groupby("person").mean()


def mixed_sex_people(expression: pd.DataFrame, symbols: pd.Series, samples: pd.DataFrame) -> list[str]:
    """People whose samples disagree in sex-linked genes, a sign of exchanged samples. Empty when the genes are not measured."""
    ranks = core.percentile(expression).rename(index=symbols)
    male = ranks.index.intersection(["RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY", "UTY", "USP9Y"])
    if "XIST" not in ranks.index or male.empty:
        return []
    called = ranks.loc[male].mean() > ranks.loc["XIST"]
    people = called[samples["sample"]].groupby(samples["person"].to_numpy()).nunique()
    return people[people > 1].index.tolist()


# ---- Intervals ----
def mean_and_error(values: pd.Series) -> tuple[float, float, int]:
    return float(values.mean()), float(values.std(ddof=1) / np.sqrt(len(values))), len(values) - 1


def interval(parts: list[tuple[float, float, int]], weights: list[float]) -> dict:
    """Weighted sum of independent means with a 95% t interval (Welch-Satterthwaite degrees of freedom)."""
    estimate = sum(w * mean for w, (mean, _, _) in zip(weights, parts, strict=True))
    variances = [(w * error) ** 2 for w, (_, error, _) in zip(weights, parts, strict=True)]
    variance = sum(variances)
    freedom = variance**2 / sum(v**2 / part[2] for v, part in zip(variances, parts, strict=True))
    half = stats.t.ppf(0.975, freedom) * np.sqrt(variance)
    return {"estimate": estimate, "ci_low": estimate - half, "ci_high": estimate + half,
            "p": float(2 * stats.t.sf(abs(estimate) / np.sqrt(variance), freedom))}


def healthy_part(differences: list[pd.Series]) -> tuple[list, list[float]]:
    """Several studies count as their plain average: an average of these studies, not a common effect."""
    return [mean_and_error(d) for d in differences], [1 / len(differences) for _ in differences]


def decide(residual: dict, healthy: dict, margin: float) -> str:
    """Four outcomes, checked in this order, so that exactly one applies. All intervals are 95%, two-sided.

    not explained: more than half of the shift remains. partly explained: a healthy difference and a residual are both above
    zero. explained: less than half remains, and not both are above zero. inconclusive: everything else."""
    if residual["ci_low"] > margin:
        return "not explained"
    if residual["ci_low"] > 0 and healthy["ci_low"] > 0:
        return "partly explained"
    if residual["ci_high"] < margin:
        return "explained"
    return "inconclusive"


def overall_outcome(primary: str, replication: str) -> str:
    """The primary result counts, unless the second healthy dataset says the opposite."""
    return "inconclusive" if {primary, replication} == {"explained", "not explained"} else primary


def compare(shift: pd.Series, differences: list[pd.Series], margin: float, factor: float = 1.0) -> dict:
    """Residual = near-minus-far shift minus factor x healthy difference. An empty list means a difference of zero."""
    parts, weights = healthy_part(differences)
    near_far = interval([mean_and_error(shift)], [1.0])
    if not parts:
        healthy, residual = {"estimate": 0.0, "ci_low": 0.0, "ci_high": 0.0, "p": np.nan}, near_far
    else:
        healthy = interval(parts, [factor * w for w in weights])
        residual = interval([mean_and_error(shift), *parts], [1.0, *(-factor * w for w in weights)])
    row = {"patients": len(shift), "healthy_people": "+".join(str(len(d)) for d in differences) or "0", "factor": factor}
    for name, part in (("shift", near_far), ("healthy", healthy), ("residual", residual)):
        row |= {name: part["estimate"], f"{name}_low": part["ci_low"], f"{name}_high": part["ci_high"]}
    row["healthy_p"] = healthy["p"]
    row |= dict(zip(("percent_explained", "percent_low", "percent_high"), percent(shift, parts, weights, factor), strict=True))
    row["outcome"] = decide(residual, healthy, margin)
    row["position_predicts_more_than_observed"] = residual["ci_high"] < 0
    row["healthy_difference_has_opposite_sign"] = healthy["ci_high"] < 0
    return row


def percent(shift: pd.Series, parts: list, weights: list[float], factor: float) -> tuple[float, float, float]:
    """100 x healthy difference / shift with Fieller's interval. Not a number when the shift is not clearly above zero."""
    mean, error, freedom = mean_and_error(shift)
    if not parts:
        return 0.0, 0.0, 0.0
    top = sum(factor * w * p[0] for w, p in zip(weights, parts, strict=True))
    top_variance = sum((factor * w * p[1]) ** 2 for w, p in zip(weights, parts, strict=True))
    limit = stats.t.ppf(0.975, min([freedom, *(p[2] for p in parts)]))
    a = mean**2 - (limit * error) ** 2
    if a <= 0:
        return 100 * top / mean, np.nan, np.nan
    root = np.sqrt(top**2 * mean**2 - a * (top**2 - limit**2 * top_variance))
    return tuple(100 * value for value in (top / mean, (top * mean - root) / a, (top * mean + root) / a))


# ---- Position of the far sample ----
def above_rectum(distance: pd.Series, heights: list[float], top: float) -> pd.DataFrame:
    """Patients whose far sample lies above the rectum, for assumed heights of the tumor above the anus."""
    return pd.DataFrame([{"tumor_height_cm": h, "patients": len(distance), "far_sample_above_rectum": int((distance + h > top).sum())}
                         for h in heights])


def linear_factor(distance: pd.Series, gap: float) -> float:
    """Mean share of the healthy sigmoid-rectum distance that separates a patient's two samples."""
    return float((distance / gap).clip(upper=1).mean())


# ---- Score scale ----
def response(expression: pd.DataFrame, genes: pd.DataFrame, log2_change: float, offset: float = 0.0) -> float:
    """Mean change of the score when every score gene moves by a known log2 amount in its own direction.

    `expression` is log2(value + offset), so genes with a count of zero stay at zero."""
    linear = 2.0**expression - offset
    fold = 2.0 ** (genes["direction"].reindex(expression.index).fillna(0) * log2_change)
    return float((score(linear.mul(fold, axis=0), genes) - score(linear, genes)).mean())


def scale_table(responses: dict[str, float], anchors: dict[str, float], acceptable: list[float], anchor_acceptable: list[float],
                reference: str = "near_far") -> pd.DataFrame:
    """Two checks: a known change added to the data, and a real large change (tumor minus normal) on the same platform."""
    table = pd.DataFrame({"known_change": responses, "tumor_minus_normal": anchors})
    table["known_change_ratio"] = table["known_change"] / responses[reference]
    table["tumor_ratio"] = table["tumor_minus_normal"] / anchors[reference]
    table["comparable"] = table["known_change_ratio"].between(*acceptable) & table["tumor_ratio"].between(*anchor_acceptable)
    table["factor_to_near_far_scale"] = 1 / table["tumor_ratio"]
    return table.rename_axis("dataset")


def final_outcome(outcome: str, rescaled_outcome: str, comparable: bool) -> str:
    """Without comparable units an outcome counts only when the rescaled analysis gives the same one."""
    return outcome if comparable or outcome == rescaled_outcome else "inconclusive"
