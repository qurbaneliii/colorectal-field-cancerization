"""Protocol v2: how often would each H1 outcome occur? Uses sample sizes and published spreads only.

Usage: python experiments/protocol_v2/simulate.py
Two designs: the near-minus-far shift of GSE90627 is fixed at its known value (what will happen now), or drawn anew
(what a repeated study would see). Writes decision_probabilities.csv, required_healthy_difference.csv and interval_coverage.csv to results/protocol_v2.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(HERE))
import h1  # noqa: E402
from expected_precision import near_far_shift, published_spreads  # noqa: E402

DRAWS = 20000
DESIGNS = {"GSE66407 (primary)": (14,), "SRP068609 (replication)": (17,), "GSE66407 and SRP068609, average": (14, 17),
           "GSE319878 (left colon)": (57,)}
EXPLAINED = [-50, 0, 50, 100]
FALLING = [-0.010, -0.019]           # the score falls toward the rectum; -0.019 is the known left-minus-right colon difference (F1)
OUTCOMES = ["over-explained", "explained", "partly explained", "not explained", "inconclusive"]


def draw(rng: np.random.Generator, mean: float, spread: float, n: int, heavy: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Mean and squared standard error of n paired differences in each of DRAWS studies."""
    noise = rng.standard_t(4, (DRAWS, n)) / np.sqrt(2) if heavy else rng.standard_normal((DRAWS, n))
    values = mean + spread * noise
    return values.mean(axis=1), values.var(axis=1, ddof=1) / n


def welch(parts: list[tuple[np.ndarray, np.ndarray, int]], weights: list[float]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    estimate = sum(w * mean for w, (mean, _, _) in zip(weights, parts, strict=True))
    variances = [w**2 * variance for w, (_, variance, _) in zip(weights, parts, strict=True)]
    total = sum(variances)
    freedom = total**2 / sum(v**2 / (n - 1) for v, (_, _, n) in zip(variances, parts, strict=True))
    half = stats.t.ppf(0.975, freedom) * np.sqrt(total)
    return estimate, estimate - half, estimate + half


def simulate(rng: np.random.Generator, pairs: tuple[int, ...], spread: float, healthy: float, margin: float, fixed: bool,
             heavy: bool = False) -> dict:
    shift, error, people = near_far_shift()
    near_far = ((np.full(DRAWS, shift), np.full(DRAWS, error**2)) if fixed
                else draw(rng, shift, error * np.sqrt(people), people, heavy))
    parts = [(*draw(rng, healthy, spread, n, heavy), n) for n in pairs]
    weights = [1 / len(pairs)] * len(pairs)
    _, healthy_low, _ = welch(parts, weights)
    _, low, high = welch([(*near_far, people), *parts], [1.0, *(-w for w in weights)])
    absent = low > margin
    partly = ~absent & (low > 0) & (healthy_low > 0)
    over = high < 0
    full = ~partly & ~over & (high < margin)
    share = [over.mean(), full.mean(), partly.mean(), absent.mean()]
    truth = shift - healthy
    return dict(zip(OUTCOMES, [*share, 1 - sum(share)], strict=True)) | {"covered": float(((low < truth) & (truth < high)).mean())}


def probabilities(config: dict) -> pd.DataFrame:
    shift, rows = near_far_shift()[0], []
    rng, falling = np.random.default_rng(config["seed"]), np.random.default_rng(config["seed"] + 2)
    margins = {"half of the shift (protocol)": config["margin"], "a third of the shift": round(shift / 3, 4), "two thirds of the shift": round(2 * shift / 3, 4)}
    for fixed in (True, False):
        for margin_name, margin in margins.items():
            if margin != config["margin"] and not fixed:
                continue
            for dataset, pairs in DESIGNS.items():
                for spread_name, spread in published_spreads().items():
                    truths = [(rng, shift * p / 100, p) for p in EXPLAINED] + [(falling, h, 100 * h / shift) for h in FALLING]
                    for generator, healthy, percent in truths:
                        result = simulate(generator, pairs, spread, healthy, margin, fixed)
                        result.pop("covered")
                        rows.append({"near_far_shift": "fixed at the known value" if fixed else "drawn anew", "margin": margin_name,
                                     "dataset": dataset, "spread": spread_name, "healthy_difference": round(healthy, 4),
                                     "percent_truly_explained": round(percent),
                                     **{name: round(float(value), 3) for name, value in result.items()},
                                     "most_likely": max(result, key=result.get)})
    return pd.DataFrame(rows)


def required_differences(config: dict) -> pd.DataFrame:
    """The near-minus-far shift is known, so each outcome belongs to a range of the healthy difference. Table of these ranges."""
    shift, error, people = near_far_shift()
    grid, rows = np.round(np.arange(-0.1, 0.1, 0.0001), 4), []
    for dataset, pairs in DESIGNS.items():
        for spread_name, spread in published_spreads().items():
            parts, weights = [(0.0, spread / np.sqrt(n), n - 1) for n in pairs], [1 / len(pairs)] * len(pairs)
            found = []
            for healthy in grid:
                moved = [(healthy, e, df) for _, e, df in parts]
                residual = h1.interval([(shift, error, people - 1), *moved], [1.0, *(-w for w in weights)])
                found.append(h1.decide(residual, h1.interval(moved, weights), config["margin"]))
            found = np.array(found)
            partly = grid[found == "partly explained"]
            rows.append({"dataset": dataset, "spread": spread_name, "not_explained_up_to": grid[found == "not explained"].max(),
                         "partly_explained_from": partly.min() if len(partly) else np.nan, "partly_explained_to": partly.max() if len(partly) else np.nan,
                         "explained_from": grid[found == "explained"].min(), "over_explained_from": grid[found == "over-explained"].min()})
    return pd.DataFrame(rows)


def coverage(config: dict) -> pd.DataFrame:
    """Does the 95% interval of the residual hold the truth in 95% of studies, also with heavy tails?"""
    rng, shift, rows = np.random.default_rng(config["seed"] + 1), near_far_shift()[0], []
    for heavy in (False, True):
        for dataset, pairs in DESIGNS.items():
            for spread_name, spread in published_spreads().items():
                result = simulate(rng, pairs, spread, shift / 2, config["margin"], False, heavy)
                rows.append({"differences": "t distribution, 4 degrees of freedom" if heavy else "normal", "dataset": dataset,
                             "spread": spread_name, "coverage": round(result["covered"], 3)})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    settings = yaml.safe_load((HERE / "config.yaml").read_text(encoding="utf-8"))
    target = ROOT / "results/protocol_v2"
    target.mkdir(parents=True, exist_ok=True)
    table = probabilities(settings)
    table.to_csv(target / "decision_probabilities.csv", index=False)
    required_differences(settings).to_csv(target / "required_healthy_difference.csv", index=False)
    coverage(settings).to_csv(target / "interval_coverage.csv", index=False)
    main = table[table["margin"].str.startswith("half") & table["near_far_shift"].str.startswith("fixed")]
    print(main.drop(columns=["margin", "near_far_shift"]).to_string(index=False))
