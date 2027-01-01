"""Protocol v2, secondary analyses: marker direction, procurement gene sets, robustness, bias and the classifier check."""
from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd
from h1 import NEAR, core, interval, mean_and_error, person_differences


# ---- F2: direction of the position markers in healthy segments ----
def marker_table(log2: pd.DataFrame, detected: pd.DataFrame, samples: pd.DataFrame, far: str, markers: list[str],
                 share: float) -> pd.DataFrame:
    """Near site minus `far` in log2 units. `log2` is already raised to the floor; `detected` marks values above it."""
    rows = []
    for gene in markers:
        if gene not in log2.index:
            rows.append({"gene": gene, "status": "not measured"})
            continue
        sides = samples[samples["site"].isin(NEAR | {far})]
        above = detected.loc[gene, sides["sample"]].groupby([sides["person"].to_numpy(), sides["site"].isin(NEAR).to_numpy()]).any()
        present = above.groupby(level=1).mean().ge(share)
        status = {2: "measured", 1: "size is a lower limit", 0: "below the detection floor"}[int(present.sum())]
        difference = person_differences(log2.loc[gene], samples, far)
        row = {"gene": gene, "status": status, "people": len(difference)}
        if present.any():
            test = interval([mean_and_error(difference)], [1.0])
            row |= {"log2_difference": test["estimate"], "ci_low": test["ci_low"], "ci_high": test["ci_high"], "p": test["p"],
                    "higher_near": int((difference > 0).sum())}
        rows.append(row)
    return pd.DataFrame(rows)


def array_floor(log2: pd.DataFrame, symbols: pd.Series, pattern: str, quantile: float) -> pd.Series:
    """Detection floor of each array: a high quantile of olfactory receptor genes, which mucosa does not express."""
    silent = symbols.reindex(log2.index).fillna("").str.match(pattern)
    if silent.sum() < 50:
        raise ValueError("Too few silent genes to set a detection floor")
    return log2[silent.to_numpy()].quantile(quantile)


# ---- H2: are procurement genes over-represented in adjacent against healthy mucosa? ----
def enrichment(statistic: pd.Series, abundance: pd.Series, direction: pd.Series, count: int, neighbors: int, seed: int) -> dict:
    """Mean signed statistic of a directed gene set against random sets. Each gene is replaced by one of the `neighbors` genes
    outside the set that are closest to it in average abundance."""
    direction = direction[direction.index.isin(statistic.index)]
    outside = abundance[~abundance.index.isin(direction.index)].sort_values()
    rng, values = np.random.default_rng(seed), statistic[outside.index].to_numpy()
    null = np.zeros(count)
    for gene, sign in direction.items():
        start = np.clip(np.searchsorted(outside.to_numpy(), abundance[gene]) - neighbors // 2, 0, len(outside) - neighbors)
        null += sign * values[start + rng.integers(0, neighbors, count)]
    observed, null = float((statistic[direction.index] * direction).mean()), null / len(direction)
    return {"genes": len(direction), "mean_signed_statistic": observed, "random_mean": float(null.mean()), "random_sd": float(null.std()),
            "random_p95": float(np.quantile(null, 0.95)), "p_one_sided": float((1 + (null >= observed).sum()) / (count + 1)),
            "same_direction": int((statistic[direction.index] * direction > 0).sum())}


def correlation_inflation(residuals: pd.DataFrame, direction: pd.Series) -> float:
    """Variance inflation of a set mean from correlated genes (CAMERA): 1 + (m - 1) x mean signed correlation."""
    part = residuals.loc[residuals.index.intersection(direction.index)]
    signed = part.mul(direction[part.index], axis=0)
    correlation = np.corrcoef(signed.to_numpy())
    m = len(part)
    return float(1 + (correlation.sum() - m) / m)


def procurement_units(field: pd.Series, delay: pd.Series) -> dict:
    """Bias analysis: how many times the measured delay effect would be needed, and what share of the field profile it could match."""
    shared = field.index.intersection(delay.index)
    x, y = delay[shared], field[shared]
    slope = float((x * y).sum() / (x**2).sum())
    return {"genes": len(shared), "delay_units_needed": slope, "share_of_squared_field_effect": float(slope * (x * y).sum() / (y**2).sum())}


# ---- F3: how fragile are the published marker-adjusted shifts? Sensitivity only, never the primary analysis ----
def adjusted_shift(shift: np.ndarray, marker: np.ndarray) -> dict:
    """Intercept and slope of shift on marker difference, with classical and HC3 intervals for the intercept."""
    design = np.column_stack([np.ones(len(shift)), marker])
    fit = core.least_squares(shift, design)
    inverse = np.linalg.inv(design.T @ design)
    leverage = np.einsum("ij,jk,ik->i", design, inverse, design)
    scaled = (shift - design @ fit["estimate"].to_numpy()) / (1 - leverage)
    robust = np.sqrt(np.diag(inverse @ (design.T * scaled**2) @ design @ inverse))
    margin = core.student_t.ppf(0.975, len(shift) - 2) * robust[0]
    return {"adjusted": fit["estimate"][0], "ci_low": fit["ci_low"][0], "ci_high": fit["ci_high"][0],
            "hc3_low": fit["estimate"][0] - margin, "hc3_high": fit["estimate"][0] + margin,
            "slope": fit["estimate"][1], "slope_p": fit["p"][1], "largest_leverage": float(leverage.max())}


def robustness(shift: pd.Series, marker: pd.Series, reliability: list[float], seed: int, draws: int) -> pd.DataFrame:
    """Leave one patient out, patient bootstrap, and correction of the slope for an unreliable marker."""
    x, y = marker.to_numpy(float), shift.to_numpy(float)
    full = adjusted_shift(y, x)
    rows = [{"analysis": "all patients", **full}]
    for i, patient in enumerate(shift.index):
        keep = np.arange(len(y)) != i
        rows.append({"analysis": f"without {patient}", **adjusted_shift(y[keep], x[keep])})
    pick = np.random.default_rng(seed).integers(0, len(y), (draws, len(y)))
    xb, yb = x[pick], y[pick]
    centered = xb - xb.mean(axis=1, keepdims=True)
    slope = (centered * yb).sum(axis=1) / (centered**2).sum(axis=1)
    low, high = np.quantile(yb.mean(axis=1) - slope * xb.mean(axis=1), [0.025, 0.975])
    rows.append({"analysis": "patient bootstrap", "adjusted": full["adjusted"], "ci_low": low, "ci_high": high})
    rows += [{"analysis": f"marker reliability {value}", "adjusted": y.mean() - full["slope"] / value * x.mean(), "slope": full["slope"] / value}
             for value in reliability]
    return pd.DataFrame(rows)


def common_slope(parts: dict[str, tuple[pd.Series, pd.Series]]) -> pd.DataFrame:
    """One slope for all cohorts and one adjusted shift per cohort."""
    names = list(parts)
    design = np.vstack([np.column_stack([np.tile(np.eye(len(names))[i], (len(parts[n][0]), 1)), parts[n][1]]) for i, n in enumerate(names)])
    fit = core.least_squares(np.concatenate([parts[n][0].to_numpy(float) for n in names]), design)
    return fit.assign(term=[f"adjusted shift, {n}" for n in names] + ["common slope"])


# ---- F6: classifier permutation test that repeats the choice of the model ----
def holm_family(found: dict[str, float], planned: list[str]) -> pd.DataFrame:
    """Holm's correction over the planned tests. The family never shrinks: a missing test counts as P = 1."""
    unknown = set(found) - set(planned)
    if unknown:
        raise ValueError(f"Not in the planned family: {sorted(unknown)}")
    table = pd.DataFrame({"test": planned, "p": [found.get(name, np.nan) for name in planned]})
    return table.assign(p_holm=core.holm(table["p"].fillna(1).tolist()))


def selection_permutation(blocks: dict[str, np.ndarray], labels: np.ndarray, auc_of: Callable[[str, np.ndarray, np.ndarray], float],
                          permutations: int, seed: int) -> dict:
    """The statistic is the best cross-validated AUC over all candidates, in the real and in every permuted dataset."""
    rng = np.random.default_rng(seed)

    def best(y: np.ndarray) -> float:
        return max(auc_of(kind, x, y) for kind, x in blocks.items())

    observed, null = best(labels), np.array([best(rng.permutation(labels)) for _ in range(permutations)])
    return {"best_auc": observed, "null_median": float(np.median(null)), "p": float((1 + (null >= observed).sum()) / (permutations + 1))}
