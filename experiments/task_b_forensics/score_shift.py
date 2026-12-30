"""Describe cross-study rank and log-odds shifts without adapting the model."""

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import expit, logit

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.task_b_forensics.crossfit import bootstrap_indices  # noqa: E402
from experiments.task_b_forensics.triangulate import seal  # noqa: E402


def summarize(run, output):
    scenarios = {
        "development_resubstitution": (
            "gse4107_refit_development_ranks.csv",
            "gse4107_refit_development_scores.csv",
        ),
        "evaluated_GSE4107": ("gse4107_unlabelled_ranks.csv", "gse4107_evaluation_predictions.csv"),
    }
    rows, paths = [], []
    for role, (ranks, scores) in scenarios.items():
        rank_path, score_path = run / ranks, run / scores
        paths += [rank_path, score_path]
        x = pd.read_csv(rank_path).set_index("sample_id", verify_integrity=True)
        values = pd.read_csv(score_path).set_index("sample_id", verify_integrity=True)
        if set(x.index) != set(values.index):
            raise ValueError("Rank and label identities differ")
        p = values.probability_adjacent_normal.to_numpy()
        y = values.y_true.eq("adjacent_normal").to_numpy()
        z = logit(np.clip(p, 1e-12, 1 - 1e-12))
        fields = x.loc[values.index].assign(log_odds=z, y_true=values.y_true)
        byclass = fields.groupby("y_true")
        for label, subset in byclass:
            rows.extend(
                dict(role=role, label=label, n=len(subset), feature=k, median=subset[k].median())
                for k in subset.columns
                if k != "y_true"
            )
    offsets = [
        brentq(lambda b: np.mean(expit(z[idx] + b)) - y[idx].mean(), -100, 100)
        for idx in bootstrap_indices(y)
    ]
    frame = pd.DataFrame(rows)
    table = frame.pivot(index=["label", "feature"], columns="role", values="median").reset_index()
    table["external_minus_development_median"] = (
        table.evaluated_GSE4107 - table.development_resubstitution
    )
    output.mkdir(parents=True, exist_ok=False)
    table.to_csv(output / "assay_rank_shift.csv", index=False)
    low, high = np.percentile(offsets, [2.5, 97.5])
    pd.DataFrame(
        [
            dict(
                metric="calibration_in_large",
                draws=len(offsets),
                ci_low=low,
                ci_high=high,
                interpretation="stratified donor conditional bootstrap",
            )
        ]
    ).to_csv(output / "calibration_interval.csv", index=False)
    seal(output, "GSE4107-SHIFT-02", paths)
    print(table.to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    summarize(args.run, args.output)
