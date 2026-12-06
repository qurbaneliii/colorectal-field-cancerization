"""Verify every development fold and summarize donor-conditional uncertainty."""

import argparse
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import expit, logit
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    confusion_matrix,
    f1_score,
    log_loss,
    roc_auc_score,
)

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.verify_phase_ii import binary_metrics  # noqa: E402
from src.data.provenance import file_sha256  # noqa: E402


def calibration(y, p):
    x = logit(np.clip(p, 1e-12, 1 - 1e-12))
    offset = brentq(lambda b: expit(b + x).mean() - y.mean(), -100, 100)
    separated = max(x[~y]) <= min(x[y]) or max(x[y]) <= min(x[~y])
    if separated or np.ptp(x) < 1e-12:
        return offset, np.nan
    design = np.column_stack([np.ones(len(x)), x])
    beta = np.array([0.0, 1.0])
    for _ in range(60):
        pr = expit(design @ beta)
        info = (design.T * (pr * (1 - pr))) @ design
        if np.linalg.cond(info) > 1e12:
            return offset, np.nan
        delta = np.linalg.solve(info, design.T @ (y - pr))
        beta += delta
        if np.max(abs(delta)) < 1e-8:
            return offset, beta[1]
    return offset, np.nan


def statistics(y, p, d, cal=True):
    m = binary_metrics(y, d, p)
    m["ppv"] = m["tp"] / (m["tp"] + m["fp"]) if m["tp"] + m["fp"] else np.nan
    m["npv"] = m["tn"] / (m["tn"] + m["fn"]) if m["tn"] + m["fn"] else np.nan
    m["prevalence"] = y.mean()
    if cal:
        m["calibration_in_large"], m["calibration_slope"] = calibration(y, p)
    return m


def bootstrap(label, frame, iterations, kind, all_calibration):
    y = frame.observed.to_numpy(bool)
    p = frame.probability.to_numpy()
    d = frame.decision.to_numpy(bool)
    donor = frame.donor.to_numpy()
    donors = np.unique(donor)
    members = {i: np.flatnonzero(donor == i) for i in donors}
    rng = np.random.default_rng(44076)
    observed = statistics(y, p, d)
    draws = []
    for _ in range(iterations):
        if kind == "stratified donor":
            ix = np.concatenate(
                [
                    rng.choice(np.flatnonzero(y == v), np.sum(y == v), replace=True)
                    for v in (False, True)
                ]
            )
        else:
            ix = np.concatenate([members[k] for k in rng.choice(donors, len(donors), replace=True)])
        if np.unique(y[ix]).size == 2:
            draws.append(statistics(y[ix], p[ix], d[ix], all_calibration))
    values = pd.DataFrame(draws)
    output = []
    for name, value in observed.items():
        v = values[name].dropna() if name in values else pd.Series(dtype=float)
        interval = np.quantile(v, [0.025, 0.975]) if len(v) else [np.nan, np.nan]
        output.append(
            dict(
                **label,
                metric=name,
                estimate=value,
                lower=interval[0],
                upper=interval[1],
                valid_draws=len(v),
                attempted=iterations if name in values else 0,
                donors=len(donors),
                samples=len(y),
                positive=int(y.sum()),
                resampling=kind,
            )
        )
    return output


def main(dev, out, external):
    out.mkdir(parents=True, exist_ok=False)
    run = json.loads((dev / "execution.json").read_text())
    for name, sha in run["outputs"].items():
        if file_sha256(dev / name) != sha:
            raise ValueError("Stale development result")
    keys = ["task", "repeat", "fold", "method"]
    pred = pd.read_csv(dev / "predictions.csv", float_precision="round_trip")
    reference = pd.read_csv(dev / "fold_metrics.csv").set_index(keys)
    meta = pd.read_csv(ROOT / "data/metadata/gse44076_samples.csv", dtype=str).set_index(
        "geo_accession"
    )
    bounds = pd.read_csv(dev / "partitions.csv")
    splits = {}
    for b in bounds.itertuples():
        a, t = b.training_ids.split("|"), b.test_ids.split("|")
        if set(meta.loc[a].patient_id) & set(meta.loc[t].patient_id):
            raise ValueError("Donor leakage")
        k = (b.task, b.repeat, b.fold)
        splits.setdefault(k, []).append((a, t))
    for items in splits.values():
        train, test = items[-1]
        valid = []
        for a, t in items[:-1]:
            assert set(a + t) == set(train) and set(t).isdisjoint(test)
            valid.extend(t)
        assert sorted(valid) == sorted(train)
    checked = 0
    for k, group in pred.groupby(keys):
        y, p, d = group.observed, group.probability, group.decision
        assert np.array_equal(p >= group.cutoff, d)
        assert set(group.sample_id) == set(splits[k[:3]][-1][1])
        assert group.sample_id.is_unique
        tn, fp, fn, tp = confusion_matrix(y, d, labels=[False, True]).ravel()
        actual = dict(
            roc_auc=roc_auc_score(y, p),
            pr_auc=average_precision_score(y, p),
            f1_macro=f1_score(y, d, average="macro"),
            balanced_accuracy=balanced_accuracy_score(y, d),
            sensitivity=tp / (tp + fn),
            specificity=tn / (tn + fp),
            brier_score=brier_score_loss(y, p),
            log_loss=log_loss(y, p),
            tp=tp,
            fp=fp,
            fn=fn,
            tn=tn,
        )
        for m, v in actual.items():
            np.testing.assert_allclose(v, reference.loc[k, m], atol=1e-12, rtol=1e-9)
            checked += 1
    pmean = pred.groupby(["task", "method", "sample_id", "observed"], as_index=False).agg(
        probability=("probability", "mean"),
        cutoff=("cutoff", "mean"),
        repeats=("repeat", "nunique"),
    )
    assert pmean.repeats.eq(3).all()
    pmean["decision"] = pmean.probability >= pmean.cutoff
    pmean["donor"] = meta.loc[pmean.sample_id, "patient_id"].to_numpy()
    pmean.drop(columns="donor").to_csv(out / "repeat_mean.csv", index=False)
    rows = []
    for (task, method), part in pmean.groupby(["task", "method"]):
        rows += bootstrap(
            dict(task=task, method=method),
            part,
            1000,
            "stratified donor" if part.donor.is_unique else "donor cluster",
            False,
        )
    pd.DataFrame(rows).to_csv(out / "development_intervals.csv", index=False)
    sel = pd.read_csv(dev / "policies.csv")
    stability = (
        sel.assign(gene=sel.panel.str.split("|"))
        .explode("gene")
        .groupby(["task", "method", "gene"])
        .size()
        .rename("selected_folds")
        .reset_index()
    )
    stability["frequency"] = stability.selected_folds / 15
    stability.to_csv(out / "feature_stability.csv", index=False)
    if external:
        ext = pd.read_csv(external, dtype={"donor": str})
        rows = []
        for method, part in ext.groupby("method"):
            rows += bootstrap(
                dict(task="retrospective_task_c", method=method), part, 2000, "donor cluster", True
            )
        pd.DataFrame(rows).to_csv(out / "transport_intervals.csv", index=False)
    (out / "replay.json").write_text(
        json.dumps(
            dict(
                fold_metrics_checked=checked,
                outer_splits=len(splits),
                inner_splits=len(bounds) - len(splits),
                heldout_predictions=len(pred),
                input_manifest_sha256=file_sha256(dev / "execution.json"),
                outputs={p.name: file_sha256(p) for p in out.glob("*.csv")},
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("development", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--external", type=Path)
    args = ap.parse_args()
    main(args.development, args.output, args.external)
