"""Tune and calibrate Task B using nested donor holdouts at every supervised step."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.special import logit
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import log_loss, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.development_pm.run import (  # noqa: E402
    META,
    SPLITS,
    choose_threshold,
    interp,
    load_pm,
    partition,
    ranking,
)
from experiments.task_b_forensics.replay import metrics  # noqa: E402
from src.data.provenance import file_sha256  # noqa: E402
from src.preprocessing.frozen_quantile import FrozenQuantile  # noqa: E402

SEED = 44076
CANDIDATES = [
    (5, 0.1, 0.0),
    (5, 1.0, 0.0),
    (5, 0.1, 1.0),
    (15, 0.1, 0.0),
    (15, 1.0, 0.0),
    (15, 0.1, 1.0),
]
QC = ROOT / "results/tables/GSE44076_raw_cel_qc_diagnostics.csv"
PLAN = ROOT / "reports/task_b_forensics/STATISTICAL_ANALYSIS_PLAN.md"


def training_reference(grids, samples, y, donor, train, test):
    if (
        len(set(train)) != len(train)
        or len(set(test)) != len(test)
        or set(donor[train]) & set(donor[test])
        or len(set(y[train])) != 2
    ):
        raise ValueError("Invalid grouped training boundary")
    return FrozenQuantile.fit(grids, samples[train], samples[test])


class Study:
    def __init__(self, cache, y=None):
        self.samples, self.genes, self.low, self.high, self.grids = load_pm(cache)
        meta = pd.read_csv(META, dtype={"donor_or_patient_group": str}).set_index("geo_accession")
        self.donor = meta.loc[self.samples, "donor_or_patient_group"].to_numpy()
        self.mask = meta.loc[self.samples, "tissue_class"].ne("tumor").to_numpy()
        self.y = (
            meta.loc[self.samples, "tissue_class"].eq("adjacent_normal").to_numpy()
            if y is None
            else np.asarray(y, dtype=bool)
        )
        self.ledger = []

    def splits(self, eligible, folds, seed):
        splitter = StratifiedGroupKFold(folds, shuffle=True, random_state=seed)
        for left, right in splitter.split(eligible, self.y[eligible], self.donor[eligible]):
            yield eligible[left], eligible[right]

    def features(self, train, test, stage):
        ref = training_reference(self.grids, self.samples, self.y, self.donor, train, test)
        target = np.asarray(ref.target)
        x = (interp(self.low[train], target) + interp(self.high[train], target)) / 2
        v = (interp(self.low[test], target) + interp(self.high[test], target)) / 2
        self.ledger.append(
            dict(
                stage=stage,
                training="|".join(self.samples[train]),
                heldout="|".join(self.samples[test]),
                reference_sha256=ref.digest(),
            )
        )
        return x, v

    def select(self, pool, stage, seed):
        losses = [[] for _ in CANDIDATES]
        for train, test in self.splits(pool, 3, seed):
            x, v = self.features(train, test, stage)
            ranked = ranking(x, self.y[train])
            for k, params in enumerate(CANDIDATES):
                p, _ = score(x, v, self.y[train], ranked, params)
                losses[k] += [log_loss(self.y[test], p, labels=[False, True], normalize=False)]
        return CANDIDATES[int(np.argmin(np.sum(losses, axis=1)))]

    def fit_predict(self, train, test, stage, seed):
        params = self.select(train, stage + "/tuning", seed)
        x, v = self.features(train, test, stage + "/fit")
        p, indices = score(x, v, self.y[train], ranking(x, self.y[train]), params)
        return p, self.genes[indices], params


def score(x, v, y, order, params):
    size, c, ratio = params
    keep = order[:size]
    if len(keep) != size:
        raise ValueError("Insufficient variable genes for the declared panel")
    model = make_pipeline(
        StandardScaler(),
        LogisticRegression(
            solver="liblinear",
            class_weight="balanced",
            C=c,
            l1_ratio=ratio,
            random_state=SEED,
            max_iter=2000,
        ),
    )
    model.fit(x[:, keep], y)
    if list(model.classes_) != [False, True]:
        raise ValueError("Unexpected classifier class order")
    return model.predict_proba(v[:, keep])[:, 1], keep


def platt_score(calibrator, probability):
    logits = logit(np.clip(probability, 1e-8, 1 - 1e-8))
    return calibrator.predict_proba(logits[:, None])[:, 1]


def run(cache, out):
    study = Study(cache)
    qc_cols = ["sample_median", "sample_iqr", "median_robust_z", "iqr_robust_z"]
    # The last two archived summaries used the complete cohort; exclude them from fitting.
    qc = pd.read_csv(QC).set_index("geo_accession").loc[study.samples, qc_cols[:2]].to_numpy()
    if not np.isfinite(qc).all():
        raise ValueError("Incomplete intensity-only QC summaries")
    bounds = pd.read_csv(SPLITS).query("task == 'task_b_field_effect'")
    predictions, models = [], []
    for row in bounds.itertuples():
        start = len(study.ledger)
        train, test = [
            study.samples.get_indexer(x.split("|")) for x in (row.training_ids, row.test_ids)
        ]
        if min(train.min(), test.min()) < 0:
            raise ValueError("Archive split includes unknown sample")
        partition(train, test, study.donor, study.y)
        if set(train) | set(test) != set(np.flatnonzero(study.mask)):
            raise ValueError("Split does not cover the declared Task B population")
        cross = np.full(len(study.y), np.nan)
        for j, (inner, calibration) in enumerate(study.splits(train, 3, SEED + row.fold)):
            cross[calibration], _, _ = study.fit_predict(
                inner,
                calibration,
                f"calibration-{j}",
                SEED + j,
            )
        if not np.isfinite(cross[train]).all() or np.isfinite(cross[test]).any():
            raise ValueError("Cross-fitting does not match outer training membership")
        offset_inputs = logit(np.clip(cross[train], 1e-8, 1 - 1e-8))
        calibrator = LogisticRegression(C=1.0).fit(offset_inputs[:, None], study.y[train])
        threshold = choose_threshold(study.y[train], cross[train])
        native, genes, params = study.fit_predict(train, test, "outer", SEED + row.fold)
        cal = platt_score(calibrator, native)
        technical = make_pipeline(
            StandardScaler(), LogisticRegression(C=0.1, class_weight="balanced")
        )
        technical.fit(qc[train], study.y[train])
        probs = {
            "native_0.5": (native, 0.5),
            "native_crossfit_threshold": (native, threshold),
            "crossfit_platt_0.5": (cal, 0.5),
            "cohort_rma_qc_only_0.5": (technical.predict_proba(qc[test])[:, 1], 0.5),
        }
        for method, (p, cutoff) in probs.items():
            predictions.extend(
                dict(
                    method=method,
                    repeat=row.repeat,
                    fold=row.fold,
                    sample_id=s,
                    donor=d,
                    observed=bool(y),
                    score=float(q),
                    cutoff=float(cutoff),
                    decision=bool(q >= cutoff),
                )
                for s, d, y, q in zip(study.samples[test], study.donor[test], study.y[test], p)
            )
        for entry in study.ledger[start:]:
            entry.update(repeat=row.repeat, fold=row.fold)
        models.append(
            dict(
                repeat=row.repeat,
                fold=row.fold,
                n_features=params[0],
                C=params[1],
                l1_ratio=params[2],
                genes="|".join(genes),
                platt_slope=calibrator.coef_[0, 0],
                platt_offset=calibrator.intercept_[0],
                native_cutoff=threshold,
                calibration_donors=len(train),
            )
        )
    data = pd.DataFrame(predictions)
    pooled = data.groupby(["method", "sample_id", "donor", "observed"], as_index=False).agg(
        score=("score", "mean"), cutoff=("cutoff", "mean"), repeats=("repeat", "nunique")
    )
    if not pooled.repeats.eq(3).all() or not pooled.groupby("method").donor.nunique().eq(148).all():
        raise ValueError("Incomplete repeat-mean Task B predictions")
    pooled["decision"] = pooled.score >= pooled.cutoff
    fold_metrics = []
    for (method, repeat, fold), part in data.groupby(["method", "repeat", "fold"]):
        fold_metrics.append(
            dict(
                method=method,
                repeat=repeat,
                fold=fold,
                **metrics(part.observed, part.score, part.decision),
            )
        )
    summary, uncertainty = [], []
    for method, part in pooled.groupby("method"):
        y, p, d = part.observed.to_numpy(), part.score.to_numpy(), part.decision.to_numpy()
        row = metrics(y, p, d)
        summary.append(dict(method=method, **row))
        for metric, limits in intervals(y, p, d).items():
            uncertainty.append(
                dict(
                    method=method,
                    metric=metric,
                    lower=limits[0],
                    upper=limits[1],
                    resampling="stratified donors; conditional",
                    draws=2000,
                )
            )
    wide = pooled.pivot(index="sample_id", columns="method", values="score")
    y = (
        pooled.query("method=='native_0.5'")
        .set_index("sample_id")
        .loc[wide.index]
        .observed.to_numpy()
    )
    p, q = wide["native_0.5"].to_numpy(), wide["crossfit_platt_0.5"].to_numpy()
    paired = []
    for name, loss in [
        ("brier", (q - y) ** 2 - (p - y) ** 2),
        ("log_loss", -np.log(np.where(y, q, 1 - q)) + np.log(np.where(y, p, 1 - p))),
    ]:
        draw = [loss[ix].mean() for ix in bootstrap_indices(y)]
        lo, hi = np.quantile(draw, [0.025, 0.975])
        paired.append(
            dict(metric=name, contrast="Platt minus native", change=loss.mean(), lower=lo, upper=hi)
        )
    out.mkdir(parents=True, exist_ok=False)
    for name, item in [
        ("predictions", data),
        ("donor_means", pooled),
        ("models", models),
        ("fit_boundaries", study.ledger),
        ("summary", summary),
        ("fold_metrics", fold_metrics),
        ("conditional_intervals", uncertainty),
        ("paired_calibration", paired),
    ]:
        pd.DataFrame(item).to_csv(out / f"{name}.csv", index=False)
    manifest = dict(
        experiment="NEST-CAL-B-02",
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        seed=SEED,
        input_sha256={
            p.name: file_sha256(p) for p in [META, SPLITS, PLAN, QC, cache / "index.json"]
        },
        output_sha256={p.name: file_sha256(p) for p in sorted(out.glob("*.csv"))},
        probability_rank_correlation=float(spearmanr(p, q).statistic),
        threads=os.environ.get("OPENBLAS_NUM_THREADS"),
    )
    (out / "run.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(
        pd.DataFrame(summary)[
            ["method", "roc_auc", "average_precision", "balanced_accuracy", "brier", "log_loss"]
        ].to_string(index=False)
    )


def bootstrap_indices(y):
    strata = [np.flatnonzero(y == v) for v in (False, True)]
    rng = np.random.default_rng(SEED)
    for _ in range(2000):
        yield np.concatenate([rng.choice(s, size=len(s), replace=True) for s in strata])


def intervals(y, p, d):
    draws = []
    for ix in bootstrap_indices(y):
        draws.append(
            [
                roc_auc_score(y[ix], p[ix]),
                np.mean((y[ix] - p[ix]) ** 2),
                np.mean(d[ix] == y[ix]),
                log_loss(y[ix], p[ix]),
            ]
        )
    return dict(
        zip(
            ["roc_auc", "brier", "accuracy", "log_loss"],
            np.quantile(draws, [0.025, 0.975], axis=0).T,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.cache, args.out)
