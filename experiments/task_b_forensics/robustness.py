"""Learning-curve and label-shuffle checks for the native Task B learning procedure."""

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.development_pm.run import SPLITS, choose_threshold  # noqa: E402
from experiments.task_b_forensics.crossfit import SEED, Study, bootstrap_indices  # noqa: E402
from experiments.task_b_forensics.triangulate import seal  # noqa: E402


def predict(study, train, test):
    p, _, _ = study.fit_predict(train, test, "outer", SEED)
    cross = np.zeros(len(study.y))
    for j, (a, b) in enumerate(study.splits(train, 3, SEED)):
        cross[b], _, _ = study.fit_predict(a, b, "threshold", SEED + j)
    threshold = choose_threshold(study.y[train], cross[train])
    study.ledger.clear()
    return p, threshold


def main(cache, out):
    study = Study(cache)
    bounds = pd.read_csv(SPLITS).query("task == 'task_b_field_effect' and repeat == 0")
    assets = np.flatnonzero(study.mask)
    real = study.y.copy()
    learning = []
    rng = np.random.default_rng(SEED)
    for row in bounds.itertuples():
        train, test = [
            study.samples.get_indexer(s.split("|")) for s in (row.training_ids, row.test_ids)
        ]
        cases, controls = [rng.permutation(train[study.y[train] == v]) for v in (True, False)]
        for size in (30, 60, 90, len(train)):
            ncase = round(size * len(cases) / len(train))
            selected = np.r_[cases[:ncase], controls[: size - ncase]]
            p, cutoff = predict(study, selected, test)
            learning.extend(
                dict(
                    size=size if size in (30, 60, 90) else "all",
                    training_count=size,
                    outer_fold=row.fold,
                    sample_id=sample,
                    case=y,
                    score=q,
                    decision=q >= cutoff,
                )
                for sample, y, q in zip(study.samples[test], study.y[test], p)
            )
    curves = []
    for size, part in pd.DataFrame(learning).groupby("size", sort=False):
        y, p = part.case.to_numpy(), part.score.to_numpy()
        values = [roc_auc_score(y[ix], p[ix]) for ix in bootstrap_indices(y)]
        low, high = np.quantile(values, [0.025, 0.975])
        curves.append(
            dict(
                training_donors=size,
                heldout=len(y),
                auc=roc_auc_score(y, p),
                ci_low=low,
                ci_high=high,
                bal_acc=balanced_accuracy_score(y, part.decision),
            )
        )
    null_rng = np.random.default_rng(SEED + 217)
    draws = []
    for draw in range(20):
        study.y = real.copy()
        if draw:
            study.y[assets] = null_rng.permutation(real[assets])
        pp, dd, yy = [], [], []
        for train, test in study.splits(assets, 5, SEED):
            p, cutoff = predict(study, train, test)
            pp.extend(p)
            dd.extend(p >= cutoff)
            yy.extend(study.y[test])
        draws.append(
            dict(
                draw=draw,
                role="permuted" if draw else "observed",
                auc=roc_auc_score(yy, pp),
                bal_acc=balanced_accuracy_score(yy, dd),
            )
        )
    out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(learning).to_csv(out / "learning_predictions.csv", index=False)
    pd.DataFrame(curves).to_csv(out / "learning_curve.csv", index=False)
    pd.DataFrame(draws).to_csv(out / "negative_control.csv", index=False)
    pd.DataFrame(simulate()).to_csv(out / "synthetic_identification.csv", index=False)
    seal(
        out,
        "ROBUST-B-02",
        [cache / "index.json", SPLITS, ROOT / "reports/task_b_forensics/EXPLORATORY_ADDITIONS.md"],
    )
    print(pd.DataFrame(curves).to_string(index=False))
    print(
        "Engineering-null p=",
        (1 + sum(x["auc"] >= draws[0]["auc"] for x in draws[1:])) / len(draws),
    )


def simulate():
    rng = np.random.default_rng(SEED)
    scenarios = [
        ("biology_only", 1, 0, 0, 0.5),
        ("acquisition_only", 0, 1, 0, 0.5),
        ("partial", 1, 1, 0, 0.15),
        ("complete", 1, 1, 0, 0),
        ("interaction", 1, 1, 0.5, 0.15),
    ]
    for label, beta, gamma, interaction, flip in scenarios:
        adjusted = []
        unadjusted = []
        ranks = []
        for _ in range(250):
            y = rng.integers(0, 2, 200)
            a = np.bitwise_xor(y, rng.random(len(y)) < flip).astype(int)
            product = y * a
            x = np.column_stack(
                [np.ones(len(y)), y, a, product] if interaction else [np.ones(len(y)), y, a]
            )
            z = beta * y + gamma * a + interaction * product + rng.normal(size=len(y))
            ranks.append(np.linalg.matrix_rank(x))
            adjusted.append(np.linalg.lstsq(x, z, rcond=None)[0][1])
            unadjusted.append(z[y == 1].mean() - z[y == 0].mean())
        yield dict(
            scenario=label,
            true_biology=beta,
            true_acquisition=gamma,
            true_interaction=interaction,
            acquisition_flip_probability=flip,
            min_design_rank=min(ranks),
            identifiable=min(ranks) == x.shape[1],
            naive_mean_difference=np.mean(unadjusted),
            adjusted_mean_coefficient=np.mean(adjusted) if min(ranks) == x.shape[1] else np.nan,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.cache, args.output)
