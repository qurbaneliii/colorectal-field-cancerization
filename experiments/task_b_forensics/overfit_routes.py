"""Measure training optimism, plate transfer, joint normalisation and panel specificity."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.development_pm import run as dev  # noqa: E402
from experiments.task_b_forensics import crossfit  # noqa: E402
from experiments.task_b_forensics.recheck import recompute  # noqa: E402
from src.data.provenance import file_sha256  # noqa: E402

SEED = crossfit.SEED
STORED = ROOT / "results/NEST-CAL-B-02/predictions.csv"
POLICIES = ROOT / "results/DEV-PM-01/policies.csv"
PLATES = ROOT / "results/CEL-HEADER-03/array_processing.csv"
FIELD = ROOT / "results/tables/table_4_high_confidence_field_signature.csv"
PLAN = ROOT / "reports/task_b_forensics/OVERFIT_AND_ROUTE_PLAN.md"
TOLERANCE = 1e-6
DRAWS = 200
KEYS = ["roc_auc", "balanced_accuracy", "log_loss", "brier"]


def expression(study, ids, reference):
    """Gene matrix for `ids` given a quantile target, or within-sample ranks when it is None."""
    if reference is None:
        return (study.low[ids] + study.high[ids]) / 2
    return (dev.interp(study.low[ids], reference) + dev.interp(study.high[ids], reference)) / 2


def reference(study, ids):
    return np.mean([study.grids[study.samples[i]] for i in ids], axis=0)


def performance(y, p):
    result = recompute(y, p, p >= 0.5)
    return {k: result[k] for k in KEYS}


def composition_residuals(train, test):
    """Regress every gene on ten cell-marker means using training donors only."""
    markers = pd.read_csv(dev.MARKERS, sep="\t")
    cell = [np.isin(STUDY.genes, g["HUGO symbols"]) for _, g in markers.groupby("Cell population")]
    ids = np.r_[train, test]
    z = expression(STUDY, ids, reference(STUDY, train))
    cov = np.column_stack([np.ones(len(ids)), *[z[:, m].mean(axis=1) for m in cell]])
    beta = np.linalg.lstsq(cov[: len(train)], z[: len(train)], rcond=None)[0]
    z = z - cov @ beta
    return z[: len(train)], z[len(train):]


def fold_job(item):
    repeat, fold, train, test, policy = item
    y, out = STUDY.y, dict(gap=[], native=[], routes=[])
    native, _, params = STUDY.fit_predict(train, test, "gap", SEED + fold)
    x, v = STUDY.features(train, test, "gap/train")
    order = dev.ranking(x, y[train])
    both, _ = crossfit.score(x, np.vstack([x, v]), y[train], order, params)
    if not np.allclose(both[len(train):], native, rtol=0, atol=1e-12):
        raise ValueError("Training scores come from a different fitted model")
    out["native"] = [(STUDY.samples[i], repeat, fold, p) for i, p in zip(test, native)]
    key = dict(repeat=repeat, fold=fold)
    out["gap"] += [dict(key, policy="native", side=s, donors=len(i), **performance(y[i], p))
                   for s, i, p in [("training", train, both[: len(train)]), ("heldout", test, native)]]

    rx, rv = composition_residuals(train, test)
    # The stored policy names its genes in rank order, so its size gives the tuned panel size.
    chosen = (len(policy["panel"].split("|")), policy["C"], policy["l1_ratio"])
    p, _ = dev.estimate(rx, np.vstack([rx, rv]), y[train], dev.ranking(rx, y[train]), chosen)
    out["residual_check"] = [(STUDY.samples[i], repeat, fold, q) for i, q in zip(test, p[len(train):])]
    out["gap"] += [dict(key, policy="composition_residualized", side=s, donors=len(i),
                        **performance(y[i], q))
                   for s, i, q in [("training", train, p[: len(train)]), ("heldout", test, p[len(train):])]]

    task_b = np.flatnonzero(STUDY.mask)
    for name, source in [("training_donors", train), ("all_148_task_b", task_b),
                         ("all_246_arrays", np.arange(len(y))), ("within_sample_ranks", None)]:
        target = None if source is None else reference(STUDY, source)
        a, b = expression(STUDY, train, target), expression(STUDY, test, target)
        q, _ = crossfit.score(a, b, y[train], dev.ranking(a, y[train]), params)
        out["routes"] += [dict(key, route=name, sample_id=STUDY.samples[i], observed=bool(y[i]), score=s)
                          for i, s in zip(test, q)]
    return out


def panel_job(item):
    pool, draw, names = item
    y, scores = STUDY.y, np.full(len(STUDY.y), np.nan)
    aucs = []
    for train, test, x, v in FOLDS:
        at = [POSITION[n] for n in names]
        p, _ = crossfit.score(x[:, at], v[:, at], y[train], np.arange(5), (5, 1.0, 0.0))
        scores[test] = p
        aucs.append(roc_auc_score(y[test], p))
    return dict(pool=pool, draw=draw, genes="|".join(names), mean_fold_auc=float(np.mean(aucs)),
                pooled_auc=roc_auc_score(y[STUDY.mask], scores[STUDY.mask]))


def outer_folds():
    bounds = pd.read_csv(crossfit.SPLITS).query("task == 'task_b_field_effect'")
    for row in bounds.itertuples():
        train, test = (STUDY.samples.get_indexer(t.split("|"))
                       for t in (row.training_ids, row.test_ids))
        dev.partition(train, test, STUDY.donor, STUDY.y)
        yield row.repeat, row.fold, train, test


def largest_difference(rows, stored, column):
    frame = pd.DataFrame(rows, columns=["sample_id", "repeat", "fold", "new"])
    joined = frame.merge(stored, on=["sample_id", "repeat", "fold"], validate="one_to_one")
    if len(joined) != len(frame):
        raise ValueError("Stored predictions do not cover the refit")
    return float((joined.new - joined[column]).abs().max())


def run(cache, out):
    global STUDY, FOLDS, POSITION
    STUDY = crossfit.Study(cache)
    y, mask = STUDY.y, STUDY.mask
    folds = list(outer_folds())
    policies = pd.read_csv(POLICIES).query(
        "task == 'task_b_field_effect' and method == 'residualized'").set_index(["repeat", "fold"])
    with ProcessPoolExecutor(4) as pool:
        parts = list(pool.map(fold_job, [(*f, policies.loc[f[:2]].to_dict()) for f in folds]))
    stored = pd.read_csv(STORED).query("method == 'native_0.5'")
    drift = largest_difference([r for p in parts for r in p["native"]], stored, "score")
    print("largest difference from stored native probabilities", drift)
    if drift > TOLERANCE:
        raise ValueError("Reproduction gate failed")
    residual = pd.read_csv(ROOT / "results/DEV-PM-01/predictions.csv").query(
        "task == 'task_b_field_effect' and method == 'residualized'")
    residual_drift = largest_difference(
        [r for p in parts for r in p["residual_check"]], residual, "probability")
    print("largest difference from stored residualized probabilities", residual_drift)

    gap = pd.DataFrame([r for p in parts for r in p["gap"]])
    wide = gap.pivot_table(index=["policy", "repeat", "fold"], columns="side", values=KEYS)
    summary = []
    for policy, part in wide.groupby(level="policy"):
        row = dict(policy=policy)
        for k in KEYS:
            row[f"training_{k}"] = part[k].training.mean()
            row[f"heldout_{k}"] = part[k].heldout.mean()
        row["auc_drop"] = row["training_roc_auc"] - row["heldout_roc_auc"]
        row["balanced_accuracy_drop"] = (row["training_balanced_accuracy"]
                                         - row["heldout_balanced_accuracy"])
        row["material_overfitting"] = bool(
            row["auc_drop"] > 0.02 or row["balanced_accuracy_drop"] > 0.05)
        row["training_at_ceiling"] = bool(row["training_roc_auc"] >= 1 - 1e-12)
        summary.append(row)

    routes = pd.DataFrame([r for p in parts for r in p["routes"]])
    grid = routes.pivot(index=["repeat", "fold", "sample_id", "observed"], columns="route",
                        values="score")
    route_rows = []
    for name in grid:
        folds_ = [performance(g.index.get_level_values("observed").to_numpy(), g[name].to_numpy())
                  for _, g in grid.groupby(level=["repeat", "fold"])]
        route_rows.append(dict(
            route=name, **pd.DataFrame(folds_).mean().add_prefix("mean_fold_"),
            largest_probability_change=(grid[name] - grid.training_donors).abs().max(),
            changed_calls=int(((grid[name] >= 0.5) != (grid.training_donors >= 0.5)).sum()),
            donor_predictions=len(grid)))

    plate = pd.read_csv(PLATES, dtype=str).set_index("geo_accession").plate_barcode
    plate = plate.loc[STUDY.samples].to_numpy()
    held = []
    for name in np.unique(plate):
        test = np.flatnonzero(mask & (plate == name))
        train = np.flatnonzero(mask & (plate != name))
        dev.partition(train, test, STUDY.donor, y)
        p, genes, params = STUDY.fit_predict(train, test, "plate", SEED)
        held.append(dict(heldout_plate=name, controls=int((~y[test]).sum()), cases=int(y[test].sum()),
                         genes="|".join(genes), C=params[1], l1_ratio=params[2],
                         **performance(y[test], p)))

    drop = np.isin(STUDY.genes, pd.read_csv(dev.STRESS).gene_symbol)
    drop |= np.isin(STUDY.genes, pd.read_csv(dev.MARKERS, sep="\t")["HUGO symbols"])
    drop |= np.isin(STUDY.genes, pd.read_csv(FIELD).gene_symbol)
    rng = np.random.default_rng(SEED)
    jobs = [(pool, d, rng.choice(genes, 5, replace=False).tolist())
            for pool, genes in [("all_genes", STUDY.genes), ("outside_known_lists", STUDY.genes[~drop])]
            for d in range(DRAWS)]
    used = np.unique([g for j in jobs for g in j[2]])
    POSITION = {g: i for i, g in enumerate(used)}
    at = pd.Index(STUDY.genes).get_indexer(used)
    FOLDS = []
    for repeat, _, train, test in folds:
        if repeat == 0:
            target = reference(STUDY, train)
            FOLDS.append((train, test, expression(STUDY, train, target)[:, at],
                          expression(STUDY, test, target)[:, at]))
    with ProcessPoolExecutor(4) as pool:
        panels = pd.DataFrame(pool.map(panel_job, jobs, chunksize=10))
    panel_summary = panels.groupby("pool").mean_fold_auc.describe(
        percentiles=[0.05, 0.25, 0.5, 0.75, 0.95]).reset_index()
    panel_summary["share_at_least_0.90"] = panels.groupby("pool").mean_fold_auc.apply(
        lambda s: (s >= 0.9).mean()).to_numpy()
    panel_summary["genes_in_pool"] = [len(STUDY.genes), int((~drop).sum())]

    ids = np.flatnonzero(mask)
    z = expression(STUDY, ids, reference(STUDY, ids))
    case, n1, n0 = y[ids], int(y[ids].sum()), int((~y[ids]).sum())
    auc = (rankdata(z, axis=0)[case].sum(axis=0) - n1 * (n1 + 1) / 2) / (n1 * n0)
    extent = np.maximum(auc, 1 - auc)
    univariate = pd.DataFrame([dict(threshold=t, genes=int((extent >= t).sum()), tested=len(extent),
                                    genes_outside_known_lists=int((extent[~drop] >= t).sum()))
                               for t in (0.9, 0.95, 0.99)])

    out.mkdir(parents=True, exist_ok=False)
    for name, frame in dict(
        fold_gap=gap, gap_summary=pd.DataFrame(summary), route_comparison=pd.DataFrame(route_rows),
        plate_heldout=pd.DataFrame(held), random_panels=panels, random_panel_summary=panel_summary,
        univariate_extent=univariate).items():
        frame.to_csv(out / f"{name}.csv", index=False)
        if len(frame) < 20:
            print(f"\n{name}\n{frame.T.to_string()}")
    sources = [crossfit.META, crossfit.SPLITS, dev.MARKERS, dev.STRESS, STORED, POLICIES, PLATES, FIELD,
               PLAN, ROOT / "results/DEV-PM-01/predictions.csv"]
    manifest = dict(
        experiment="TASK-B-GAP-03",
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, cwd=ROOT).strip(),
        script_sha256=file_sha256(Path(__file__)), seed=SEED, pm_index_sha256=file_sha256(
            cache / "index.json"),
        largest_native_probability_difference=drift, reproduction_tolerance=TOLERANCE,
        largest_residualized_probability_difference=residual_drift,
        input_sha256={str(Path(p).relative_to(ROOT)): file_sha256(p) for p in sources},
        output_sha256={p.name: file_sha256(p) for p in sorted(out.glob("*.csv"))})
    (out / "run.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.cache, args.out)
