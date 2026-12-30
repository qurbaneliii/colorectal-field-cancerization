"""Nested grouped discovery on verified single-array GSE44076 statistics."""

import argparse
import json
from itertools import product
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, log_loss
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.svm import LinearSVC

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.frozen_reference.run_comparison import calibration  # noqa: E402
from scripts.verify_phase_ii import binary_metrics  # noqa: E402
from src.data.provenance import file_sha256  # noqa: E402
from src.preprocessing.frozen_quantile import FrozenQuantile  # noqa: E402

META = ROOT / "data/metadata/gse44076_samples.csv"
MAP = ROOT / "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv"
SPLITS = ROOT / "results/phase_iii/frozen_preprocessing/reference_boundaries.csv"
MARKERS = ROOT / "data/reference/mcpcounter_genes_b6eac73e.tsv"
STRESS = ROOT / "results/tables/preanalytical_stress_gene_audit.csv"
PARAMS = list(product((3, 10), (0.1, 1.0), (0.0, 0.5)))
SEED = 44076


def load_pm(cache):
    manifest = json.loads((cache / "index.json").read_text())
    if manifest["contract"]["mapping"] != file_sha256(MAP):
        raise ValueError("Changed manufacturer mapping")
    samples, arrays = [], []
    for row in manifest["inputs"]:
        path = cache / row["file"]
        if file_sha256(path) != row["sha256"]:
            raise ValueError("Invalid cache digest")
        arrays.append(np.fromfile(path, dtype="<f8"))
        samples.append(row["sample_id"])
    probes = pd.Index(manifest["probes"])
    if not probes.is_unique or len(set(samples)) != len(samples):
        raise ValueError("Duplicate sample or probe")
    pm = np.stack(arrays)
    if pm.shape != (len(samples), len(probes) + 4097) or not np.isfinite(pm).all():
        raise ValueError("Invalid cache dimensions or values")
    ranks = pm[:, :-4097]
    mapping = pd.read_csv(MAP, keep_default_na=False).query("mapping_status == 'mapped_unique'")
    index = probes.get_indexer(mapping.probe_id)
    if np.any(index < 0) or mapping.probe_id.duplicated().any():
        raise ValueError("Incomplete mapping")
    # Monotone transforms preserve the middle order statistics. For an even number
    # of probesets transform each middle value before averaging on the log scale.
    groups = mapping.groupby("gene_symbol", sort=True).indices
    low = np.empty((len(samples), len(groups)))
    high = np.empty_like(low)
    for i, positions in enumerate(groups.values()):
        values = np.sort(ranks[:, index[positions]], axis=1)
        low[:, i], high[:, i] = values[:, (len(positions) - 1) // 2], values[:, len(positions) // 2]
    return pd.Index(samples), np.array(list(groups)), low, high, dict(zip(samples, pm[:, -4097:]))


def interp(x, target):
    position = x * (len(target) - 1)
    left = position.astype(int)
    return np.log2(
        target[left]
        + (position - left) * (target[np.minimum(left + 1, len(target) - 1)] - target[left])
    )


def choose_threshold(y, p):
    distinct = np.unique(np.r_[p, 0.5, np.nextafter(p.max(), 1.0)])
    return min(distinct, key=lambda t: (-balanced_accuracy_score(y, p >= t), abs(t - 0.5), t))


def ranking(x, y):
    sd = x.std(axis=0)
    difference = np.abs(x[y].mean(axis=0) - x[~y].mean(axis=0))
    return np.argsort(
        -np.divide(difference, sd, out=np.full_like(sd, -np.inf), where=sd > 0), kind="stable"
    )[: np.count_nonzero(sd)]


def logistic(params):
    _, c, ratio = params
    return make_pipeline(
        StandardScaler(),
        LogisticRegression(
            C=c,
            l1_ratio=ratio,
            solver="saga" if ratio else "lbfgs",
            max_iter=3000,
            class_weight="balanced",
            random_state=SEED,
        ),
    )


def estimate(x, v, y, order, params):
    keep = order[: params[0]]
    model = logistic(params).fit(x[:, keep], y)
    return model.predict_proba(v[:, keep])[:, 1], keep


def partition(train, test, donor, y):
    if (
        len(set(train)) != len(train)
        or len(set(test)) != len(test)
        or set(donor[train]) & set(donor[test])
        or len(set(y[train])) != 2
        or len(set(y[test])) != 2
    ):
        raise ValueError("Invalid grouped two-class partition")


def main(cache, output):
    start = time.monotonic()
    output.mkdir(parents=True, exist_ok=False)
    samples, genes, low, high, grids = load_pm(cache)
    meta = pd.read_csv(META, dtype={"patient_id": str}).set_index("geo_accession").loc[samples]
    donor = meta.patient_id.to_numpy()
    if meta.patient_id.isna().any():
        raise ValueError("Missing donor")
    stress = np.isin(genes, pd.read_csv(STRESS).gene_symbol)
    markers = pd.read_csv(MARKERS, sep="\t")
    cell = [
        np.isin(genes, group["HUGO symbols"]) for _, group in markers.groupby("Cell population")
    ]
    composition = np.any(cell, axis=0)
    bounds = pd.read_csv(SPLITS)
    predictions, policies, partitions, metrics = [], [], [], []
    for row in bounds.itertuples():
        task = row.task
        key = dict(task=task, repeat=row.repeat, fold=row.fold)
        outer_train = samples.get_indexer(row.training_ids.split("|"))
        outer_test = samples.get_indexer(row.test_ids.split("|"))
        y = meta.tissue_class.eq(
            "adjacent_normal" if task.startswith("task_b") else "tumor"
        ).to_numpy()
        if min(outer_train.min(), outer_test.min()) < 0:
            raise ValueError("Missing development array")
        partition(outer_train, outer_test, donor, y)
        splitter = StratifiedGroupKFold(4, shuffle=True, random_state=SEED)
        inner = [
            (outer_train[a], outer_train[b])
            for a, b in splitter.split(outer_train, y[outer_train], donor[outer_train])
        ]
        scored = {}
        for inner_id, (train, test) in enumerate(inner + [(outer_train, outer_test)]):
            partition(train, test, donor, y)
            outer = inner_id == 4
            ref = FrozenQuantile.fit(grids, samples[train], samples[test])
            target = np.asarray(ref.target)
            partitions.append(
                dict(
                    **key,
                    level="outer" if outer else "inner",
                    inner=inner_id,
                    training_ids="|".join(samples[train]),
                    test_ids="|".join(samples[test]),
                    reference_sha256=ref.digest(),
                )
            )
            ids = np.r_[train, test]
            z = (interp(low[ids], target) + interp(high[ids], target)) / 2
            rank = (low[ids] + high[ids]) / 2
            cell_scores = np.column_stack([z[:, mask].mean(axis=1) for mask in cell])
            arms = {"frozen": (z, genes), "rank": (rank, genes)}
            if task.startswith("task_b"):
                cov = np.column_stack([np.ones(len(ids)), cell_scores])
                beta = np.linalg.lstsq(cov[: len(train)], z[: len(train)], rcond=None)[0]
                arms.update(
                    no_stress=(z[:, ~stress], genes[~stress]),
                    no_composition=(z[:, ~composition], genes[~composition]),
                    residualized=(z - cov @ beta, genes),
                )
            for arm, (matrix, names) in arms.items():
                x, v = matrix[: len(train)], matrix[len(train) :]
                order = ranking(x, y[train])
                if not outer:
                    for params in PARAMS:
                        p, _ = estimate(x, v, y[train], order, params)
                        scored.setdefault((arm, params), []).extend(zip(test, p))
                    continue

                def inner_result(params):
                    items = scored[(arm, params)]
                    ids_, p_ = zip(*items)
                    return y[list(ids_)], np.array(p_)

                best = min(PARAMS, key=lambda k: (log_loss(*inner_result(k)), *k))
                cutoff = choose_threshold(*inner_result(best))
                p, keep = estimate(x, v, y[train], order, best)
                policies.append(
                    dict(
                        **key,
                        method=arm,
                        panel="|".join(names[keep]),
                        C=best[1],
                        l1_ratio=best[2],
                        threshold=cutoff,
                        reference_sha256=ref.digest(),
                        inner_loss=log_loss(*inner_result(best)),
                    )
                )

                def record(method, probabilities, threshold):
                    decision = probabilities >= threshold
                    metrics.append(
                        dict(
                            **key,
                            method=method,
                            cutoff=threshold,
                            **binary_metrics(y[test], decision, probabilities),
                            **calibration(y[test], probabilities),
                        )
                    )
                    predictions.extend(
                        dict(
                            **key,
                            method=method,
                            sample_id=samples[i],
                            observed=bool(y[i]),
                            probability=float(s),
                            cutoff=threshold,
                            decision=bool(d),
                        )
                        for i, s, d in zip(test, probabilities, decision)
                    )

                record(arm, p, cutoff)
                if arm == "frozen":
                    record("frozen_default", p, 0.5)
            if outer:
                ns = len(train)
                fixed = (
                    ["CLC", "DYNC1H1", "FOS", "VIP", "SNORA12"]
                    if task.startswith("task_b")
                    else ["FOXQ1", "CEMIP", "ETV4"]
                )
                for name, m in [
                    ("fixed_panel", z[:, pd.Index(genes).get_indexer(fixed)]),
                    ("stress_only", z[:, stress]),
                    ("composition_only", cell_scores),
                ]:
                    model = logistic((0, 1.0, 0.0)).fit(m[:ns], y[train])
                    record(name, model.predict_proba(m[ns:])[:, 1], 0.5)
                record("prevalence", np.full(len(test), y[train].mean()), 0.5)
                metadata = meta[["age", "sex", "location"]].copy()
                metadata["age"] = pd.to_numeric(metadata.age, errors="coerce")
                prep = ColumnTransformer(
                    [
                        (
                            "age",
                            make_pipeline(SimpleImputer(strategy="median"), StandardScaler()),
                            ["age"],
                        ),
                        ("category", OneHotEncoder(handle_unknown="ignore"), ["sex", "location"]),
                    ]
                )
                model = make_pipeline(prep, LogisticRegression(max_iter=1000)).fit(
                    metadata.iloc[train], y[train]
                )
                record("metadata", model.predict_proba(metadata.iloc[test])[:, 1], 0.5)
            # Fixed-budget comparators. Fit their selectors inside each inner split.
            idx = ranking(z[: len(train)], y[train])[:10]
            svm = make_pipeline(StandardScaler(), LinearSVC(C=1.0, random_state=SEED)).fit(
                z[: len(train), idx], y[train]
            )
            margin = svm.decision_function(z[len(train) :, idx])
            if not outer:
                scored.setdefault("svm", []).extend(zip(test, margin))
            else:
                si, sm = zip(*scored["svm"])
                cal = LogisticRegression(C=1.0, random_state=SEED).fit(
                    np.reshape(sm, (-1, 1)), y[list(si)]
                )
                record("group_calibrated_svm", cal.predict_proba(margin[:, None])[:, 1], 0.5)
                forest = RandomForestClassifier(
                    n_estimators=100, min_samples_leaf=2, n_jobs=1, random_state=SEED
                ).fit(z[: len(train), idx], y[train])
                record("forest", forest.predict_proba(z[len(train) :, idx])[:, 1], 0.5)
        print(task, row.repeat, row.fold, "complete", flush=True)
    for name, rows in [
        ("predictions", predictions),
        ("policies", policies),
        ("partitions", partitions),
        ("fold_metrics", metrics),
    ]:
        pd.DataFrame(rows).to_csv(output / (name + ".csv"), index=False)
    payload = dict(
        experiment="DEV-PM-01",
        analysis_commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        python=platform.python_version(),
        seed=SEED,
        elapsed_seconds=time.monotonic() - start,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        inputs={
            p.name: file_sha256(p)
            for p in [
                META,
                MAP,
                SPLITS,
                MARKERS,
                STRESS,
                cache / "index.json",
                ROOT / "renv.lock",
                ROOT / "requirements-lock.txt",
                ROOT / "reports/study_release/SAP.md",
            ]
        },
        outputs={p.name: file_sha256(p) for p in output.glob("*.csv")},
    )
    (output / "execution.json").write_text(json.dumps(payload, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.cache, args.output)
