"""Keep every metric file of the expiring hosted bundles and recheck Tasks A and C.

Files are stored whole, so each one can be compared with the digest sealed by its original run.
"""

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.task_b_forensics.recheck import recompute  # noqa: E402
from experiments.task_b_forensics.recover_hosted import BUNDLES, METRICS  # noqa: E402
from src.data.provenance import file_sha256  # noqa: E402

A, C = "task_a_three_class", "task_c_tumor_vs_adjacent"
CLASSES = ["adjacent_normal", "healthy", "tumor"]
BINARY = {"roc_auc": "roc_auc", "pr_auc": "average_precision", "sensitivity": "sensitivity",
          "specificity": "specificity", "balanced_accuracy": "balanced_accuracy",
          "f1_macro": "macro_f1", "brier_score": "brier", "log_loss": "log_loss"}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def load(archive):
    number = next((k for k, v in BUNDLES.items() if v == file_sha256(archive)), None)
    if number is None:
        raise ValueError("Unknown or altered hosted bundle")
    with zipfile.ZipFile(archive) as bundle:
        manifest = bundle.read("generated-output-manifest.json")
        files = {Path(n).stem: bundle.read(n) for n in sorted(bundle.namelist())
                 if n.startswith(METRICS) and n.endswith(".csv")}
    sealed = {r["path"]: r["sha256"] for r in json.loads(manifest)["artifacts"]}
    for name, data in files.items():
        if sha(data) != sealed[f"{METRICS}{name}.csv"]:
            raise ValueError(f"Hosted file differs from its manifest: {name}")
    return number, manifest, files


def multiclass(truth, call, probability):
    """Three-class metrics written without the project's metric code."""
    y = np.array([CLASSES.index(t) for t in truth])
    d = np.array([CLASSES.index(c) for c in call])
    # Float32 outputs miss a sum of one by up to 1e-7. The metric definition rescales each row.
    p = np.asarray(probability, float)
    p = p / p.sum(axis=1, keepdims=True)
    f1, recall, auc = [], [], []
    for k in range(3):
        t, c = y == k, d == k
        f1.append(2 * (t & c).sum() / (t.sum() + c.sum()))
        recall.append((t & c).sum() / t.sum())
        n = t.sum()
        auc.append((rankdata(p[:, k])[t].sum() - n * (n + 1) / 2) / (n * (~t).sum()))
    eps = np.finfo(float).eps
    chosen = np.clip(p[np.arange(len(y)), y], eps, 1 - eps)
    return dict(f1_macro=np.mean(f1), balanced_accuracy=np.mean(recall),
                roc_auc_ovr_macro=np.mean(auc), log_loss=-np.log(chosen).mean(),
                brier_score_multiclass=((p - np.eye(3)[y]) ** 2).sum(axis=1).mean())


def tumour_metrics(part, column, other, case):
    score = part[column] / (part[column] + part[other])
    found = recompute(part.y_true.eq(case), score, part.y_pred.eq(case))
    return {theirs: found[mine] for theirs, mine in BINARY.items()}


def reconcile(tables):
    """Compare recomputed metrics with the hosted tables, and those with the tracked ones.

    The tracked tables come from an earlier run, so their distance is reported but not judged.
    """
    rows = []

    def add(source, task, key, found, stored, tracked):
        for metric, value in found.items():
            rows.append(dict(source=source, task=task, key="/".join(map(str, key)), metric=metric,
                             recomputed=value, stored=float(stored[metric]),
                             difference=abs(value - float(stored[metric])),
                             tracked_difference=abs(value - float(tracked[metric]))))

    for source, predictions, keys in [
            ("nested_cv_metrics", "nested_cv_predictions", ["task", "model", "repeat", "outer_fold"]),
            ("compact_panel_fold_metrics", "compact_panel_predictions",
             ["task", "repeat", "outer_fold", "panel_size"])]:
        frame = tables[predictions].astype({k: str for k in keys})
        saved, tracked = (
            t.astype({k: str for k in keys}).query("task in [@A, @C]").set_index(keys)
            for t in (tables[source], pd.read_csv(ROOT / f"{METRICS}{source}.csv")))
        groups = dict(iter(frame[frame.task.isin([A, C])].groupby(keys)))
        if set(groups) != set(saved.index) or not saved.index.is_unique:
            raise ValueError(f"Predictions and tracked metrics cover different fits: {source}")
        for key, part in groups.items():
            found = (multiclass(part.y_true, part.y_pred, part[[f"probability_{c}" for c in CLASSES]])
                     if key[0] == A else tumour_metrics(part, "probability_tumor", "probability_adjacent_normal", "tumor"))
            add(source, key[0], key[1:], found, saved.loc[key], tracked.loc[key])

    keys = ["representation", "evaluation_set", "threshold_policy"]
    saved = tables["external_validation_metrics"].set_index(keys)
    tracked = pd.read_csv(ROOT / f"{METRICS}external_validation_metrics.csv").set_index(keys)
    groups = dict(iter(tables["external_validation_predictions"].groupby(keys)))
    if set(groups) != set(saved.index):
        raise ValueError("External predictions and tracked metrics cover different policies")
    for key, part in groups.items():
        add("external_validation_metrics", "task_c_external_gse41258", key,
            tumour_metrics(part, "probability_primary_tumor", "probability_normal_colon",
                           "primary_tumor"), saved.loc[key],
            tracked.loc[key])
    return pd.DataFrame(rows)


def check_folds(folds, predictions):
    """Every fold must have disjoint patients and score exactly its declared test specimens."""
    checked = 0
    for (task, repeat, fold), part in folds.groupby(["task", "repeat", "outer_fold"]):
        train, test = part[part.split.eq("train")], part[part.split.eq("test")]
        if set(train.patient_id) & set(test.patient_id):
            raise ValueError(f"Patient in both partitions: {task} {repeat} {fold}")
        held = predictions[predictions.task.eq(task) & predictions.repeat.astype(str).eq(str(repeat))
                           & predictions.outer_fold.astype(str).eq(str(fold))]
        if set(held.sample_id) != set(test.sample_id):
            raise ValueError(f"Scored specimens differ from the test fold: {task} {repeat} {fold}")
        checked += 1
    return checked


def run(archives, out):
    loaded = [load(path) for path in archives]
    files = loaded[0][2]
    if any(other[2] != files for other in loaded[1:]):
        raise ValueError("The hosted bundles disagree")
    tables = {n: pd.read_csv(io.BytesIO(files[n]), low_memory=False) for n in files}
    folds = check_folds(tables["fold_assignments"], tables["nested_panel_outer_predictions"])
    result = reconcile(tables)
    summary = result.groupby(["source", "task"], as_index=False).agg(
        comparisons=("difference", "size"), largest_difference=("difference", "max"),
        largest_difference_from_tracked=("tracked_difference", "max"))
    summary["failures"] = result.groupby(["source", "task"]).difference.apply(
        lambda d: int((~(d <= 1e-9)).sum())).to_numpy()

    out.mkdir(parents=True, exist_ok=False)
    for name in files:
        (out / f"{name}.csv.gz").write_bytes(gzip.compress(files[name], 9, mtime=0))
    for number, manifest, _ in loaded:
        (out / f"generated-output-manifest-{number}.json.gz").write_bytes(
            gzip.compress(manifest, 9, mtime=0))
    result.to_csv(out / "metric_reconciliation.csv", index=False)
    summary.to_csv(out / "reconciliation_summary.csv", index=False)
    record = dict(
        experiment="HOSTED-METRICS-03",
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, cwd=ROOT).strip(),
        script_sha256=file_sha256(Path(__file__)),
        bundles={n: dict(zip_sha256=BUNDLES[n], analysis_commit=json.loads(m)["analysis_commit"])
                 for n, m, _ in loaded},
        original_sha256={f"{METRICS}{n}.csv": sha(files[n]) for n in files},
        folds_with_disjoint_patients=folds,
        output_sha256={p.name: file_sha256(p) for p in sorted(out.iterdir())})
    (out / "run.json").write_text(json.dumps(record, indent=2) + "\n")
    print(folds, "folds checked")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.archives, args.out)
