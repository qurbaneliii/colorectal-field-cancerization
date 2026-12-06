"""Reconcile the archived Task B figure with its exact grouped prediction input."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize
from scipy.special import expit, logit
from sklearn.calibration import calibration_curve
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    confusion_matrix,
    f1_score,
    log_loss,
    matthews_corrcoef,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
)

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src.data.provenance import artifact_sha256, file_sha256  # noqa: E402

TASK = "task_b_field_effect"
FIGURE = "task_b_roc_pr_calibration"
POS = "adjacent_normal"
NEG = "healthy"


def metrics(y, p, positive):
    y, p, positive = (
        np.asarray(y, dtype=bool),
        np.asarray(p, dtype=float),
        np.asarray(positive, dtype=bool),
    )
    tn, fp, fn, tp = confusion_matrix(y, positive, labels=[False, True]).ravel()
    precision, recall, _ = precision_recall_curve(y, p)
    z = logit(np.clip(p, 1e-12, 1 - 1e-12))
    offset = brentq(lambda b: np.mean(expit(z + b)) - np.mean(y), -100, 100)
    separated = z[y].min() >= z[~y].max() or z[~y].min() >= z[y].max()
    intercept, slope = None, None
    status = "separated" if separated else "constant score"
    if not separated and np.ptp(z) > 1e-10:
        design = np.column_stack([np.ones(len(z)), z])
        fit = minimize(
            lambda b: np.sum(np.logaddexp(0, design @ b) - y * (design @ b)),
            np.zeros(2),
            jac=lambda b: design.T @ (expit(design @ b) - y),
        )
        weight = expit(design @ fit.x) * expit(-design @ fit.x)
        info = design.T @ (weight[:, None] * design)
        status = "nonconverged or ill-conditioned"
        if fit.success and np.linalg.cond(info) < 1e8:
            intercept, slope = map(float, fit.x)
            status = "estimated"
    return dict(
        n=len(y),
        case_count=int(y.sum()),
        roc_auc=roc_auc_score(y, p),
        average_precision=average_precision_score(y, p),
        trapezoidal_pr_auc=float(-np.trapezoid(precision, recall)),
        balanced_accuracy=balanced_accuracy_score(y, positive),
        macro_f1=f1_score(y, positive, average="macro"),
        mcc=matthews_corrcoef(y, positive),
        sensitivity=float(tp / (tp + fn)),
        specificity=float(tn / (tn + fp)),
        tn=int(tn),
        fp=int(fp),
        fn=int(fn),
        tp=int(tp),
        brier=brier_score_loss(y, p),
        log_loss=log_loss(y, p),
        calibration_in_large=offset,
        calibration_intercept=intercept,
        calibration_slope=slope,
        calibration_status=status,
    )


def audit(bundle, evidence_root, out):
    manifest = json.loads((bundle / "generated-output-manifest.json").read_text())
    entries = {row["path"]: row["sha256"] for row in manifest["artifacts"]}
    figure_path = "results/figures/internal_validation_figure_data.json"
    assignment_path = "results/metrics/fold_assignments.csv"
    for path in [figure_path, assignment_path]:
        if file_sha256(bundle / path) != entries[path]:
            raise ValueError(f"Hosted file digest mismatch: {path}")
    evidence = json.loads((bundle / figure_path).read_text())[FIGURE]
    source = evidence["source"]
    if (
        file_sha256(bundle / source) != entries[source]
        or artifact_sha256(bundle / source) != evidence["source_sha256"]
    ):
        raise ValueError("Stale figure or incorrect prediction source")
    frame = (
        pd.read_csv(bundle / source, dtype={"sample_id": str, "patient_id": str})
        .query("task == @TASK")
        .copy()
    )
    sample_path = evidence_root / "data/metadata/gse44076_samples.csv"
    meta = (
        pd.read_csv(sample_path, dtype={"donor_or_patient_group": str})
        .query("tissue_class in [@NEG, @POS]")
        .set_index("geo_accession", verify_integrity=True)
    )
    keys = ["repeat", "outer_fold"]
    assignments = pd.read_csv(bundle / assignment_path, dtype={"patient_id": str}).query(
        "task == @TASK"
    )
    p = frame["probability_adjacent_normal"]
    n = frame["probability_healthy"]
    if (
        len(meta) != 148
        or not meta.donor_or_patient_group.is_unique
        or len(frame) != 444
        or frame.duplicated(["repeat", "sample_id"]).any()
        or not set(frame.y_true).issubset({POS, NEG})
        or not (np.isfinite(p) & p.between(0, 1) & np.isfinite(n) & n.between(0, 1)).all()
        or not np.allclose(p + n, 1, rtol=0, atol=2 * np.finfo(np.float32).eps)
        or not np.array_equal(frame.y_pred, np.where(p >= n, POS, NEG))
    ):
        raise ValueError(
            f"Invalid Task B predictions: rows={len(frame)}, donors={len(meta)}, "
            f"duplicates={frame.duplicated(['repeat', 'sample_id']).sum()}, "
            f"column_sum_max_error={np.max(abs(p + n - 1))}, "
            f"decision_mismatches={np.sum(frame.y_pred != np.where(p >= n, POS, NEG))}"
        )
    if not np.array_equal(
        meta.loc[frame.sample_id].tissue_class, frame.y_true
    ) or not np.array_equal(meta.loc[frame.sample_id].donor_or_patient_group, frame.patient_id):
        raise ValueError("Task B predictions disagree with source labels or donors")
    rows = []
    for key, fold in frame.groupby(keys):
        part = assignments.set_index(keys).loc[[key]]
        train, test = (part.loc[part.split.eq(s)] for s in ("train", "test"))
        if (
            set(train.patient_id) & set(test.patient_id)
            or set(train.sample_id) & set(test.sample_id)
            or train.sample_id.duplicated().any()
            or test.sample_id.duplicated().any()
            or set(zip(fold.sample_id, fold.patient_id))
            != set(zip(test.sample_id, test.patient_id))
            or set(train.sample_id) | set(test.sample_id) != set(meta.index)
        ):
            raise ValueError("Invalid grouped partition or held-out identity")
        rows.append(dict(scope="outer_fold", repeat=int(key[0]), fold=int(key[1]), **measure(fold)))
    if len(rows) != 15 or not frame.groupby("sample_id").repeat.nunique().eq(3).all():
        raise ValueError("Missing grouped predictions")
    pooled = frame.groupby("sample_id", sort=True, as_index=False).agg(
        y_true=("y_true", "first"),
        patient_id=("patient_id", "first"),
        probability_adjacent_normal=("probability_adjacent_normal", "mean"),
        probability_healthy=("probability_healthy", "mean"),
    )
    pooled["y_pred"] = np.where(
        pooled.probability_adjacent_normal >= pooled.probability_healthy, POS, NEG
    )
    observed = pooled.y_true.eq(POS)
    score = pooled.probability_adjacent_normal
    fpr, tpr, _ = roc_curve(observed, score)
    pr, rec, _ = precision_recall_curve(observed, score)
    frac, mean = calibration_curve(observed, score, n_bins=8, strategy="quantile")
    for panel, key, actual in [
        ("roc", "fpr", fpr),
        ("roc", "tpr", tpr),
        ("pr", "precision", pr),
        ("pr", "recall", rec),
        ("calibration", "mean_probability", mean),
        ("calibration", "observed_fraction", frac),
    ]:
        np.testing.assert_allclose(evidence[panel][key], actual, rtol=0, atol=1e-12)
    if evidence["samples"] != len(pooled) or evidence["positive_class"] != POS:
        raise ValueError("Figure endpoint differs from replay endpoint")
    aggregate = measure(pooled)
    rows += [dict(scope="donor_mean", **aggregate)]
    for repeat, part in frame.groupby("repeat"):
        rows.append(dict(scope="within_repeat", repeat=int(repeat), **measure(part)))
    bins = np.searchsorted(np.percentile(score, np.linspace(0, 100, 9))[1:-1], score)
    calibration = (
        pooled.assign(bin=bins, observed=observed)
        .groupby("bin")
        .agg(
            count=("observed", "size"),
            cases=("observed", "sum"),
            mean_score=("probability_adjacent_normal", "mean"),
            observed_fraction=("observed", "mean"),
        )
    )
    local_fig = evidence_root / figure_path
    local = json.loads(local_fig.read_text())[FIGURE]
    out.mkdir(parents=True, exist_ok=False)
    for name, data in [("predictions", frame), ("donor_means", pooled)]:
        data = data.assign(
            accession="GSE44076",
            platform="GPL13667",
            positive_class=POS,
            acquisition=np.where(data.y_true.eq(POS), "resection", "colonoscopy"),
        )
        data.to_csv(out / f"{name}.csv", index=False)
    calibration.to_csv(out / "calibration_bins.csv")
    pd.DataFrame(rows).to_csv(out / "metrics.csv", index=False)
    extrema = pooled.groupby("y_true").probability_adjacent_normal.agg(["min", "median", "max"])
    result = dict(
        bundle_analysis_commit=manifest["analysis_commit"],
        source=source,
        source_sha256=evidence["source_sha256"],
        metadata_sha256=file_sha256(sample_path),
        model="outer-selected compact Elastic Net policy",
        distinct_donors=len(pooled),
        predictions=len(frame),
        outer_folds=15,
        archive_curves="PASS",
        tracked_figure_source_digest_match=local["source_sha256"] == evidence["source_sha256"],
        tracked_figure_points_match=all(
            local[k] == evidence[k] for k in ("roc", "pr", "calibration")
        ),
        aggregate=aggregate,
        class_score_summary=extrema.to_dict(orient="index"),
        min_fold_auc=min(row["roc_auc"] for row in rows if row["scope"] == "outer_fold"),
        min_fold_average_precision=min(
            row["average_precision"] for row in rows if row["scope"] == "outer_fold"
        ),
        false_decision_folds=sum(
            row["fp"] + row["fn"] > 0 for row in rows if row["scope"] == "outer_fold"
        ),
        calibration_bins=calibration.reset_index().to_dict(orient="records"),
    )
    (out / "replay.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, allow_nan=False))


def measure(frame):
    return metrics(frame.y_true.eq(POS), frame.probability_adjacent_normal, frame.y_pred.eq(POS))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    audit(args.bundle, ROOT, args.out)
