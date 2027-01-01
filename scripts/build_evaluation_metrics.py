"""Collect every evaluation number that a figure shows in results/metrics/metrics_latest.csv.

Each value is recomputed from saved predictions and compared with the published table. The
script stops when they differ by more than 1e-6. It fits no model and chooses no threshold.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest
from sklearn.metrics import f1_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.data.provenance import artifact_sha256
from src.modeling.evaluation import classification_metrics
from src.modeling.small_sample import perfect_auc_interval

OUTPUT = "results/metrics/metrics_latest.csv"
ARCHIVE = "results/HOSTED-METRICS-03"
NESTED = f"{ARCHIVE}/nested_panel_outer_predictions.csv.gz"
MODELS = f"{ARCHIVE}/nested_cv_predictions.csv.gz"
SCENARIOS = f"{ARCHIVE}/task_b_confounding_oof_predictions.csv.gz"
RANK_OOF = f"{ARCHIVE}/task_c_rank_transport_aggregated_oof.csv.gz"
EXTERNAL = "results/tables/supplementary_external_predictions.csv"
GSE4107 = "results/GSE4107-REPLAY-02/gse4107_evaluation_predictions.csv"
GSE161023 = "results/gse161023/scores.csv"
GSE106582 = "results/phase_iv/task_c_portable_scores.csv"
PERMUTATION = "results/nested_permutation"
PRIMARY_EXTERNAL = {
    "representation": "within_sample_percentile_rank",
    "evaluation_set": "canonical_patient_tissue",
    "threshold_policy": "primary_gse44076_locked",
}
TOLERANCE = 1e-6
A, B, C = "task_a_three_class", "task_b_field_effect", "task_c_tumor_vs_adjacent"
CLASSES = {A: ["adjacent_normal", "healthy", "tumor"], B: ["adjacent_normal", "healthy"],
           C: ["adjacent_normal", "tumor"]}
PANEL = "Nested compact panel"
EXACT = "Clopper-Pearson, one sample per patient and class"
EXACT_AUC = "Clopper-Pearson on disjoint pairs (no ranking error)"
DONOR = "Donor bootstrap, 1,000 draws"
PATIENT = "Patient-cluster bootstrap, 1,000 draws"


def average_repeats(frame: pd.DataFrame, classes: list[str]) -> pd.DataFrame:
    """Average the repeated held-out probabilities, so that each sample counts once."""
    columns = [f"probability_{label}" for label in classes]
    averaged = frame.groupby("sample_id", as_index=False).agg(
        {"patient_id": "first", "y_true": "first", **dict.fromkeys(columns, "mean")}
    )
    averaged["y_pred"] = np.asarray(classes)[averaged[columns].to_numpy().argmax(axis=1)]
    return averaged


def measured(frame: pd.DataFrame, classes: list[str], calibration: bool = False) -> dict[str, float]:
    return classification_metrics(
        frame["y_true"].to_numpy(), frame["y_pred"].to_numpy(),
        frame[[f"probability_{label}" for label in classes]].to_numpy(), np.asarray(classes),
        include_calibration=calibration,
    )


def exact(correct: int, total: int) -> tuple[float, float]:
    interval = binomtest(correct, total).proportion_ci(method="exact")
    return float(interval.low), float(interval.high)


def fold_scores(frame: pd.DataFrame) -> pd.Series:
    """Macro-F1 of each held-out fold."""
    return frame.groupby(["repeat", "outer_fold"]).apply(
        lambda fold: f1_score(fold["y_true"], fold["y_pred"], average="macro"), include_groups=False
    )


class Table:
    def __init__(self, root: Path):
        self.root, self.rows = root, []

    def read(self, name: str) -> pd.DataFrame:
        return pd.read_csv(self.root / name)

    def add(self, task, model, cohort, role, metric, value, source, *, interval=(None, None),
            method="", positives=None, negatives=None, patients=None, threshold=None,
            positive_class="", published=None, confounded=False) -> None:
        value = float(value)
        if published is not None and not abs(value - float(published)) <= TOLERANCE:
            raise ValueError(f"{model}, {cohort}, {metric}: recomputed {value}, published {published}")
        low, high = interval
        if low is not None and not low - 1e-9 <= value <= high + 1e-9:
            raise ValueError(f"{model}, {cohort}, {metric}: {value} lies outside {low}-{high}")
        self.rows.append({
            "task": task, "model": model, "cohort": cohort, "role": role, "metric": metric,
            "value": value, "ci_low": low, "ci_high": high, "interval_method": method or "No interval reported",
            "n_positive": positives, "n_negative": negatives, "patients": patients,
            "threshold": threshold, "positive_class": positive_class or "not applicable",
            "checked_against_published": published is not None,
            "label_is_collection_method": confounded,
            "source_file": source, "source_sha256": artifact_sha256(self.root / source),
        })

    def binary(self, frame, classes, positive, task, model, cohort, role, source, *, threshold,
               metrics, published=None, intervals=None, calibration=False, confounded=False) -> None:
        """Add the metrics of one binary evaluation with exact intervals where a bootstrap has no width."""
        values = measured(frame, classes, calibration)
        is_case = frame["y_true"].eq(positive)
        counts = {"sensitivity": is_case, "specificity": ~is_case}
        hit = frame["y_pred"].eq(frame["y_true"])
        n_case, n_control = int(is_case.sum()), int((~is_case).sum())
        for metric in metrics:
            interval, method = (intervals or {}).get(metric, ((None, None), ""))
            if interval[0] is None or interval[0] == interval[1]:
                if metric in counts:
                    chosen = counts[metric]
                    if frame.loc[chosen, "patient_id"].duplicated().any():
                        raise ValueError("Exact intervals need one sample per patient")
                    interval, method = exact(int(hit[chosen].sum()), int(chosen.sum())), EXACT
                elif metric in ("roc_auc", "pr_auc") and values[metric] > 1 - 1e-12:
                    interval, method = (
                        (perfect_auc_interval(n_case, n_control), EXACT_AUC)
                        if metric == "roc_auc" else ((None, None), "Not estimable without errors")
                    )
                else:
                    interval, method = (None, None), ""
            self.add(
                task, model, cohort, role, metric, values[metric], source, interval=interval,
                method=method, positives=n_case, negatives=n_control,
                patients=frame["patient_id"].nunique(),
                threshold=threshold if metric not in ("roc_auc", "pr_auc", "brier_score",
                                                      "calibration_slope", "calibration_intercept") else None,
                positive_class=positive, confounded=confounded,
                published=None if published is None else published.get(metric),
            )


def bootstrap_lookup(frame: pd.DataFrame, method: str) -> dict:
    return {row.metric: ((row.ci_lower, row.ci_upper), method) for row in frame.itertuples()}


def internal(table: Table) -> None:
    nested, models = table.read(NESTED), table.read(MODELS)
    summary = table.read("results/tables/nested_compact_panel_summary.csv")
    summary = summary[summary["panel_size"].eq("nested_selected_policy")].set_index("task")
    panel_ci = table.read("results/metrics/nested_panel_oof_bootstrap_ci.csv")
    model_ci = table.read("results/metrics/patient_group_bootstrap_confidence_intervals.csv")
    folds = table.read("results/metrics/nested_cv_metrics.csv")
    names = {"elastic_net": "Elastic Net", "linear_svm": "Linear SVM", "random_forest": "Random Forest"}

    for task, classes in CLASSES.items():
        confounded = task == B
        frame = nested[nested["task"].eq(task)]
        scores = fold_scores(frame)
        table.add(task, PANEL, "GSE44076", "internal", "mean_outer_fold_macro_f1", scores.mean(), NESTED,
                  published=summary.loc[task, "outer_fold_macro_f1_mean"], confounded=confounded,
                  patients=frame["patient_id"].nunique())
        for model, label in names.items():
            chosen = models[models["task"].eq(task) & models["model"].eq(model)]
            stored = folds[folds["task"].eq(task) & folds["model"].eq(model)]["f1_macro"].mean()
            table.add(task, label, "GSE44076", "internal", "mean_outer_fold_macro_f1",
                      fold_scores(chosen).mean(), MODELS, published=stored, confounded=confounded,
                      patients=chosen["patient_id"].nunique())
        if task == A:
            averaged = average_repeats(models[models["task"].eq(A) & models["model"].eq("elastic_net")], classes)
            limits = model_ci[model_ci["task"].eq(A) & model_ci["model"].eq("elastic_net")]
            limits = bootstrap_lookup(limits, DONOR)
            values = measured(averaged, classes)
            for metric in ("roc_auc_ovr_macro", "f1_macro"):
                interval, method = limits[metric]
                table.add(A, "Elastic Net", "GSE44076", "internal", metric, values[metric], MODELS,
                          interval=interval, method=method, patients=averaged["patient_id"].nunique())
            continue
        positive = "adjacent_normal" if task == B else "tumor"
        limits = bootstrap_lookup(panel_ci[panel_ci["task"].eq(task)], DONOR)
        limits = {key: item for key, item in limits.items() if abs(item[0][0] - item[0][1]) > 1e-9}
        table.binary(
            average_repeats(frame, classes), classes, positive, task, PANEL, "GSE44076", "internal", NESTED,
            threshold=0.5, metrics=["roc_auc", "pr_auc", "f1_macro", "brier_score", "sensitivity", "specificity"],
            intervals=limits, confounded=confounded,
        )

    published = table.read("results/tables/task_b_confounding_sensitivity.csv").set_index("scenario")
    scenarios = table.read(SCENARIOS)
    for scenario, row in published.iterrows():
        frame = average_repeats(scenarios[scenarios["scenario"].eq(scenario)], CLASSES[B])
        table.binary(
            frame, CLASSES[B], "adjacent_normal", B, f"Fixed panel: {scenario}", "GSE44076", "internal", SCENARIOS,
            threshold=0.5, metrics=["f1_macro", "roc_auc", "pr_auc", "brier_score", "sensitivity", "specificity"],
            published=row.to_dict(), confounded=True,
        )


def rank_oof(table: Table) -> None:
    frame = table.read(RANK_OOF)
    grid = table.read("results/tables/task_c_primary_threshold_selection.csv")
    chosen = grid[grid["selected"]].iloc[0]
    if set(frame["locked_threshold"]) != {chosen["threshold"]}:
        raise ValueError("The locked threshold differs between the predictions and its selection table")
    table.binary(
        frame, CLASSES[C], "tumor", C, "CEMIP and ETV4 rank model", "GSE44076", "internal", RANK_OOF,
        threshold=float(chosen["threshold"]), metrics=["roc_auc", "f1_macro", "sensitivity", "specificity"],
        published={"f1_macro": chosen["macro_f1"]},
    )


def external(table: Table) -> None:
    classes = ["normal_colon", "primary_tumor"]

    def primary(name: str) -> pd.DataFrame:
        frame = table.read(name)
        return frame[np.logical_and.reduce([frame[key].eq(value) for key, value in PRIMARY_EXTERNAL.items()])]

    table.binary(
        primary(EXTERNAL), classes, "primary_tumor", C, "CEMIP and ETV4 rank model", "GSE41258", "external",
        EXTERNAL, threshold=0.41, calibration=True,
        metrics=["roc_auc", "pr_auc", "f1_macro", "balanced_accuracy", "brier_score", "sensitivity",
                 "specificity", "calibration_slope", "calibration_intercept"],
        published=primary("results/metrics/external_validation_metrics.csv").iloc[0].to_dict(),
        intervals=bootstrap_lookup(primary("results/metrics/external_validation_bootstrap_ci.csv"), PATIENT),
    )

    limits = table.read("results/GSE4107-REPLAY-02/gse4107_transfer_bootstrap.csv")
    limits = bootstrap_lookup(limits, DONOR)
    table.binary(
        table.read(GSE4107), CLASSES[B], "adjacent_normal", B, "Four-gene refit", "GSE4107", "external", GSE4107,
        threshold=0.5, metrics=["roc_auc", "f1_macro", "brier_score", "sensitivity", "specificity"],
        published=table.read("results/GSE4107-REPLAY-02/gse4107_transfer_metrics.csv").iloc[0].to_dict(),
        intervals=limits, confounded=True,
    )

    frame = table.read(GSE161023)
    stored = json.loads((table.root / "results/gse161023/results.json").read_text(encoding="utf-8"))["primary"]
    table.add(
        B, "Five-gene rank score", "GSE161023", "external", "roc_auc",
        roc_auc_score(frame["crc_status"], frame["panel_score"]), GSE161023, published=stored["auc"],
        interval=(stored["ci_low"], stored["ci_high"]), method="Class-stratified bootstrap, 2,000 draws",
        positives=stored["n_crc"], negatives=stored["n_control"], patients=len(frame),
        positive_class="mucosa of a cancer patient",
    )

    scores = table.read(GSE106582)
    portable = table.read("results/phase_iv/task_c_portable_metrics.csv").set_index("score")
    # The two-gene score of this file is left out. Its scores are stored with six digits, which turns one
    # tumor-mucosa pair into a tie and moves the ROC-AUC by half a pair (0.985181 against 0.985237).
    for name, label in (("tumor_direction", "Tumor-direction rank score"),):
        frame, row = scores[scores["score"].eq(name)], portable.loc[name]
        case = frame["tumor"].eq(1)
        called = frame["value"].ge(row["locked_threshold"])
        if not called.eq(frame["called_tumor"]).all():
            raise ValueError(f"{name}: stored calls do not follow the locked threshold")
        for metric, value, key in (
            ("roc_auc", roc_auc_score(case, frame["value"]), "auc"),
            ("sensitivity", called[case].mean(), "sensitivity"),
            ("specificity", 1 - called[~case].mean(), "specificity"),
        ):
            table.add(
                C, label, "GSE106582", "external", metric, value, GSE106582, published=row[key],
                interval=(row[f"{key}_low"], row[f"{key}_high"]), method="Patient-cluster bootstrap, 2,000 draws",
                positives=int(case.sum()), negatives=int((~case).sum()), patients=frame["donor"].nunique(),
                threshold=None if metric == "roc_auc" else row["locked_threshold"], positive_class="tumor",
            )


def permutation(table: Table) -> None:
    from scripts.run_nested_permutation_test import read_result

    for task in (B, C):
        result = read_result(table.root / PERMUTATION, task)
        source = f"{PERMUTATION}/{task}_scores.csv"
        for metric, key in (("nested_permutation_observed_macro_f1", "observed_mean_macro_f1"),
                            ("nested_permutation_null_maximum", "null_maximum"),
                            ("nested_permutation_p_value", "permutation_p_value")):
            table.add(task, PANEL, "GSE44076", "internal", metric, result[key], source,
                      published=result["published_mean_macro_f1"] if key.startswith("observed") else None,
                      confounded=task == B)


def source_commits(root: Path, metrics: pd.DataFrame) -> list[str]:
    """Commit that last changed each source. Kept from the existing table while the hash is unchanged."""
    known = {}
    if (root / OUTPUT).is_file():
        old = pd.read_csv(root / OUTPUT, dtype=str)
        known = dict(zip(old["source_sha256"], old["source_commit"], strict=True))
    commits = dict(known)
    for name, digest in set(zip(metrics["source_file"], metrics["source_sha256"], strict=True)):
        if digest not in commits:
            commits[digest] = subprocess.run(
                ["git", "log", "-1", "--format=%H", "--", name], cwd=root, check=True,
                capture_output=True, text=True,
            ).stdout.strip()
    return [commits[digest] for digest in metrics["source_sha256"]]


def build(root: Path) -> pd.DataFrame:
    table = Table(root)
    internal(table)
    rank_oof(table)
    external(table)
    permutation(table)
    metrics = pd.DataFrame(table.rows)
    for column in ("n_positive", "n_negative", "patients"):
        metrics[column] = metrics[column].astype("Int64")
    metrics["source_commit"] = source_commits(root, metrics)
    if metrics.duplicated(["task", "model", "cohort", "metric"]).any():
        raise ValueError("Duplicate metric")
    return metrics


def main() -> None:
    metrics = build(ROOT)
    metrics.to_csv(ROOT / OUTPUT, index=False, float_format="%.12g", lineterminator="\n")
    print(f"{len(metrics)} metrics, {int(metrics['checked_against_published'].sum())} matched a published table")


if __name__ == "__main__":
    main()
