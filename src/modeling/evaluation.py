from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy.special import logit
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    f1_score,
    log_loss,
    precision_recall_fscore_support,
    roc_auc_score,
)
from sklearn.preprocessing import label_binarize


# Case classes in order of precedence. A binary contrast reports its case class as positive.
# Sorted class order is not a substitute: it puts "healthy" after "adjacent_normal".
CASE_CLASSES = ("primary_tumor", "tumor", "adjacent_normal")


def positive_label(classes) -> str:
    """Return the declared case class of a binary contrast."""
    labels = [str(label) for label in classes]
    if len(labels) != 2:
        raise ValueError("A positive class is defined only for binary contrasts")
    for case in CASE_CLASSES:
        if case in labels:
            return case
    raise ValueError(f"No declared case class in {labels}; pass positive_class explicitly")


def prediction_probabilities(model, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    estimator = model.named_steps["model"]
    classes = np.asarray(estimator.classes_)
    if not hasattr(model, "predict_proba"):
        raise TypeError(
            "Probability metrics require a probabilistic or training-only calibrated estimator"
        )
    return classes, model.predict_proba(x)


def classification_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    probability: np.ndarray,
    classes: np.ndarray,
    include_calibration: bool = False,
    positive_class: str | None = None,
) -> dict[str, float]:
    """Measure predictions; binary threshold metrics describe `positive_class`.

    The positive class defaults to the declared case class, whatever the column order.
    """
    classes = np.asarray(classes)
    probability = np.asarray(probability, dtype=float)
    probability = probability / probability.sum(axis=1, keepdims=True)
    log_probability = np.clip(probability, 1e-15, 1.0)
    log_probability = log_probability / log_probability.sum(axis=1, keepdims=True)
    sorted_columns = np.argsort(classes)
    result: dict[str, float] = {
        "f1_macro": f1_score(y_true, y_pred, average="macro"),
        "f1_weighted": f1_score(y_true, y_pred, average="weighted"),
        "balanced_accuracy": balanced_accuracy_score(y_true, y_pred),
        "log_loss": log_loss(
            y_true, log_probability[:, sorted_columns], labels=classes[sorted_columns]
        ),
    }
    precision, recall, f1, _ = precision_recall_fscore_support(
        y_true, y_pred, labels=classes, zero_division=0
    )
    for label, p, r, f in zip(classes, precision, recall, f1, strict=True):
        safe = str(label)
        result[f"precision_{safe}"] = float(p)
        result[f"recall_{safe}"] = float(r)
        result[f"f1_{safe}"] = float(f)
    if len(classes) == 2:
        positive = positive_label(classes) if positive_class is None else positive_class
        if positive not in classes:
            raise ValueError(f"Positive class {positive!r} is not one of {classes.tolist()}")
        column = int(np.flatnonzero(classes == positive)[0])
        negative = classes[1 - column]
        binary = (y_true == positive).astype(int)
        result["roc_auc"] = (
            roc_auc_score(binary, probability[:, column]) if np.unique(binary).size == 2 else np.nan
        )
        result["pr_auc"] = (
            average_precision_score(binary, probability[:, column])
            if np.unique(binary).size == 2
            else np.nan
        )
        result["brier_score"] = brier_score_loss(binary, probability[:, column])
        result["sensitivity"] = result[f"recall_{positive}"]
        result["specificity"] = result[f"recall_{negative}"]
        negative_mask = y_pred == negative
        result["negative_predictive_value"] = (
            float(np.mean(y_true[negative_mask] == negative)) if negative_mask.any() else np.nan
        )
        positive_mask = y_pred == positive
        result["positive_predictive_value"] = (
            float(np.mean(y_true[positive_mask] == positive)) if positive_mask.any() else np.nan
        )
        if include_calibration:
            clipped = np.clip(probability[:, column], 1e-6, 1 - 1e-6)
            try:
                from sklearn.linear_model import LogisticRegression

                calibration = LogisticRegression(
                    C=1e6, l1_ratio=0.0, solver="lbfgs", max_iter=5000
                ).fit(logit(clipped).reshape(-1, 1), binary)
                result["calibration_intercept"] = float(calibration.intercept_[0])
                result["calibration_slope"] = float(calibration.coef_[0, 0])
            except Exception:
                result["calibration_intercept"] = np.nan
                result["calibration_slope"] = np.nan
    else:
        binary = label_binarize(y_true, classes=classes)
        result["roc_auc_ovr_macro"] = (
            roc_auc_score(binary, probability, average="macro", multi_class="ovr")
            if set(classes).issubset(set(y_true))
            else np.nan
        )
        result["brier_score_multiclass"] = float(
            np.mean(np.sum((probability - binary) ** 2, axis=1))
        )
    return result


def grouped_bootstrap_metrics(
    predictions: pd.DataFrame,
    metrics: list[str],
    iterations: int,
    seed: int,
) -> list[dict[str, float]]:
    rng = np.random.default_rng(seed)
    groups = predictions["patient_id"].astype(str).unique()
    classes = np.array(sorted(predictions["y_true"].unique()))
    probability_columns = [f"probability_{label}" for label in classes]
    group_values = predictions["patient_id"].astype(str).to_numpy()
    group_indices = {group: np.flatnonzero(group_values == group) for group in groups}
    y_true = predictions["y_true"].to_numpy()
    y_pred = predictions["y_pred"].to_numpy()
    probabilities = predictions[probability_columns].to_numpy()
    values: dict[str, list[float]] = {metric: [] for metric in metrics}
    for _ in range(iterations):
        sampled = rng.choice(groups, size=len(groups), replace=True)
        sampled_indices = np.concatenate([group_indices[group] for group in sampled])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            measured = classification_metrics(
                y_true[sampled_indices],
                y_pred[sampled_indices],
                probabilities[sampled_indices],
                classes,
                include_calibration=bool(
                    {"calibration_intercept", "calibration_slope"}.intersection(metrics)
                ),
            )
        for metric in metrics:
            value = measured.get(metric, np.nan)
            if np.isfinite(value):
                values[metric].append(float(value))
    rows = []
    for metric, observed in values.items():
        array = np.asarray(observed, dtype=float)
        if array.size == 0:
            rows.append(
                {
                    "metric": metric,
                    "mean": np.nan,
                    "median": np.nan,
                    "standard_deviation": np.nan,
                    "ci_lower": np.nan,
                    "ci_upper": np.nan,
                    "bootstrap_iterations": 0,
                }
            )
            continue
        rows.append(
            {
                "metric": metric,
                "mean": float(array.mean()),
                "median": float(np.median(array)),
                "standard_deviation": float(array.std(ddof=1)),
                "ci_lower": float(np.quantile(array, 0.025)),
                "ci_upper": float(np.quantile(array, 0.975)),
                "bootstrap_iterations": int(len(array)),
            }
        )
    return rows


def grouped_bootstrap_ci(
    predictions: pd.DataFrame,
    metric: str,
    iterations: int,
    seed: int,
) -> dict[str, float]:
    rng = np.random.default_rng(seed)
    groups = predictions["patient_id"].astype(str).unique()
    classes = np.array(sorted(predictions["y_true"].unique()))
    probability_columns = [f"probability_{label}" for label in classes]
    group_values = predictions["patient_id"].astype(str).to_numpy()
    group_indices = {group: np.flatnonzero(group_values == group) for group in groups}
    y_true = predictions["y_true"].to_numpy()
    y_pred = predictions["y_pred"].to_numpy()
    probabilities = predictions[probability_columns].to_numpy()
    values = []
    for _ in range(iterations):
        sampled = rng.choice(groups, size=len(groups), replace=True)
        sampled_indices = np.concatenate([group_indices[group] for group in sampled])
        measured = classification_metrics(
            y_true[sampled_indices],
            y_pred[sampled_indices],
            probabilities[sampled_indices],
            classes,
        )
        if metric in measured and np.isfinite(measured[metric]):
            values.append(measured[metric])
    array = np.asarray(values)
    return {
        "metric": metric,
        "mean": float(array.mean()),
        "median": float(np.median(array)),
        "standard_deviation": float(array.std(ddof=1)),
        "ci_lower": float(np.quantile(array, 0.025)),
        "ci_upper": float(np.quantile(array, 0.975)),
        "bootstrap_iterations": int(len(array)),
    }
