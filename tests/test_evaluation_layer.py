"""Evaluation-layer defects D1 to D5: labels, null tests, intervals, transport, evidence."""
from __future__ import annotations

import gzip
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from scripts.run_nested_permutation_test import nested_policy_score, summarize
from src.modeling.evaluation import class_probability, classification_metrics, positive_label
from src.modeling.external_validation import locked_binary_predictions
from src.modeling.nested_cv import run_nested_cv

ARCHIVE = "results/HOSTED-METRICS-03"
# Eight cases with two missed, five controls with one false alarm.
CASE_SCORE = np.array([0.9, 0.8, 0.7, 0.9, 0.6, 0.8, 0.3, 0.2, 0.1, 0.4, 0.2, 0.3, 0.75])
IS_CASE = np.array([True] * 8 + [False] * 5)
CONTRASTS = [
    ("adjacent_normal", "healthy"),  # Task B
    ("tumor", "adjacent_normal"),  # Task C
    ("primary_tumor", "normal_colon"),  # external Task C
]


def archived(root: Path, name: str) -> pd.DataFrame:
    return pd.read_csv(root / ARCHIVE / f"{name}.csv.gz", dtype={"patient_id": str})


# ---- D1: the case class is declared and selected by name ----
@pytest.mark.parametrize(("case", "control"), CONTRASTS)
@pytest.mark.parametrize("case_first", [True, False])
def test_d1_hand_calculated_confusion_matrix(case, control, case_first):
    order = [case, control] if case_first else [control, case]
    columns = {case: CASE_SCORE, control: 1 - CASE_SCORE}
    measured = classification_metrics(
        np.where(IS_CASE, case, control), np.where(CASE_SCORE >= 0.5, case, control),
        np.column_stack([columns[label] for label in order]), np.array(order),
        include_calibration=True,
    )
    # tp 6, fn 2, tn 4, fp 1
    assert measured["sensitivity"] == pytest.approx(6 / 8)
    assert measured["specificity"] == pytest.approx(4 / 5)
    assert measured["positive_predictive_value"] == pytest.approx(6 / 7)
    assert measured["negative_predictive_value"] == pytest.approx(4 / 6)
    assert measured["f1_macro"] == pytest.approx((12 / 15 + 8 / 11) / 2)
    assert measured["calibration_slope"] > 0


def test_d1_hand_calculated_three_class_confusion_matrix():
    classes = np.array(["adjacent_normal", "healthy", "tumor"])
    truth = np.repeat(classes, [4, 2, 2])
    called = np.array(["adjacent_normal"] * 3 + ["tumor"] + ["healthy"] * 2 + ["tumor"] * 2)
    probability = np.where(called[:, None] == classes, 0.8, 0.1)
    measured = classification_metrics(truth, called, probability, classes)
    assert measured["recall_adjacent_normal"] == pytest.approx(3 / 4)
    assert measured["precision_tumor"] == pytest.approx(2 / 3)
    assert measured["f1_macro"] == pytest.approx((6 / 7 + 1 + 4 / 5) / 3)
    assert "sensitivity" not in measured


def test_d1_metrics_do_not_depend_on_class_order():
    rng = np.random.default_rng(4)
    truth = np.array(["healthy"] * 15 + ["adjacent_normal"] * 30)
    score = np.clip((truth == "adjacent_normal") * 0.3 + rng.uniform(0, 0.7, 45), 0.01, 0.99)
    called = np.where(score >= 0.5, "adjacent_normal", "healthy")
    forward, reverse = (
        classification_metrics(truth, called, np.column_stack(columns), np.array(order), True)
        for columns, order in (
            ([score, 1 - score], ["adjacent_normal", "healthy"]),
            ([1 - score, score], ["healthy", "adjacent_normal"]),
        )
    )
    assert forward.keys() == reverse.keys()
    for metric in forward:
        assert forward[metric] == pytest.approx(reverse[metric], rel=1e-9), metric


@pytest.mark.parametrize("labels", [["healthy", "tumor"], ["alpha", "beta"]])
def test_d1_undeclared_case_class_is_an_error(labels):
    with pytest.raises(ValueError, match="No declared case class"):
        positive_label(labels)
    with pytest.raises(ValueError, match="No declared case class"):
        classification_metrics(
            np.array(labels), np.array(labels), np.array([[0.9, 0.1], [0.2, 0.8]]), np.array(labels)
        )
    with pytest.raises(ValueError, match="not exactly one of"):
        class_probability(np.eye(2), labels, "missing")


@pytest.mark.parametrize("order", [["adjacent_normal", "tumor"], ["tumor", "adjacent_normal"]])
def test_d1_external_scores_follow_the_class_name(order):
    class Estimator:
        classes_ = np.array(order)

    class Model:
        named_steps = {"model": Estimator()}

        def predict_proba(self, x):
            return np.column_stack(
                [x[:, 0] if label == "tumor" else 1 - x[:, 0] for label in order])

    truth = np.where(IS_CASE, "primary_tumor", "normal_colon")
    names = np.array([f"s{i}" for i in range(len(truth))])
    frame, measured = locked_binary_predictions(
        Model(), CASE_SCORE[:, None], names, names, truth, "rank", threshold=0.41)
    np.testing.assert_allclose(frame["probability_primary_tumor"], CASE_SCORE)
    assert (measured["sensitivity"], measured["specificity"]) == (6 / 8, 4 / 5)


def test_d1_correction_changes_labels_and_nothing_else(root: Path):
    """The published table before the fix is preserved; only the orientation may differ."""
    old = pd.read_csv(root / "results/superseded/876f52c/results/tables/task_b_confounding_sensitivity.csv")
    new = pd.read_csv(root / "results/tables/task_b_confounding_sensitivity.csv")
    old, new = old.set_index("scenario").sort_index(), new.set_index("scenario").sort_index()
    for metric in ("roc_auc", "f1_macro", "balanced_accuracy", "brier_score", "log_loss",
                   "calibration_slope"):
        np.testing.assert_allclose(new[metric], old[metric], rtol=1e-5, err_msg=metric)
    np.testing.assert_allclose(new["calibration_intercept"], -old["calibration_intercept"], rtol=1e-4)
    for a, b in (("sensitivity", "specificity"),
                 ("positive_predictive_value", "negative_predictive_value")):
        np.testing.assert_allclose(new[a], old[b])
        np.testing.assert_allclose(new[b], old[a])
    row = new.loc["composition_and_demographic_residualized"]
    assert row[["sensitivity", "specificity", "pr_auc"]].round(3).tolist() == [0.827, 0.92, 0.968]


def test_d1_bundle_verifier_requires_a_declared_case_class(root: Path, tmp_path):
    """Archived bundles replay only when the old label order is requested by name."""
    metrics = tmp_path / "results/metrics"
    metrics.mkdir(parents=True)
    for source in (root / ARCHIVE).glob("*.csv.gz"):
        with gzip.open(source) as packed, (metrics / source.stem).open("wb") as plain:
            shutil.copyfileobj(packed, plain)
    command = [sys.executable, "scripts/verify_phase_ii.py", str(tmp_path), str(tmp_path / "out.csv")]

    def run(*extra):
        return subprocess.run([*command, *extra], cwd=root, capture_output=True, text=True)

    refused = run()
    assert refused.returncode != 0 and "Stored case class None disagrees" in refused.stderr
    assert run("--legacy-sorted-order").returncode == 0
    shutil.copyfile(root / "results/metrics/nested_cv_metrics.csv", metrics / "nested_cv_metrics.csv")
    assert run().returncode == 0
    assert run("--legacy-sorted-order").returncode != 0


# ---- D2: a p value stays with the procedure that was permuted ----
def section(text: str, heading: str) -> str:
    level = heading.split(" ")[0]
    body = text.split(f"\n{heading}\n", 1)[1]
    ends = [body.find(f"\n{'#' * n} ") for n in range(1, len(level) + 1)]
    return body[: min([end for end in ends if end >= 0], default=len(body))]


def test_d2_fixed_model_p_value_is_reported_only_with_its_own_model(root: Path):
    text = (root / "manuscript/supplementary_materials.md").read_text(encoding="utf-8")
    predictive = section(text, "### Internal predictive performance")
    assert "ermutation" not in predictive and "0.0010" not in text
    tested = section(text, "### Label permutation of a fixed-setting Elastic Net")
    for statement in ("hyperparameters taken from the observed-label", "not the compact panels",
                      "smallest value that 1,000 permutations can give", "has not been run"):
        assert statement in " ".join(tested.split())
    table = pd.read_csv(root / "results/metrics/group_preserving_permutation_tests.csv")
    for value in table["observed_mean_macro_f1"]:
        assert f"{value:.3f} observed" in tested


def test_d2_partial_nested_permutation_run_gives_no_p_value():
    scores = pd.DataFrame({"iteration": range(5), "mean_outer_fold_macro_f1": [0.9, 0.5, 0.4, 0.95, 0.6]})
    partial = summarize(scores, planned=10)
    assert partial["status"] == "PARTIAL" and partial["permutation_p_value"] is None
    complete = summarize(scores, planned=4)
    assert complete["status"] == "COMPLETE"
    assert complete["permutation_p_value"] == pytest.approx((1 + 1) / 5)
    with pytest.raises(ValueError, match="recorded twice"):
        summarize(pd.concat([scores, scores]), planned=4)


def test_d2_nested_permutation_repeats_tuning_and_panel_selection():
    rng = np.random.default_rng(0)
    y = np.array(["healthy"] * 24 + ["adjacent_normal"] * 24)
    x = rng.normal(size=(48, 30)).astype(np.float32)
    x[:, 0] += 4 * (y == "healthy")
    groups = np.array([f"d{i}" for i in range(48)])
    genes = [f"g{i}" for i in range(30)]
    modeling = {
        "seeds": [1], "outer_splits": 3, "inner_splits": 2, "max_features": [10, 20],
        "variance_quantiles": [0.0], "compact_panels": [3, 5],
        "elastic_net": {"C": [0.05, 0.2], "l1_ratio": [0.5]},
        "compact_panel_practical_tolerance": 0.02, "compact_panel_min_balanced_accuracy": 0.8,
        "compact_panel_max_brier_degradation": 0.02,
    }
    score, sizes, tuned = nested_policy_score(x, y, groups, genes, modeling)
    assert score > 0.9 and len(sizes) == len(tuned) == 3
    published = run_nested_cv(
        x, y, groups, groups, genes, "task_b_field_effect", ["elastic_net"], [1], 3, 2, modeling)[1]
    assert [json.dumps(p, sort_keys=True) for p in tuned] == published["best_parameters"].tolist()
    # Leakage would lift the whole null. One shuffle can score high by chance, so use the mean:
    # 200 shuffles gave mean 0.489 and SD 0.089, so the mean of 12 has SD 0.026.
    null = [
        nested_policy_score(x, np.random.default_rng(i).permutation(y), groups, genes, modeling)[0]
        for i in range(12)
    ]
    assert np.mean(null) == pytest.approx(0.5, abs=0.1)
