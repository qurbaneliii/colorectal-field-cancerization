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
import yaml

from scripts.build_manuscript_outputs import interval
from scripts.build_model_cards import FOLDER, SOURCES, build_card
from scripts.run_compact_panel_analysis import average_repeated_predictions, exact_intervals
from scripts.run_nested_permutation_test import merge, nested_policy_score, read_result, summarize
from scripts.run_task_b_confounding_sensitivity import add_adjusted_headline
from src.modeling.evaluation import class_probability, classification_metrics, positive_label
from src.modeling.external_validation import locked_binary_predictions
from src.modeling.small_sample import perfect_auc_interval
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
    # The published table belongs to the archived predictions. A full run replaces the working copy with its own
    # results, which differ in the last digits on another processor.
    published = subprocess.check_output(["git", "show", "HEAD:results/metrics/nested_cv_metrics.csv"], cwd=root)
    (metrics / "nested_cv_metrics.csv").write_bytes(published)
    assert run().returncode == 0
    assert run("--legacy-sorted-order").returncode != 0


@pytest.mark.full_data
def test_d1_metrics_of_a_full_run_follow_from_its_own_predictions(root: Path, tmp_path):
    result = subprocess.run([sys.executable, "scripts/verify_phase_ii.py", str(root), str(tmp_path / "out.csv")],
                            cwd=root, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-2000:]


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
                      "smallest value that 1,000 permutations can give"):
        assert statement in " ".join(tested.split())
    table = pd.read_csv(root / "results/metrics/group_preserving_permutation_tests.csv")
    for value in table["observed_mean_macro_f1"]:
        assert f"{value:.3f} observed" in tested


def test_d2_published_nested_permutation_result_matches_its_scores(root: Path, tmp_path):
    folder = root / "results/nested_permutation"
    text = (root / "manuscript/supplementary_materials.md").read_text(encoding="utf-8")
    tested = " ".join(section(text, "### Label permutation of the full nested panel procedure").split())
    for task in ("task_b_field_effect", "task_c_tumor_vs_adjacent"):
        result = read_result(folder, task)
        assert result["observed_mean_macro_f1"] == result["published_mean_macro_f1"]
        assert result["permutation_p_value"] == pytest.approx(1 / 1001)
        assert f"{result['null_mean']:.3f} (95th percentile {result['null_95_percentile']:.3f}" in tested
    assert "0.000999" in tested and "does not validate Task B" in tested

    # A missing permutation must stop the build.
    shutil.copy(folder / "task_b_field_effect_summary.json", tmp_path)
    pd.read_csv(folder / "task_b_field_effect_scores.csv").iloc[:-1].to_csv(
        tmp_path / "task_b_field_effect_scores.csv", index=False)
    with pytest.raises(ValueError, match="does not match a complete set"):
        read_result(tmp_path, "task_b_field_effect")


def test_d2_partial_nested_permutation_run_gives_no_p_value():
    scores = pd.DataFrame({"iteration": range(5), "mean_outer_fold_macro_f1": [0.9, 0.5, 0.4, 0.95, 0.6]})
    partial = summarize(scores, planned=10)
    assert partial["status"] == "PARTIAL" and partial["permutation_p_value"] is None
    complete = summarize(scores, planned=4)
    assert complete["status"] == "COMPLETE"
    assert complete["permutation_p_value"] == pytest.approx((1 + 1) / 5)
    with pytest.raises(ValueError, match="recorded twice"):
        summarize(pd.concat([scores, scores]), planned=4)


def test_d2_split_run_covers_every_planned_permutation_once(root: Path, tmp_path, capsys):
    workflow = yaml.safe_load((root / ".github/workflows/full-data.yml").read_text(encoding="utf-8"))
    starts = workflow["jobs"]["nested-permutation-part"]["strategy"]["matrix"]["start"]
    parts = [range(start, start + (126 if start == 0 else 125)) for start in starts]
    assert sorted(i for part in parts for i in part) == list(range(1001))

    def save(name: str, iterations, matrix="m"):
        pd.DataFrame({
            "task": "task_b_field_effect", "iteration": iterations, "matrix_sha256": matrix,
            "mean_outer_fold_macro_f1": [1.0 if i == 0 else 0.5 for i in iterations],
        }).to_csv(tmp_path / "parts" / f"{name}_scores.csv", index=False)

    def result():
        merge(tmp_path / "parts", tmp_path / "out", 1000)
        return json.loads((tmp_path / "out/task_b_field_effect_summary.json").read_text())

    (tmp_path / "parts").mkdir()
    for number, part in enumerate(parts[:-1]):
        save(str(number), part)
    assert result()["status"] == "PARTIAL" and result()["permutation_p_value"] is None
    save("last", parts[-1])
    assert result()["permutation_p_value"] == pytest.approx(1 / 1001)
    save("last", parts[-1], matrix="other")
    with pytest.raises(ValueError, match="different expression matrices"):
        result()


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


# ---- D3: perfect scores keep an honest interval ----
def test_d3_exact_intervals_count_each_donor_once(root: Path):
    predictions = archived(root, "nested_panel_outer_predictions")
    repeated = predictions[predictions["task"].eq("task_b_field_effect")]
    assert len(repeated) == 3 * 148
    with pytest.raises(ValueError, match="one sample per patient"):
        exact_intervals(repeated)
    rows = {r["tissue_class"]: r for r in exact_intervals(average_repeated_predictions(repeated))}
    expected = {"healthy": (50, 50, 0.025 ** (1 / 50)), "adjacent_normal": (98, 98, 0.025 ** (1 / 98))}
    for label, (correct, donors, lower) in expected.items():
        row = rows[label]
        assert (row["correct"], row["patients"], row["ci_upper"]) == (correct, donors, 1.0)
        assert row["ci_lower"] == pytest.approx(lower)  # closed form when no error occurs
    assert round(rows["healthy"]["ci_lower"], 3) == 0.929
    assert round(rows["adjacent_normal"]["ci_lower"], 3) == 0.963


def test_d3_an_interval_without_width_cannot_be_published(root: Path):
    frame = pd.DataFrame({"metric": ["roc_auc"], "median": [1.0], "ci_lower": [1.0], "ci_upper": [1.0]})
    with pytest.raises(ValueError, match="no width"):
        interval(frame, "roc_auc")
    documents = [root / "README.md", root / "reports/final_analysis_report.md",
                 *(root / "manuscript").glob("*.md")]
    for path in documents:
        assert "1.000 (1.000-1.000)" not in path.read_text(encoding="utf-8"), path.name


def test_d3_headline_task_b_score_is_shown_with_the_adjusted_score(root: Path):
    table = pd.read_csv(root / "results/tables/task_b_confounding_sensitivity.csv")
    adjusted = table.set_index("scenario").loc["composition_and_demographic_residualized", "f1_macro"]
    assert f"{adjusted:.3f}" == "0.850"
    text = (root / "manuscript/manuscript.md").read_text(encoding="utf-8")
    main, supplement = text.split("# Supplementary", 1)
    for part in (section(main, "## Disease and collection method are inseparable in GSE44076"),
                 section(main, "# Abstract"), section("\n" + supplement, "### Internal predictive performance")):
        assert "1.000" in part and "0.850" in part
    scope = "do not cover confounding by collection method or transport to a new cohort"
    assert main.count(scope) == 1 and supplement.count(scope) == 1
    report = "- Mean nested-policy outer-fold macro-F1: 1.0000\n- next\n"
    once = add_adjusted_headline(report, adjusted)
    assert once.splitlines()[1].endswith("macro-F1: 0.8497")
    assert add_adjusted_headline(once, adjusted) == once


# ---- D4: discrimination is never shown without the operating point ----
def test_d4_external_roc_auc_is_reported_with_specificity_and_calibration(root: Path):
    metrics = pd.read_csv(root / "results/metrics/external_validation_metrics.csv")
    primary = metrics.loc[metrics["is_primary"]].iloc[0]
    assert primary["threshold_policy"] == "primary_gse44076_locked"
    printed_auc = {f"{primary['roc_auc']:.{digits}f}" for digits in (3, 4)}
    text = (root / "manuscript/manuscript.md").read_text(encoding="utf-8")
    main, supplement = text.split("# Supplementary", 1)
    for part in (
        section(main, "# Abstract"),
        section(main, "## Tumor detection is a different and easier question"),
        section("\n" + supplement, "### Locked threshold and external evaluation"),
        (root / "README.md").read_text(encoding="utf-8"),
        section((root / "reports/final_analysis_report.md").read_text(encoding="utf-8"), "## Uncertainty"),
    ):
        paragraphs = [p for p in part.split("\n\n") if any(auc in p for auc in printed_auc)]
        assert paragraphs
        for paragraph in paragraphs:
            for metric in ("specificity", "calibration_slope", "calibration_intercept"):
                printed = {f"{primary[metric]:.{digits}f}" for digits in (2, 3)}
                assert any(value in paragraph for value in printed), (metric, paragraph[:80])


def test_d4_sensitivity_results_do_not_replace_the_locked_threshold(root: Path):
    text = (root / "manuscript/results.md").read_text(encoding="utf-8")
    body = " ".join(section(text, "## Tumor detection is a different and easier question").split())
    locked, sensitivity = body.split("Two sensitivity analyses of GSE41258 do not replace the primary result.")
    assert "threshold of 0.41, which is the primary result" in locked
    assert "0.558" in locked and "0.885" not in locked and "0.712" not in locked
    assert "0.885" in sensitivity and "0.712" in sensitivity
    protocol = (root / "reports/task_c_recalibration_protocol.md").read_text(encoding="utf-8")
    assert "NOT RUN" in protocol and "GSE41258 cannot be used for this" in protocol


# ---- D5: headline numbers follow from committed predictions ----
def donor_level(predictions: pd.DataFrame, classes: list[str]) -> dict[str, object]:
    """Average the repeats per sample, call the most probable class and score every donor once."""
    probability = [f"probability_{label}" for label in classes]
    samples = predictions.groupby("sample_id").agg(
        {"y_true": "first", **{column: "mean" for column in probability}})
    values = samples[probability].to_numpy()
    values = values / values.sum(axis=1, keepdims=True)
    called = np.array(classes)[values.argmax(axis=1)]
    truth = samples["y_true"].to_numpy()
    return classification_metrics(truth, called, values, np.array(classes)) | {
        "calls": {label: f"{int((called[truth == label] == label).sum())}/{int((truth == label).sum())}"
                  for label in classes}}


def test_d5_manuscript_headlines_match_committed_predictions(root: Path):
    text = (root / "manuscript/manuscript.md").read_text(encoding="utf-8")
    main, supplement = text.split("# Supplementary", 1)
    field = section(main, "## Disease and collection method are inseparable in GSE44076")
    internal = section("\n" + supplement, "### Internal predictive performance")
    tumor = section(main, "## Tumor detection is a different and easier question")
    abstract = section(main, "# Abstract")

    panel = archived(root, "nested_panel_outer_predictions")
    fold_f1 = {}
    for task, folds in panel.groupby("task"):
        classes = sorted(folds["y_true"].unique())
        fold_f1[task] = np.mean([
            classification_metrics(
                fold["y_true"].to_numpy(), fold["y_pred"].to_numpy(),
                fold[[f"probability_{label}" for label in classes]].to_numpy(), np.array(classes),
            )["f1_macro"]
            for _, fold in folds.groupby(["repeat", "outer_fold"])
        ])
    task_b = donor_level(panel[panel["task"].eq("task_b_field_effect")], ["adjacent_normal", "healthy"])
    task_c = donor_level(panel[panel["task"].eq("task_c_tumor_vs_adjacent")], ["adjacent_normal", "tumor"])
    assert f"macro-F1\n{fold_f1['task_b_field_effect']:.3f}, with correct calls" in field
    assert f"macro-F1 {fold_f1['task_b_field_effect']:.3f}, or" in abstract
    assert f"macro-F1 was {fold_f1['task_c_tumor_vs_adjacent']:.3f}" in internal
    for label in ("adjacent_normal", "healthy"):
        assert f"{task_b['calls'][label]} (exact 95% CI" in field
    assert f"{task_c['calls']['tumor']} (exact 95% CI" in internal

    confounding = archived(root, "task_b_confounding_oof_predictions")
    scores = {name: donor_level(rows, ["adjacent_normal", "healthy"])
              for name, rows in confounding.groupby("scenario")}
    adjusted = scores["composition_and_demographic_residualized"]
    assert f"macro-F1 fell to {adjusted['f1_macro']:.3f}" in field
    assert f"or {adjusted['f1_macro']:.3f}\nafter adjustment" in abstract
    assert f"Age, sex and location gave {scores['demographic_only']['f1_macro']:.3f}" in field
    table = pd.read_csv(root / "results/tables/task_b_confounding_sensitivity.csv").set_index("scenario")
    for name, measured in scores.items():
        for metric in ("roc_auc", "pr_auc", "f1_macro", "sensitivity", "specificity", "brier_score"):
            assert table.loc[name, metric] == pytest.approx(measured[metric], abs=1e-6), (name, metric)

    external = archived(root, "external_validation_predictions")
    external = external[external["representation"].eq("within_sample_percentile_rank")
                        & external["evaluation_set"].eq("canonical_patient_tissue")]
    classes = np.array(["normal_colon", "primary_tumor"])
    result = {
        policy: classification_metrics(
            rows["y_true"].to_numpy(), rows["y_pred"].to_numpy(),
            rows[[f"probability_{label}" for label in classes]].to_numpy(), classes, True)
        for policy, rows in external.groupby("threshold_policy")
    }
    primary = result["primary_gse44076_locked"]
    assert f"ROC-AUC was {primary['roc_auc']:.3f}" in tumor
    assert f"macro-F1 {primary['f1_macro']:.3f}" in tumor
    assert f"sensitivity {primary['sensitivity']:.3f}\nand specificity {primary['specificity']:.3f}" in tumor
    assert f"0.5 gave specificity {result['default_0_5']['specificity']:.3f}" in tumor
    assert (f"specificity {primary['specificity']:.3f} (29 of 52 normal samples), calibration slope "
            f"{primary['calibration_slope']:.2f} and intercept {primary['calibration_intercept']:.2f}") in abstract


def test_perfect_auc_interval_uses_the_smaller_group(root: Path):
    low, high = perfect_auc_interval(6, 10)
    assert high == 1 and low == pytest.approx(0.025 ** (1 / 6))
    assert perfect_auc_interval(98, 50) == pytest.approx((0.928878, 1), abs=1e-6)
    legend = " ".join((root / "manuscript/figure_legends.md").read_text(encoding="utf-8").split())
    assert "exact interval instead (0.541-1.000)" in legend


def test_model_cards_v2_1_describe_the_unchanged_published_models(root: Path):
    for name, (task, source) in SOURCES.items():
        card = json.loads((root / FOLDER / name).read_text(encoding="utf-8"))
        original = json.loads((root / source).read_text(encoding="utf-8"))
        assert card == json.loads(json.dumps(build_card(root, name)))
        assert card["feature_genes"] == original["feature_genes"]
        assert card["threshold"] == original["threshold"]
        assert card["model_version"] == original["model_version"]
        assert "biomarker discovery" not in json.dumps(card)
    task_b = json.loads((root / FOLDER / "task_b_model_card.json").read_text(encoding="utf-8"))
    assert "negative benchmark" in task_b["study_role"]


def test_current_text_does_not_call_task_b_the_primary_endpoint_of_the_study(root: Path):
    for name in ("manuscript/manuscript.md", "reports/final_analysis_report.md"):
        text = " ".join((root / name).read_text(encoding="utf-8").split())
        assert "Task B is the primary" not in text and "Task B was primary." not in text
        assert "negative benchmark" in text
