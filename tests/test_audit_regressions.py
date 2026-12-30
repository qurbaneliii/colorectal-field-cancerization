"""Regression tests for defects listed in reports/independent_audit/01_AUDIT_REPORT.md."""
from __future__ import annotations


import json
import os
import struct
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from scripts.build_publication_tables import top_terms
from scripts.convert_r_outputs import needs_conversion
from scripts.extract_gse44076_plates import FIELDS, plate_fields
from scripts.run_acquisition_proxy_sensitivity import (
    adjusted_effects,
    marker_score,
    rank_single_genes,
    summarize,
)
from scripts.run_compact_panel_analysis import exact_intervals
from scripts.run_data_audit import record_input_manifest
from scripts.run_processed_matrix_pipeline import load_probe_mapping
from src.modeling.evaluation import classification_metrics, positive_label
from src.visualization.publication_figures import save_figure

# Six adjacent (one missed) and four healthy (two missed): every rate differs by class.
Y_TRUE = np.array(["adjacent_normal"] * 6 + ["healthy"] * 4)
P_ADJACENT = np.array([0.9, 0.8, 0.9, 0.7, 0.6, 0.4, 0.1, 0.2, 0.7, 0.55])
Y_PRED = np.where(P_ADJACENT >= 0.5, "adjacent_normal", "healthy")


@pytest.mark.parametrize("order", [("adjacent_normal", "healthy"), ("healthy", "adjacent_normal")])
def test_a03_task_b_metrics_describe_adjacent_normal(order):
    columns = {"adjacent_normal": P_ADJACENT, "healthy": 1 - P_ADJACENT}
    metrics = classification_metrics(
        Y_TRUE, Y_PRED, np.column_stack([columns[label] for label in order]), np.array(order),
        include_calibration=True,
    )
    assert metrics["sensitivity"] == pytest.approx(5 / 6) == metrics["recall_adjacent_normal"]
    assert metrics["specificity"] == pytest.approx(2 / 4) == metrics["recall_healthy"]
    assert metrics["positive_predictive_value"] == pytest.approx(5 / 7)
    assert metrics["negative_predictive_value"] == pytest.approx(2 / 3)
    assert metrics["roc_auc"] == pytest.approx(20.5 / 24)
    assert metrics["calibration_slope"] > 0


def test_a03_case_class_is_declared_for_every_contrast():
    assert positive_label(["adjacent_normal", "healthy"]) == "adjacent_normal"
    assert positive_label(["adjacent_normal", "tumor"]) == "tumor"
    assert positive_label(["normal_colon", "primary_tumor"]) == "primary_tumor"
    with pytest.raises(ValueError, match="No declared case class"):
        positive_label(["alpha", "beta"])


def test_a19_both_expression_routes_use_one_gene_annotation(tmp_path):
    pd.DataFrame(
        {
            "probe_id": ["p1", "p2"], "gene_symbol": ["CCN1", "AMBIGUOUS"],
            "entrez_id": ["3491", "1"], "mapping_status": ["mapped_unique", "ambiguous"],
        }
    ).to_csv(tmp_path / "GSE44076_probe_gene_mapping_raw_cel_rma.csv", index=False)
    pd.DataFrame({"probe_id": ["p1"], "gene_symbol": ["CYR61"], "entrez_id": ["3491"]}).to_csv(
        tmp_path / "GSE44076_probe_gene_mapping.csv", index=False
    )
    mapping = load_probe_mapping({}, tmp_path, "GSE44076")
    assert mapping["gene_symbol"].tolist() == ["CCN1"]


def test_a01_marker_score_and_adjustment_recover_a_known_acquisition_effect():
    rng = np.random.default_rng(0)
    tissue = np.repeat([False, True], 40)
    depth = tissue + rng.normal(scale=0.5, size=80)
    values = rng.normal(scale=0.2, size=(3, 80))
    values[0] += depth  # follows depth only
    values[1] += 2.0 * tissue  # follows tissue only
    expression = pd.DataFrame(values, index=["DEPTH", "TISSUE", "NULL"])
    score = marker_score(expression, ["DEPTH", "NOT_MEASURED"])
    assert score[tissue].mean() > score[~tissue].mean()
    raw = adjusted_effects(expression, tissue, np.empty((80, 0)))
    adjusted = adjusted_effects(expression, tissue, depth[:, None])
    assert raw.loc["DEPTH", "fdr"] < 0.05 and abs(raw.loc["DEPTH", "effect"]) > 0.5
    assert abs(adjusted.loc["DEPTH", "effect"]) < 0.3
    assert adjusted.loc["TISSUE", "effect"] == pytest.approx(2.0, abs=0.3)


def test_a09_single_gene_ranking_matches_roc_auc():
    positive = np.array([True, True, False, False])
    ranks = np.array([[4.0, 1.0], [3.0, 2.0], [2.0, 3.0], [1.0, 4.0]])
    assert rank_single_genes(ranks, positive).tolist() == [1.0, 0.0]
    assert summarize(positive, ranks[:, 0] / 5)["roc_auc"] == 1.0


def test_a04_audit_never_overwrites_trusted_input_pins(tmp_path):
    pins = pd.DataFrame({"filename": ["a.tar", "b.gz"], "sha256": ["old", "same"]})
    pins.to_csv(tmp_path / "data_manifest.csv", index=False)
    before = (tmp_path / "data_manifest.csv").read_bytes()
    observed = pins.assign(sha256=["new", "same"])
    assert record_input_manifest(observed, tmp_path) == ["a.tar"]
    assert (tmp_path / "data_manifest.csv").read_bytes() == before
    recorded = pd.read_csv(tmp_path / "data_manifest_observed.csv")
    assert recorded["matches_pin"].tolist() == [False, True]


def test_a05_newer_r_output_replaces_a_stale_parquet(tmp_path):
    parquet, fallback = tmp_path / "x.parquet", tmp_path / "x.csv.gz"
    parquet.touch()
    assert not needs_conversion(parquet, fallback)
    fallback.touch()
    os.utime(parquet, (100, 100))
    os.utime(fallback, (200, 200))
    assert needs_conversion(parquet, fallback)
    os.utime(parquet, (300, 300))
    assert not needs_conversion(parquet, fallback)


def test_a12_failed_figure_write_is_an_error(tmp_path, monkeypatch):
    figure = plt.figure()
    (tmp_path / "old.png").write_bytes(b"previous rendering")

    def refuse(*args, **kwargs):
        raise OSError("read-only")

    monkeypatch.setattr(figure, "savefig", refuse)
    with pytest.raises(OSError, match="read-only"):
        save_figure(figure, tmp_path / "old")
    plt.close(figure)


def test_a07_exact_interval_keeps_width_for_perfect_calls():
    frame = pd.DataFrame(
        {
            "patient_id": [f"h{i}" for i in range(50)] + [f"a{i}" for i in range(98)],
            "y_true": ["healthy"] * 50 + ["adjacent_normal"] * 98,
        }
    )
    frame["y_pred"] = frame["y_true"]
    rows = {row["tissue_class"]: row for row in exact_intervals(frame)}
    assert rows["healthy"]["ci_lower"] == pytest.approx(0.9289, abs=1e-3)
    assert rows["adjacent_normal"]["ci_lower"] == pytest.approx(0.9631, abs=1e-3)
    with pytest.raises(ValueError, match="one sample per patient"):
        exact_intervals(pd.concat([frame, frame]))


def test_a18_calibration_is_missing_only_for_a_single_class():
    probability = np.array([[0.8, 0.2], [0.3, 0.7], [0.6, 0.4], [0.4, 0.6]])
    classes = np.array(["adjacent_normal", "tumor"])
    mixed = np.array(["adjacent_normal", "tumor", "tumor", "adjacent_normal"])
    measured = classification_metrics(
        mixed, classes[probability.argmax(axis=1)], probability, classes, include_calibration=True
    )
    assert np.isfinite(measured["calibration_slope"])


def test_a14_pathway_overlap_ranks_across_sets_and_keeps_twenty():
    frame = pd.DataFrame(
        {
            "analysis_set": ["up"] * 25 + ["down", "other"],
            "Description": [f"up {i}" for i in range(25)] + ["best", "ignored"],
            "adjusted_p_value": [0.01 + i / 1000 for i in range(25)] + [1e-9, 1e-12],
        }
    )
    terms = top_terms(frame, ["up", "down"])
    assert len(terms) == 20 and "best" in terms and "ignored" not in terms


def test_a15_plate_barcode_is_read_from_the_cel_header():
    def text(value: str) -> bytes:
        return struct.pack(">i", len(value)) + value.encode("utf-16-be")

    payload = b"\x3b" + bytes(9)
    for name, column in FIELDS.items():
        value = f"{column}-value".encode("utf-16-be")
        payload += text(name) + struct.pack(">i", len(value)) + value + text("text/plain")
    assert plate_fields(payload) == {column: f"{column}-value" for column in FIELDS.values()}
    with pytest.raises(ValueError, match="Command Console"):
        plate_fields(b"CEL text")


@pytest.mark.parametrize(
    "table",
    ["results/tables/task_b_confounding_sensitivity.csv", "results/metrics/nested_cv_metrics.csv"],
)
def test_a03_saved_task_b_tables_use_adjacent_normal(root: Path, table: str):
    frame = pd.read_csv(root / table)
    if "task" in frame:
        frame = frame[frame["task"].eq("task_b_field_effect")]
    assert set(frame["positive_class"]) == {"adjacent_normal"}
    np.testing.assert_allclose(frame["sensitivity"], frame["recall_adjacent_normal"])
    np.testing.assert_allclose(frame["specificity"], frame["recall_healthy"])


def test_a19_every_tested_gene_receives_an_evidence_tier(root: Path):
    tested = pd.read_csv(root / "results/tables/covariate_adjusted_field_effect_concordance.csv")
    tiers = pd.read_csv(root / "results/tables/field_gene_evidence_tiers.csv")
    assert set(tiers["gene_symbol"]) == set(tested["gene_symbol"])


def test_a06_readme_numbers_come_from_generated_tables(root: Path):
    readme = " ".join((root / "README.md").read_text(encoding="utf-8").split())
    tables = root / "results/tables"
    high = pd.read_csv(tables / "final_high_confidence_field_signature.csv")
    assert f"**{len(high)} genes**; {int(high['composition_robust'].sum())} retain" in readme
    proxies = pd.read_csv(tables / "task_b_acquisition_proxy_baselines.csv").set_index("predictor")
    confounding = pd.read_csv(tables / "task_b_confounding_sensitivity.csv").set_index("scenario")
    ablations = pd.read_csv(
        root / "results/ai_audit/current_geo_task_b_ablations.csv"
    ).set_index("scenario")
    external = pd.read_csv(root / "results/metrics/external_validation_metrics.csv")
    external = external[external["is_primary"]].iloc[0]
    for value in (
        proxies.loc["handling_stress_genes", "f1_macro"],
        proxies.loc["single_gene:VIP", "f1_macro"],
        proxies.loc["sampling_depth_genes", "f1_macro"],
        confounding.loc["age_sex_location_residualized", "f1_macro"],
        confounding.loc["composition_and_demographic_residualized", "f1_macro"],
        confounding.loc["demographic_only", "f1_macro"],
        ablations.loc["fold_selected_residualized", "f1_macro"],
        external["specificity"],
    ):
        assert f"{value:.3f}" in readme


def test_a01_manuscript_discloses_stress_overlap_and_alias(root: Path):
    text = " ".join((root / "manuscript/manuscript.md").read_text(encoding="utf-8").split())
    panel = pd.read_csv(root / "results/tables/task_b_final_signature.csv")["gene_symbol"]
    stress = pd.read_csv(root / "config/immediate_early_stress_genes.tsv", sep="\t")["gene_symbol"]
    for gene in sorted(set(panel) & set(stress)):
        assert f"{gene} belongs to that stress set" in text
    assert "cannot be attributed to field cancerization" in text
    assert "This analysis was not preregistered" in text


def test_a10_task_b_model_card_states_the_acquisition_alias(root: Path):
    card = json.loads((root / "models/task_b_final_model_card.json").read_text(encoding="utf-8"))
    assert "surgical margin" in card["acquisition_confounding"]
    assert "surgical margin" in (root / "reports/task_b_model_card.md").read_text(encoding="utf-8")
