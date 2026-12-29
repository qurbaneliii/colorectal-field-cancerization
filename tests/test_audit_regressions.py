"""Regression tests for defects listed in reports/independent_audit/01_AUDIT_REPORT.md."""
from __future__ import annotations


import numpy as np
import pandas as pd
import pytest

from scripts.run_processed_matrix_pipeline import load_probe_mapping
from src.modeling.evaluation import classification_metrics, positive_label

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
