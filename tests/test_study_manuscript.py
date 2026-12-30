"""Verify exact manuscript transport cells against the audited release data."""
from pathlib import Path

import pandas as pd


def test_study_manuscript_transport_table_matches_release():
    root = Path(__file__).resolve().parents[1] / "manuscript/study-2026-12"
    text = (root / "manuscript.md").read_text(encoding="utf-8")
    intervals = pd.read_csv(root / "evidence/transport_summary.csv")
    metrics = intervals.pivot(index="method", columns="metric", values="estimate")
    columns = ["roc_auc", "pr_auc", "f1_macro", "sensitivity", "specificity", "brier_score"]
    for label, row in (
        ("Frozen PM L2", "fresh_frozen_L2"),
        ("Joint RMA L2 (archived)", "archived_joint_L2"),
        ("Joint RMA Elastic Net (archived)", "archived_joint_ElasticNet"),
    ):
        values = " | ".join(f"{metrics.loc[row, metric]:.4f}" for metric in columns)
        assert f"| {label} | {values} |" in text
