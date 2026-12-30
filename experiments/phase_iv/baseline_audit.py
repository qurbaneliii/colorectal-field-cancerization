"""Recompute the published headline AUCs from saved predictions.

Usage: python experiments/phase_iv/baseline_audit.py [HOSTED_DIR]
HOSTED_DIR holds nested_panel_outer_predictions.csv.gz from the hosted full run. That file is not
in Git, so its row is only refreshed when the directory is given.
"""
import hashlib
import sys
from pathlib import Path

import pandas as pd
from sklearn.metrics import recall_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
TARGET = ROOT / "results/phase_iv/baseline_auc_audit.csv"


def row(name, source, truth, score, called, donors, published, note):
    truth, called = pd.Series(truth).astype(int), pd.Series(called).astype(int)
    return {
        "result": name, "source": source, "positive_class": note, "arrays_or_pairs": len(truth),
        "donors": donors, "positive": int(truth.sum()), "negative": int((1 - truth).sum()),
        "auc_recomputed": round(roc_auc_score(truth, score), 4), "auc_published": published,
        "auc_if_score_were_flipped": round(1 - roc_auc_score(truth, score), 4),
        "sensitivity": round(recall_score(truth, called), 4),
        "specificity": round(recall_score(truth, called, pos_label=0), 4),
    }


def main(hosted: Path | None) -> None:
    rows = []
    if hosted:
        path = hosted / "nested_panel_outer_predictions.csv.gz"
        table = pd.read_csv(path)
        table = table[table["task"].eq("task_b_field_effect")]
        mean = table.groupby(["sample_id", "patient_id", "y_true"], as_index=False)[
            "probability_adjacent_normal"].mean()
        digest = hashlib.sha256(path.read_bytes()).hexdigest()[:12]
        rows.append(row(
            "Task B internal, GSE44076 nested panel", f"hosted run file, sha256 {digest}",
            mean["y_true"].eq("adjacent_normal"), mean["probability_adjacent_normal"],
            mean["probability_adjacent_normal"].ge(0.5), mean["patient_id"].nunique(), 1.0,
            "adjacent_normal",
        ))
    elif TARGET.exists():
        old = pd.read_csv(TARGET)
        rows += old[old["source"].str.startswith("hosted")].to_dict("records")
    name = "results/tables/supplementary_external_predictions.csv"
    table = pd.read_csv(ROOT / name)
    table = table[
        table["evaluation_set"].eq("canonical_patient_tissue")
        & table["representation"].eq("within_sample_percentile_rank")
        & table["threshold_policy"].eq("primary_gse44076_locked")
    ]
    rows.append(row(
        "Task C external, GSE41258 locked", name, table["y_true"].eq("primary_tumor"),
        table["probability_primary_tumor"], table["y_pred"].eq("primary_tumor"),
        table["patient_id"].nunique(), 0.9829, "primary_tumor",
    ))
    name = "results/gse161023/scores.csv"
    table = pd.read_csv(ROOT / name)
    rows.append(row(
        "Task B locked panel, GSE161023 right colon", name, table["crc_status"],
        table["panel_score"], table["panel_score"].ge(0.5), len(table), 0.476, "CRC patient",
    ))
    pd.DataFrame(rows).to_csv(TARGET, index=False)


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
