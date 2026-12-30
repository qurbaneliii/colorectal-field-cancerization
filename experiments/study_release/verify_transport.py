"""Verify sealed held-out scores with independent sklearn metric implementations."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    confusion_matrix,
    f1_score,
    log_loss,
    roc_auc_score,
)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main(root, labels):
    score_manifest = root / "scores.json"
    score_path = root / "scores.csv"
    record = json.loads(score_manifest.read_text())
    expected = json.loads((root / "evaluation.json").read_text())
    if (
        digest(score_path) != record["scores_sha256"]
        or digest(score_manifest) != expected["score_manifest_sha256"]
        or digest(labels) != expected["labels_sha256"]
    ):
        raise ValueError("Stale score, label or evaluation artifact")
    y = pd.read_csv(labels, dtype=str, keep_default_na=False)
    scores = pd.read_csv(score_path, dtype=str, keep_default_na=False)
    measured = scores.merge(y, on=["sample_id", "donor_id"], validate="one_to_one")
    if (
        len(measured) != len(y)
        or len(scores) != len(y)
        or set(measured.endpoint) != {record["endpoint"]}
        or set(measured.tissue) != set(record["classes"])
    ):
        raise ValueError("Unmatched labels or specimen roster")
    p = measured.score.to_numpy(float)
    observed = measured.tissue.eq(record["classes"][1]).to_numpy()
    decisions = p >= record["cutoff"]
    np.testing.assert_array_equal(
        measured.decision.to_numpy(), np.where(decisions, "True", "False")
    )
    tn, fp, fn, tp = confusion_matrix(observed, decisions, labels=[False, True]).ravel()
    metrics = dict(
        roc_auc=roc_auc_score(observed, p),
        pr_auc=average_precision_score(observed, p),
        brier_score=brier_score_loss(observed, p),
        log_loss=log_loss(observed, p),
        f1_macro=f1_score(observed, decisions, average="macro"),
        balanced_accuracy=balanced_accuracy_score(observed, decisions),
        sensitivity=tp / (tp + fn),
        specificity=tn / (tn + fp),
        tn=tn,
        fp=fp,
        fn=fn,
        tp=tp,
    )
    assert len(measured) == record["count"] == expected["sample_count"]
    assert measured.donor_id.nunique() == expected["donors"]
    assert observed.sum() == expected["positive"]
    assert (~observed).sum() == expected["negative"]
    for name, value in metrics.items():
        np.testing.assert_allclose(value, expected["metrics"][name], atol=1e-12, rtol=1e-10)
    print(
        f"Verified {len(metrics)} metrics and counts, {len(measured)} decisions and all linked input digests"
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("scores_and_evaluation", type=Path)
    ap.add_argument("labels", type=Path)
    args = ap.parse_args()
    main(args.scores_and_evaluation, args.labels)
