"""Preserve Task B predictions from an expiring hosted bundle and restate the affected metrics."""

import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import zipfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.task_b_forensics.recheck import POS, NEG, TASK, recompute  # noqa: E402
from src.data.provenance import file_sha256  # noqa: E402

# Digests published by GitHub for the retained workflow artifacts.
BUNDLES = {
    "16000344000": "f16b862dbf442b3f8bfc1382de9bdadce3da163bf57e5a83b2c68df1623cab3b",
    "16000094749": "976850bba3cbe5a00cf9a80a9cbef31bcb2adca8605502572219a6f12d56bdbb",
}
METRICS = "results/metrics/"
PANEL = ["CLC", "DYNC1H1", "FOS", "VIP", "SNORA12"]
KEEP = {
    "nested_panel_outer_predictions.csv": "task",
    "fold_assignments.csv": "task",
    "nested_cv_predictions.csv": "task",
    "elastic_net_fold_coefficients.csv": "task",
    "nested_cv_feature_selections.csv": "task",
    "nested_panel_selection_decisions.csv": "task",
    "task_b_confounding_oof_predictions.csv": None,
}


def load(archive):
    digest = file_sha256(archive)
    number = next((k for k, v in BUNDLES.items() if v == digest), None)
    if number is None:
        raise ValueError("Unknown or altered hosted bundle")
    with zipfile.ZipFile(archive) as bundle:
        manifest = json.loads(bundle.read("generated-output-manifest.json"))
        sealed = {row["path"]: row["sha256"] for row in manifest["artifacts"]}
        payload = {name: bundle.read(METRICS + name) for name in KEEP}
    for name, data in payload.items():
        if hashlib.sha256(data).hexdigest() != sealed[METRICS + name]:
            raise ValueError(f"Hosted file differs from its manifest: {name}")
    return number, manifest["analysis_commit"], payload


def donor_means(frame, keys):
    if frame.duplicated([*keys, "repeat", "sample_id"]).any():
        raise ValueError("Repeated specimen within one repeat")
    means = frame.groupby([*keys, "sample_id"], as_index=False).agg(
        y_true=("y_true", "first"), score=("probability_adjacent_normal", "mean"),
        repeats=("repeat", "nunique"))
    if not means.repeats.eq(3).all():
        raise ValueError("A specimen lacks one of three repeats")
    return means


def run(archives, out):
    loaded = [load(path) for path in archives]
    first = loaded[0][2]
    if any(other[2] != first for other in loaded[1:]):
        raise ValueError("The hosted bundles disagree on Task B evidence")
    rows, tables = [], {}
    for name, column in KEEP.items():
        frame = pd.read_csv(io.BytesIO(first[name]), dtype=str, keep_default_na=False)
        if column:
            frame = frame[frame[column].eq(TASK)]
            frame = frame.loc[:, [c for c in frame if not c.endswith("_tumor")]]
        tables[name] = frame

    source = pd.read_csv(io.BytesIO(first["task_b_confounding_oof_predictions.csv"]))
    archived = pd.read_csv(ROOT / "results/tables/task_b_confounding_sensitivity.csv").set_index(
        "scenario")
    for scenario, part in donor_means(source, ["scenario"]).groupby("scenario"):
        case = part.y_true.eq(POS).to_numpy()
        value = recompute(case, part.score, part.score >= 0.5)
        mirrored = recompute(~case, 1 - part.score, part.score < 0.5)
        old = archived.loc[scenario]
        rows.append(dict(
            scenario=scenario, donors=len(part), cases=int(case.sum()), positive_class=POS,
            roc_auc=value["roc_auc"], average_precision=value["average_precision"],
            average_precision_floor=case.mean(),
            sensitivity=value["sensitivity"], specificity=value["specificity"],
            macro_f1=value["macro_f1"], brier=value["brier"], log_loss=value["log_loss"],
            archived_average_precision=old.pr_auc,
            archived_average_precision_positive_class=NEG,
            archived_value_reproduced_with_healthy_positive=bool(
                abs(mirrored["average_precision"] - old.pr_auc) < 1e-6),
            largest_change_in_label_free_metrics=max(
                abs(value[a] - old[b]) for a, b in [("roc_auc", "roc_auc"), ("brier", "brier_score"),
                                                    ("macro_f1", "f1_macro"),
                                                    ("log_loss", "log_loss")])))
    # Does held-out loss exceed the inner-validation loss of the panel each fold selected?
    chosen = pd.read_csv(io.BytesIO(first["nested_panel_selection_decisions.csv"]))
    chosen = chosen[chosen.task.eq(TASK) & chosen.selected
                    & chosen.repeat.astype(str).str.isdigit()].astype(
        {"repeat": int, "outer_fold": int})  # the final refit has no outer fold
    outer = pd.read_csv(io.BytesIO(first["nested_panel_outer_predictions.csv"]))
    outer = outer[outer.task.eq(TASK)]
    outer = outer.assign(loss=-np.log(outer.probability_adjacent_normal.where(
        outer.y_true.eq(POS), outer.probability_healthy)))
    keys = ["repeat", "outer_fold"]
    gap = chosen[[*keys, "panel_size", "inner_log_loss"]].merge(
        outer.groupby(keys, as_index=False).loss.mean().rename(columns={"loss": "outer_log_loss"}),
        on=keys, validate="one_to_one")
    gap["outer_minus_inner"] = gap.outer_log_loss - gap.inner_log_loss

    # The archived model is parameterised for "healthy"; negate to describe the case class.
    weights = pd.read_csv(io.BytesIO(first["elastic_net_fold_coefficients.csv"]))
    weights = weights[weights.task.eq(TASK) & weights.gene_symbol.isin(PANEL)]
    if set(weights["class"]) != {NEG}:
        raise ValueError("Unexpected coefficient class")
    signs = weights.assign(w=-weights.coefficient).groupby("gene_symbol").w.agg(
        folds="size", folds_positive=lambda v: int((v > 0).sum()),
        folds_negative=lambda v: int((v < 0).sum()), mean_case_coefficient="mean").reset_index()

    out.mkdir(parents=True, exist_ok=False)
    gap.to_csv(out / "archived_panel_inner_outer_gap.csv", index=False)
    signs.to_csv(out / "panel_fold_coefficient_signs.csv", index=False)
    for name, frame in tables.items():
        frame.to_csv(out / name, index=False)
    pd.DataFrame(rows).to_csv(out / "restated_confounding_metrics.csv", index=False)
    manifest = dict(
        experiment="TASK-B-ARCHIVE-03",
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, cwd=ROOT).strip(),
        script_sha256=file_sha256(Path(__file__)),
        bundles=[dict(artifact_id=n, zip_sha256=BUNDLES[n], analysis_commit=c)
                 for n, c, _ in loaded],
        source_file_sha256={k: hashlib.sha256(v).hexdigest() for k, v in first.items()},
        note="Task B rows only; empty tumor-probability columns removed; values otherwise verbatim",
        output_sha256={p.name: file_sha256(p) for p in sorted(out.glob("*.csv"))})
    (out / "run.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(pd.DataFrame(rows).T.to_string(), signs.to_string(), sep="\n")
    print(gap.describe().to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.archives, args.out)
