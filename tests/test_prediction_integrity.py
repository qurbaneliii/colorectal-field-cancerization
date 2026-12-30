"""Failure modes that the archived-prediction auditor and metric code must reject."""

import gzip
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
import pytest
from sklearn.calibration import calibration_curve
from sklearn.metrics import precision_recall_curve, roc_curve
from sklearn.model_selection import StratifiedKFold

from experiments.task_b_forensics import (
    cel_headers,
    ikuta_public_tables,
    overfit_routes,
    preserve_metrics,
    recheck,
    recover_hosted,
)
from experiments.task_b_forensics.replay import FIGURE, NEG, POS, TASK, audit
from src.data.provenance import artifact_sha256, file_sha256
from src.modeling.evaluation import classification_metrics, positive_label

ROOT = Path(__file__).resolve().parents[1]
SUPERSEDED = ROOT / "results/superseded/876f52c"
SOURCE = "results/metrics/nested_panel_outer_predictions.csv"
FOLDS = "results/metrics/fold_assignments.csv"
FIGURE_DATA = "results/figures/internal_validation_figure_data.json"


def synthetic_tables():
    """Overlapping synthetic scores on the real Task B roster; no measured result is used."""
    meta = pd.read_csv(ROOT / "data/metadata/gse44076_samples.csv", dtype=str).query(
        "tissue_class in [@POS, @NEG]"
    )
    ids, donors = meta.geo_accession.to_numpy(), meta.donor_or_patient_group.to_numpy()
    labels = meta.tissue_class.to_numpy()
    rng = np.random.default_rng(1)
    scores, folds = [], []
    for repeat in range(3):
        splitter = StratifiedKFold(5, shuffle=True, random_state=repeat)
        for fold, (train, test) in enumerate(splitter.split(ids, labels)):
            p = np.clip(rng.normal(np.where(labels[test] == POS, 0.65, 0.35), 0.2), 0.01, 0.99)
            scores.append(pd.DataFrame(dict(
                task=TASK, repeat=repeat, outer_fold=fold, sample_id=ids[test],
                patient_id=donors[test], y_true=labels[test], y_pred=np.where(p >= 0.5, POS, NEG),
                probability_adjacent_normal=p, probability_healthy=1 - p)))
            for split, rows in (("train", train), ("test", test)):
                folds.append(pd.DataFrame(dict(
                    task=TASK, repeat=repeat, outer_fold=fold, split=split,
                    sample_id=ids[rows], patient_id=donors[rows])))
    return pd.concat(scores, ignore_index=True), pd.concat(folds, ignore_index=True)


def write_bundle(root, scores, folds, figure_scores=None):
    """Seal a bundle with valid digests, so that only its content can be at fault."""
    for name in (SOURCE, FIGURE_DATA):
        (root / name).parent.mkdir(parents=True, exist_ok=True)
    scores.to_csv(root / SOURCE, index=False)
    folds.to_csv(root / FOLDS, index=False)
    drawn = (scores if figure_scores is None else figure_scores).groupby("sample_id").agg(
        y=("y_true", "first"), p=("probability_adjacent_normal", "mean"))
    y, p = drawn.y.eq(POS), drawn.p
    fpr, tpr, _ = roc_curve(y, p)
    precision, recall, _ = precision_recall_curve(y, p)
    fraction, mean = calibration_curve(y, p, n_bins=8, strategy="quantile")
    figure = {
        "source": SOURCE, "source_sha256": artifact_sha256(root / SOURCE),
        "samples": len(drawn), "positive_class": POS,
        "roc": {"fpr": fpr.tolist(), "tpr": tpr.tolist()},
        "pr": {"precision": precision.tolist(), "recall": recall.tolist()},
        "calibration": {"mean_probability": mean.tolist(), "observed_fraction": fraction.tolist()},
    }
    (root / FIGURE_DATA).write_text(json.dumps({FIGURE: figure}))
    (root / "generated-output-manifest.json").write_text(json.dumps({
        "analysis_commit": "synthetic",
        "artifacts": [{"path": n, "sha256": file_sha256(root / n)}
                      for n in (SOURCE, FOLDS, FIGURE_DATA)],
    }))
    return root


def test_auditor_accepts_a_consistent_bundle_and_counts_donors(tmp_path):
    bundle = write_bundle(tmp_path / "bundle", *synthetic_tables())
    audit(bundle, ROOT, tmp_path / "out")
    replay = json.loads((tmp_path / "out/replay.json").read_text())
    assert (replay["distinct_donors"], replay["predictions"]) == (148, 444)
    assert replay["aggregate"]["n"] == 148
    assert not replay["tracked_figure_source_digest_match"]


def swap_probability_columns(scores, folds):
    names = {"probability_healthy": "probability_adjacent_normal",
             "probability_adjacent_normal": "probability_healthy"}
    return scores.rename(columns=names), folds


def misorder_labels(scores, folds):
    scores["y_true"] = np.roll(scores.y_true, 60)
    return scores, folds


def misorder_donors(scores, folds):
    scores["patient_id"] = np.roll(scores.patient_id, 1)
    return scores, folds


def duplicate_specimen(scores, folds):
    scores.loc[1] = scores.loc[0]
    return scores, folds


def drop_one_repeat_row(scores, folds):
    return scores.drop(index=0), folds


def leak_donor(scores, folds):
    held = folds.query("repeat == 0 and outer_fold == 0 and split == 'test'").iloc[[0]]
    return scores, pd.concat([folds, held.assign(split="train")], ignore_index=True)


def report_training_rows(scores, folds):
    first, second = (scores.query("repeat == 0 and outer_fold == @f").index[0] for f in (0, 1))
    scores.loc[[first, second], "outer_fold"] = [1, 0]
    return scores, folds


@pytest.mark.parametrize("corrupt, message", [
    (swap_probability_columns, "Invalid Task B predictions"),
    (misorder_labels, "disagree with source labels or donors"),
    (misorder_donors, "disagree with source labels or donors"),
    (duplicate_specimen, "Invalid Task B predictions"),
    (drop_one_repeat_row, "Invalid Task B predictions"),
    (leak_donor, "Invalid grouped partition"),
    (report_training_rows, "Invalid grouped partition"),
])
def test_auditor_rejects_resealed_corruption(tmp_path, corrupt, message):
    bundle = write_bundle(tmp_path / "bundle", *corrupt(*synthetic_tables()))
    with pytest.raises(ValueError, match=message):
        audit(bundle, ROOT, tmp_path / "out")


def test_auditor_rejects_stale_predictions_and_foreign_figure(tmp_path):
    scores, folds = synthetic_tables()
    stale = write_bundle(tmp_path / "stale", scores, folds)
    with (stale / SOURCE).open("a") as handle:
        handle.write("\n")
    with pytest.raises(ValueError, match="Stale figure or incorrect prediction source"):
        audit(stale, ROOT, tmp_path / "a")
    # Same ranking and digests, different probabilities: only the calibration panel can differ.
    other = scores.assign(probability_adjacent_normal=scores.probability_adjacent_normal / 2)
    foreign = write_bundle(tmp_path / "foreign", scores, folds, figure_scores=other)
    with pytest.raises(AssertionError):
        audit(foreign, ROOT, tmp_path / "b")


@pytest.mark.parametrize("classes", [["adjacent_normal", "healthy"], ["healthy", "adjacent_normal"]])
def test_task_b_metrics_describe_the_case_class_for_any_column_order(classes):
    truth = np.array(["adjacent_normal"] * 4 + ["healthy"] * 2)
    case = np.array([0.9, 0.8, 0.7, 0.2, 0.6, 0.1])
    probability = np.column_stack([case if c == "adjacent_normal" else 1 - case for c in classes])
    result = classification_metrics(
        truth, np.where(case >= 0.5, "adjacent_normal", "healthy"), probability, np.array(classes),
        include_calibration=True)
    assert result["sensitivity"] == result["recall_adjacent_normal"] == 0.75
    assert result["specificity"] == result["recall_healthy"] == 0.5
    mine = recheck.recompute(truth == "adjacent_normal", case, case >= 0.5)
    for a, b in [("roc_auc", "roc_auc"), ("pr_auc", "average_precision"), ("brier_score", "brier"),
                 ("log_loss", "log_loss"), ("f1_macro", "macro_f1")]:
        assert result[a] == pytest.approx(mine[b], abs=1e-12)


def test_restated_calibration_matches_a_direct_refit():
    rng = np.random.default_rng(3)
    case = np.arange(80) < 50
    p = np.clip(rng.normal(np.where(case, 0.6, 0.4), 0.2), 0.02, 0.98)
    truth = np.where(case, "adjacent_normal", "healthy")
    args = (truth, np.where(p >= 0.5, "adjacent_normal", "healthy"), np.column_stack([p, 1 - p]),
            np.array(["adjacent_normal", "healthy"]), True)
    old = classification_metrics(*args, positive_class="healthy")
    new = classification_metrics(*args)
    moved = recheck.corrected(dict(old, scenario="synthetic"))
    for key in ("sensitivity", "specificity", "positive_predictive_value",
                "negative_predictive_value"):
        assert moved[key] == pytest.approx(new[key])
    assert moved["calibration_intercept"] == pytest.approx(new["calibration_intercept"], abs=1e-3)
    assert moved["calibration_slope"] == pytest.approx(new["calibration_slope"], abs=1e-3)
    assert moved["average_precision"] is None and old["pr_auc"] != pytest.approx(new["pr_auc"])


def test_positive_class_must_be_declared():
    assert positive_label(["normal_colon", "primary_tumor"]) == "primary_tumor"
    assert positive_label(["adjacent_normal", "tumor"]) == "tumor"
    with pytest.raises(ValueError, match="No declared case class"):
        positive_label(["a", "b"])


def test_command_console_header_values():
    def field(name, raw, mime):
        return (len(name).to_bytes(4, "big") + name.encode("utf-16-be")
                + len(raw).to_bytes(4, "big") + raw
                + len(mime).to_bytes(4, "big") + mime.encode("utf-16-be"))

    data = b"\x3b\x01" + field("scan", "2010-08-04T02:15:22Z".encode("utf-16-be"), "text/plain")
    data += field("well", b"A01\0\0", "text/ascii")
    data += field("count", (7).to_bytes(4, "big") + bytes(12), "text/x-calvin-integer-32")
    assert cel_headers.header_value(data, "scan") == "2010-08-04T02:15:22Z"
    assert cel_headers.header_value(data, "well") == "A01"
    assert cel_headers.header_value(data, "count") == "7"
    assert cel_headers.header_value(data, "absent") is None


@pytest.mark.parametrize(("plates", "mixed", "estimable"), [
    (["p", "q", "p", "q"], 2, True), (["p", "p", "q", "q"], 0, False)])
def test_alias_separates_balanced_from_confounded_processing(plates, mixed, estimable):
    frame = pd.DataFrame(dict(plate=plates, tissue_class=["healthy"] * 2 + ["adjacent_normal"] * 2))
    result, _, _ = cel_headers.alias(frame, "plate")
    assert result["groups_with_both_classes"] == mixed
    assert result["class_estimable_given_group"] is estimable


def test_hosted_bundle_must_match_its_published_digest(tmp_path):
    altered = tmp_path / "bundle.zip"
    altered.write_bytes(b"not the published artifact")
    with pytest.raises(ValueError, match="Unknown or altered"):
        recover_hosted.load(altered)


def test_preserved_predictions_reproduce_the_figure_and_have_disjoint_donors():
    root = ROOT / "results/TASK-B-ARCHIVE-03"
    scores = pd.read_csv(root / "nested_panel_outer_predictions.csv")
    folds = pd.read_csv(root / "fold_assignments.csv")
    assert len(scores) == 444 and scores.patient_id.nunique() == 148
    for key, part in folds.groupby(["repeat", "outer_fold"]):
        train, test = (set(part.loc[part.split.eq(s), "patient_id"]) for s in ("train", "test"))
        held = scores[scores[["repeat", "outer_fold"]].eq(key).all(axis=1)]
        assert not train & test and set(held.patient_id) == test
    donor = recover_hosted.donor_means(scores, [])
    case = donor.y_true.eq("adjacent_normal").to_numpy()
    value = recheck.recompute(case, donor.score, donor.score >= 0.5)
    assert value["roc_auc"] == value["average_precision"] == 1
    assert value["brier"] == pytest.approx(0.02684, abs=5e-6)
    assert value["log_loss"] == pytest.approx(0.16476, abs=5e-6)


RUNS = {"TASK-B-RECHECK-03": recheck, "CEL-HEADER-03": cel_headers,
        "TASK-B-ARCHIVE-03": recover_hosted, "TASK-B-GAP-03": overfit_routes,
        "IKUTA-DEG-03": ikuta_public_tables}


def test_preserved_hosted_files_match_their_sealed_digests():
    root = ROOT / "results/HOSTED-METRICS-03"
    run = json.loads((root / "run.json").read_text())
    assert run["script_sha256"] == file_sha256(Path(preserve_metrics.__file__))
    assert run["output_sha256"] == {
        p.name: file_sha256(p) for p in root.iterdir() if p.name != "run.json"}
    for number, bundle in run["bundles"].items():
        assert bundle["zip_sha256"] == preserve_metrics.BUNDLES[number]
        manifest = json.loads(gzip.decompress(
            (root / f"generated-output-manifest-{number}.json.gz").read_bytes()))
        sealed = {r["path"]: r["sha256"] for r in manifest["artifacts"]}
        expected = {p for p in sealed if p.startswith("results/metrics/") and p.endswith(".csv")}
        assert set(run["original_sha256"]) == expected
        for path in expected:
            data = gzip.decompress((root / f"{Path(path).name}.gz").read_bytes())
            assert hashlib.sha256(data).hexdigest() == sealed[path], path
    assert pd.read_csv(root / "reconciliation_summary.csv").failures.eq(0).all()


def test_three_class_metrics_match_the_project_definition():
    rng = np.random.default_rng(5)
    classes = np.array(preserve_metrics.CLASSES)
    truth = np.repeat(classes, [12, 9, 15])
    p = rng.dirichlet([1, 1, 1], len(truth)) * (1 + 1e-6)
    call = classes[p.argmax(axis=1)]
    mine = preserve_metrics.multiclass(truth, call, p)
    project = classification_metrics(truth, call, p, classes)
    for name, value in mine.items():
        assert value == pytest.approx(project[name], abs=1e-12), name


def test_direction_table_counts_and_expected_agreement():
    published = pd.Series(dict(a=2.0, b=-1.0, c=1.5, d=-3.0, absent=1.0))
    own = pd.Series(dict(a=0.2, b=0.1, c=-0.4, d=-0.9, other=1.0))
    row, shared = ikuta_public_tables.compare(published, own)
    assert list(shared) == ["a", "b", "c", "d"]
    assert [row[k] for k in ("up_up", "up_down", "down_up", "down_down")] == [1, 1, 1, 1]
    assert row["concordance"] == row["expected_concordance"] == 0.5
    assert list(ikuta_public_tables.holm([0.01, 0.04, 0.03])) == pytest.approx([0.03, 0.06, 0.06])


def test_reproduction_gate_held_and_conclusions_follow_the_recorded_numbers():
    root = ROOT / "results/TASK-B-GAP-03"
    run = json.loads((root / "run.json").read_text())
    assert run["largest_native_probability_difference"] <= run["reproduction_tolerance"]
    assert not pd.read_csv(root / "gap_summary.csv").material_overfitting.any()
    routes = pd.read_csv(root / "route_comparison.csv").set_index("route")
    assert routes.changed_calls.eq(0).all()
    assert pd.read_csv(root / "plate_heldout.csv").roc_auc.eq(1).all()


def known_digests(source, root):
    """Hashes a sealed input may have: the committed file or its preserved original.

    `make all` rewrites result tables, so the working tree may differ from the commit. Code may not.
    """
    versions = {file_sha256(p) for p in (root / source, root / SUPERSEDED.relative_to(ROOT) / source)
                if p.is_file()}
    if source.startswith(("results/", "data/metadata/")):
        committed = subprocess.run(
            ["git", "show", f"HEAD:{source}"], cwd=root, check=True, capture_output=True).stdout
        versions.add(hashlib.sha256(committed).hexdigest())
    return versions


def test_sealed_inputs_tolerate_regenerated_tables_but_not_edited_plans(tmp_path):
    def git(*arguments):
        subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.org",
                        "-c", "commit.gpgsign=false", *arguments], cwd=tmp_path, check=True)

    table, plan = "results/tables/a.csv", "reports/plan.md"
    for name in (table, plan):
        (tmp_path / name).parent.mkdir(parents=True)
        (tmp_path / name).write_bytes(b"sealed")
    git("init", "-q")
    git("add", ".")
    git("commit", "-qm", "sealed")
    digest = hashlib.sha256(b"sealed").hexdigest()
    for name in (table, plan):
        (tmp_path / name).write_bytes(b"changed")
    assert digest in known_digests(table, tmp_path)
    assert digest not in known_digests(plan, tmp_path)
    git("commit", "-qam", "changed")
    assert digest not in known_digests(table, tmp_path)


@pytest.mark.parametrize("name", RUNS)
def test_recorded_run_is_current(name):
    root = ROOT / "results" / name
    run = json.loads((root / "run.json").read_text())
    if name == "TASK-B-RECHECK-03":
        assert run["findings"]["reconciliation"]["failures"] == 0
    assert run["script_sha256"] == file_sha256(Path(RUNS[name].__file__))
    for source, digest in run.get("input_sha256", {}).items():
        if source != "GSE44076_RAW.tar":  # the archive is pinned but not tracked
            assert digest in known_digests(source, ROOT), source
    assert set(run["output_sha256"]) == {p.name for p in root.glob("*.csv")}
    for output, digest in run["output_sha256"].items():
        assert file_sha256(root / output) == digest, output


def test_superseded_originals_are_exact_and_no_longer_current():
    register = pd.read_csv(SUPERSEDED.parent / "REGISTER.csv").set_index("path")
    copies = register.preserved_copy.dropna()
    stored = {p.relative_to(ROOT).as_posix() for p in SUPERSEDED.rglob("*") if p.is_file()}
    assert set(copies) == stored
    for path, copy in copies.items():
        assert file_sha256(ROOT / copy) == register.original_sha256[path], path
        assert file_sha256(ROOT / path) != register.original_sha256[path], path


def test_longer_field_signature_leaves_the_ikuta_conclusion_unchanged():
    """The sealed run used 101 genes. None of the current 107 is in its primary table either."""
    current = set(pd.read_csv(ROOT / ikuta_public_tables.FIELD).gene_symbol)
    earlier = set(pd.read_csv(
        SUPERSEDED / ikuta_public_tables.FIELD.relative_to(ROOT)).gene_symbol)
    assert len(earlier) == 101 and earlier < current and len(current) == 107
    shared = pd.read_csv(ROOT / "results/IKUTA-DEG-03/primary_shared_genes.csv")
    assert not current & set(shared.gene)
