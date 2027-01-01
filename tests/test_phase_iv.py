"""Phase IV: eligibility gate, donor grouping, mapping, direction, leakage and saved results."""
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
CODE = ROOT / "experiments/phase_iv"
RESULTS = ROOT / "results/phase_iv"


# `make all` rewrites these first-stage tables, so a fresh run may differ from the frozen bytes.
REGENERATED = (
    "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv",
    "results/tables/final_high_confidence_field_signature.csv",
    "results/tables/supplementary_full_raw_cel_de_results.csv",
    "results/tables/supplementary_sample_metadata.csv",
)


def frozen_content(name: str, digest: str, root: Path) -> bytes:
    """Working-tree bytes, or the committed bytes of a table that the pipeline regenerated."""
    content = (root / name).read_bytes()
    if name in REGENERATED and hashlib.sha256(content).hexdigest() != digest:
        content = subprocess.check_output(["git", "show", f"HEAD:{name}"], cwd=root)
    return content


@pytest.fixture(scope="module")
def modules():
    sys.path.insert(0, str(CODE))
    try:
        import core
        import run_analysis
        yield core, run_analysis
    finally:
        sys.path.remove(str(CODE))


@pytest.fixture(scope="module")
def config():
    return yaml.safe_load((CODE / "config.yaml").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def manifest():
    return pd.read_csv(
        ROOT / "data/metadata/phase_iv_sample_manifest.csv", dtype=str, keep_default_na=False
    )


def group(method, donors, accession="GSE1"):
    return pd.DataFrame({"accession": accession, "procurement": method, "donor": donors})


CASES, CONTROLS = ["a", "b", "c", "d"], ["e", "f", "g", "h"]


@pytest.mark.parametrize(("cases", "controls", "paired", "status"), [
    (group("biopsy", CASES), group("biopsy", CONTROLS), False, "ELIGIBLE"),
    (group("surgery", CASES), group("biopsy", CONTROLS), False, "ALIASED"),
    (group("unverified", CASES), group("unverified", CONTROLS), False, "BLOCKED"),
    (group("surgery", CASES), group("unverified", CONTROLS), False, "BLOCKED"),
    (group("biopsy", CASES, "GSE2"), group("biopsy", CONTROLS), False, "INELIGIBLE"),
    (group("biopsy", CASES), group("biopsy", CASES), False, "INELIGIBLE"),
    (group("biopsy", CASES[:3]), group("biopsy", CONTROLS), False, "INELIGIBLE"),
    (group("surgery", CASES), group("surgery", CASES), True, "ELIGIBLE"),
    (group("surgery", CASES), group("surgery", CASES[:3]), True, "INELIGIBLE"),
    (group("unverified", CASES), group("unverified", CASES), True, "PAIRED_UNVERIFIED"),
])
def test_acquisition_gate(modules, cases, controls, paired, status):
    assert modules[0].acquisition_gate(cases, controls, paired)["status"] == status


def test_primary_comparisons_pass_the_gate_and_gse44076_fails(modules, config, manifest):
    core, run = modules
    data = run.Data.__new__(run.Data)
    data.manifest = manifest
    gate = run.gate_all(data, config).set_index("comparison")
    primary = gate[gate["role"].eq("primary")]
    assert primary["status"].isin(config["allowed_status"]).all()
    assert gate.loc[gate["role"].eq("aliased_demonstration"), "status"].eq("ALIASED").all()
    gse44076 = core.acquisition_gate(
        group("surgical_resection", CASES), group("endoscopic_biopsy", CONTROLS), False
    )
    assert gse44076["status"] == "ALIASED"


def test_manifest_has_one_row_per_sample_and_no_blocked_cohort(manifest):
    assert not manifest["geo_accession"].duplicated().any()
    assert "GSE161023" not in set(manifest["accession"])
    assert manifest["procurement_source"].ne("").all()
    pairs = manifest[manifest["accession"].eq("GSE97689")].groupby("donor").size()
    assert (len(pairs), set(pairs)) == (23, {4})


def test_mapping_uses_the_brightest_probe_and_drops_unmapped_rows(modules):
    values = pd.DataFrame({"s1": [1.0, 5, 9, 2], "s2": [1.0, 7, 9, 2]}, index=list("wxyz"))
    entrez = pd.Series({"w": "10", "x": "10", "y": "99", "z": "20"})
    out = modules[0].collapse(values, entrez, pd.Index(["10", "20"]))
    assert out.loc["10"].tolist() == [5, 7]
    assert list(out.index) == ["10", "20"]


def test_score_direction_missing_genes_and_monotone_invariance(modules):
    core, _ = modules
    rng = np.random.default_rng(0)
    values = pd.DataFrame(rng.normal(size=(50, 6)), index=[str(i) for i in range(50)])
    values.loc["0", [3, 4, 5]] += 20
    values.loc["1", [3, 4, 5]] -= 20
    signature = pd.Series({"0": 1.0, "1": -1.0, "absent": 1.0})
    score, coverage = core.signed_score(core.percentile(values), signature)
    label = np.array([0, 0, 0, 1, 1, 1])
    assert core.auc(score.to_numpy(), label) == 1
    assert core.auc(core.signed_score(core.percentile(values), -signature)[0].to_numpy(), label) == 0
    assert coverage["measured"] == 2 and not coverage["coverage_ok"]
    rescaled, _ = core.signed_score(core.percentile(np.exp(values / 9) * 3), signature)
    pd.testing.assert_series_equal(score, rescaled)


def test_repeated_samples_become_one_value_per_donor(modules):
    _, run = modules
    table = pd.DataFrame(
        {"donor": ["p", "p", "p", "p", "q", "q"], "label": [1, 1, 0, 0, 1, 0]}, index=list("abcdef")
    )
    values = pd.Series([1.0, 3, 0, 0, 5, 4], index=list("abcdef"))
    assert run.paired_differences(values, table).to_dict() == {"p": 2.0, "q": 1.0}


def test_inference_matches_known_answers(modules):
    core, _ = modules
    label = np.repeat([1, 0], 10)
    separated = core.auc_test(np.r_[np.arange(10) + 100.0, np.arange(10.0)], label, 1, 2000)
    assert separated["auc"] == 1 and separated["p_two_sided"] < 0.001
    null = core.auc_test(np.random.default_rng(3).normal(size=20), label, 1, 2000)
    assert null["ci_low"] < null["auc"] < null["ci_high"]
    shifted = core.paired_test(np.random.default_rng(1).normal(2, 1, 20), 1, 2000)
    assert shifted["ci_low"] > 0 and shifted["p_two_sided"] < 0.001
    assert core.holm([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])
    assert core.benjamini_hochberg([0.01, 0.04, 0.03]).tolist() == pytest.approx([0.03, 0.04, 0.04])


def test_pooled_auc_never_compares_across_studies(modules):
    label = np.array([1, 1, 1, 0, 0, 0])
    low, high = np.array([3.0, 4, 5, 0, 1, 2]), np.array([103.0, 104, 105, 100, 101, 102])
    assert modules[0].stratified_auc_test([(low, label), (high, label)], 1, 200)["auc"] == 1


def test_training_steps_never_see_held_out_or_external_samples(modules, config):
    """Changing a held-out sample must not change the model fitted without it."""
    _, run = modules
    rng = np.random.default_rng(5)
    x, y = rng.random((24, 60)), np.repeat([0, 1], 12)
    settings = json.loads(json.dumps(config))
    settings["classifier"]["top_variance_genes"] = 20
    train = np.r_[0:10, 12:22]
    changed = x.copy()
    changed[[10, 11, 22, 23]] = 1e3
    for kind in settings["classifier"]["candidates"][1:]:
        chosen = [run.choose_c(kind, v[train], y[train], settings) for v in (x, changed)]
        models = [run.make_model(kind, chosen[0], settings).fit(v[train], y[train])
                  for v in (x, changed)]
        assert chosen[0] == chosen[1]
        np.testing.assert_array_equal(models[0][-1].coef_, models[1][-1].coef_)
        assert models[0][-1].coef_.shape[1] == 20


def test_nested_cv_is_at_chance_for_random_labels(modules, config):
    _, run = modules
    rng = np.random.default_rng(8)
    aucs = [
        run.nested_cv("ridge_hallmark", rng.normal(size=(30, 10)), rng.permutation([0, 1] * 15),
                      config, 1)[0]
        for _ in range(15)
    ]
    assert 0.35 < np.mean(aucs) < 0.65


# ---- Saved evidence ----
def test_freeze_still_matches_the_repository():
    freeze = json.loads((RESULTS / "FREEZE.json").read_text(encoding="utf-8"))
    for name, digest in freeze["repository_files"].items():
        content = frozen_content(name, digest, ROOT)
        assert hashlib.sha256(content).hexdigest() == digest, name


def test_distance_signature_is_not_scored_where_it_was_learnt():
    table = pd.read_csv(RESULTS / "comparison_results.csv")
    learnt = table[table["signature"].eq("distance_from_gse97689")]
    assert "near_vs_far_crypts" not in set(learnt["comparison"])


def test_saved_aucs_follow_from_saved_donor_scores(modules):
    core, _ = modules
    donors = pd.read_csv(RESULTS / "donor_scores.csv")
    table = pd.read_csv(RESULTS / "comparison_results.csv")
    checked = 0
    for row in table.itertuples():
        part = donors[donors["comparison"].eq(row.comparison) & donors["signature"].eq(row.signature)]
        if part.empty:
            continue
        if np.isnan(row.auc):
            wide = part.pivot(index="donor", columns="label", values="value")
            assert (wide[1] - wide[0]).mean() == pytest.approx(row.mean_difference, abs=1e-4)
        else:
            assert not part["donor"].duplicated().any()
            value = core.auc(part["value"].to_numpy(), part["label"].to_numpy())
            assert value == pytest.approx(row.auc, abs=1e-4)
        checked += 1
    assert checked > 70


def test_classifier_donors_do_not_overlap_and_metrics_are_reproducible(modules):
    core, _ = modules
    predictions = pd.read_csv(RESULTS / "classifier_predictions.csv")
    metrics = pd.read_csv(RESULTS / "classifier_metrics.csv").set_index("model")
    assert metrics["selected"].sum() == 1
    sets = predictions.groupby("set")["geo_accession"].agg(set)
    assert not sets["external_test"] & sets["train_held_out"]
    for model, part in predictions[predictions["set"].eq("external_test")].groupby("model"):
        value = core.auc(part["decision"].to_numpy(), part["label"].to_numpy())
        assert value == pytest.approx(metrics.loc[model, "test_auc"], abs=1e-4)


def test_only_the_rule_selected_classifier_counts():
    """The best test score belongs to a model the frozen rule did not choose."""
    metrics = pd.read_csv(RESULTS / "classifier_metrics.csv")
    chosen = metrics.loc[metrics["selected"]].iloc[0]
    assert chosen["cv_auc_mean"] == metrics["cv_auc_mean"].max()
    assert chosen["test_auc"] < metrics["test_auc"].max()
    assert chosen["test_ci_low"] < 0.5


def test_report_quotes_the_saved_numbers():
    report = (ROOT / "reports/phase_iv/04_EXPERIMENT_RESULTS.md").read_text(encoding="utf-8")
    table = pd.read_csv(RESULTS / "comparison_results.csv")
    primary = table[table["primary_family"].fillna(False).astype(bool)]
    assert len(primary) == 8 and (primary["p_holm"] < 0.05).sum() == 1
    for row in primary[primary["auc"].notna()].itertuples():
        assert f"AUC {row.auc:.3f} ({row.ci_low:.3f}-{row.ci_high:.3f})" in report
    for row in pd.read_csv(RESULTS / "task_c_portable_metrics.csv").itertuples():
        assert f"{row.auc:.3f} ({row.auc_low:.3f}-{row.auc_high:.3f})" in report
    for row in pd.read_csv(RESULTS / "classifier_metrics.csv").itertuples():
        assert f"{row.test_auc:.3f} ({row.test_ci_low:.3f}-{row.test_ci_high:.3f})" in report


def test_manuscript_reports_the_gradient_with_its_position_caveat():
    raw = {n: (ROOT / f"manuscript/{n}.md").read_text(encoding="utf-8")
           for n in ("abstract", "results", "conclusion", "manuscript")}
    text = {name: " ".join(value.split()) for name, value in raw.items()}
    held = pd.read_csv(RESULTS / "posthoc/position_adjusted.csv")
    held = held[held["signature"].eq("tumor_direction")]
    assert len(held) == 2
    for row in held.itertuples():
        quoted = f"{row.adjusted:+.3f} ({row.adjusted_ci_low:.3f} to {row.adjusted_ci_high:.3f}"
        assert quoted in text["abstract"] and quoted in text["results"]
    assert "removed the apparent replication" in text["conclusion"]
    assert "neither establish nor exclude field cancerization" in text["abstract"]
    table = pd.read_csv(RESULTS / "comparison_results.csv")
    primary = table[table["primary_family"].fillna(False).astype(bool)]
    assert raw["results"].count("| Not shown |") == (primary["p_holm"] >= 0.05).sum()
    assert raw["results"].count("| **Supported** |") == (primary["p_holm"] < 0.05).sum()


def test_manuscript_citations_are_numbered_in_order_of_use():
    text = (ROOT / "manuscript/manuscript.md").read_text(encoding="utf-8")
    body = text.replace((ROOT / "manuscript/references.md").read_text(encoding="utf-8"), "")
    assert "[@" not in text
    seen = []
    for group in re.findall(r"\[(\d+(?:, \d+)*)\]", body):
        seen += [n for n in map(int, group.split(", ")) if n not in seen]
    listed = re.findall(r"^(\d+)\. ", (ROOT / "manuscript/references.md").read_text(encoding="utf-8"), re.M)
    assert seen == list(map(int, listed)) == list(range(1, len(seen) + 1))


def test_saved_patient_shifts_give_the_reported_adjustments():
    shifts = pd.read_csv(RESULTS / "posthoc/paired_shifts.csv")
    table = pd.read_csv(RESULTS / "comparison_results.csv").set_index(["comparison", "signature"])
    adjusted = pd.read_csv(RESULTS / "posthoc/handling_adjusted.csv")
    for row in adjusted.itertuples():
        part = shifts[shifts["comparison"].eq(row.comparison)]
        design = np.column_stack([np.ones(len(part)), part[row.adjusted_for.split(" + ")]])
        intercept = np.linalg.lstsq(design, part["tumor_direction"], rcond=None)[0][0]
        assert intercept == pytest.approx(row.adjusted, abs=1e-4)
        reported = table.loc[(row.comparison, "tumor_direction"), "mean_difference"]
        assert part["tumor_direction"].mean() == pytest.approx(reported, abs=1e-5)


def test_manuscript_names_the_method_behind_the_adjusted_intervals():
    """The text once called every interval a bootstrap interval. These two are least-squares t intervals."""
    shifts = pd.read_csv(RESULTS / "posthoc/paired_shifts.csv")
    held = pd.read_csv(RESULTS / "posthoc/position_adjusted.csv").query("signature == 'tumor_direction'")
    assert len(held) == 2
    for row in held.itertuples():
        part = shifts[shifts["comparison"].eq(row.comparison)]
        x, y = part["position_genes"], part["tumor_direction"]
        fit = stats.linregress(x, y)
        margin = stats.t.ppf(0.975, len(part) - 2) * fit.intercept_stderr
        assert fit.intercept - margin == pytest.approx(row.adjusted_ci_low, abs=1e-4)
        assert fit.intercept + margin == pytest.approx(row.adjusted_ci_high, abs=1e-4)
    text = " ".join((ROOT / "manuscript/manuscript.md").read_text(encoding="utf-8").split())
    assert "those of regression-adjusted shifts are least-squares intervals" in text
    assert "(bootstrap before adjustment, least squares after)" in text


def test_freeze_check_tolerates_regenerated_tables_but_not_edited_code(tmp_path):
    def git(*arguments):
        subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.com",
                        "-c", "commit.gpgsign=false", *arguments], cwd=tmp_path, check=True)

    table, code = REGENERATED[1], "experiments/phase_iv/core.py"
    for name in (table, code):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_bytes(b"frozen")
    git("init", "-q")
    git("add", ".")
    git("commit", "-q", "-m", "frozen")
    digest = hashlib.sha256(b"frozen").hexdigest()
    for name in (table, code):
        (tmp_path / name).write_bytes(b"changed")
    assert frozen_content(table, digest, tmp_path) == b"frozen"
    assert frozen_content(code, digest, tmp_path) == b"changed"
    git("commit", "-q", "-a", "-m", "changed")
    assert frozen_content(table, digest, tmp_path) == b"changed"


def test_main_figures_exist_have_legends_and_are_collected():
    from scripts.collect_hosted_outputs import PUBLICATION_FIGURES, QUALITY_FIGURES

    legends = (ROOT / "manuscript/figure_legends.md").read_text(encoding="utf-8")
    main, supplementary = legends.split("## Supplementary figures")
    assert all((ROOT / f"results/figures/{name}.png").is_file()
               for name in re.findall(r"`(\w+)`", " ".join(re.findall(r"Files?: (.*)", supplementary))))
    figures = re.findall(r"File: `(\w+)`", main)
    assert len(figures) == 3 and set(figures) <= set(PUBLICATION_FIGURES)
    named = set(re.findall(r"`(\w+)`", " ".join(re.findall(r"Files?: (.*)", legends))))
    assert named <= {*PUBLICATION_FIGURES, *QUALITY_FIGURES} and set(QUALITY_FIGURES) <= named
    for name in figures:
        for suffix in ("png", "svg", "pdf"):
            assert (ROOT / f"results/figures/{name}.{suffix}").stat().st_size > 1000


def test_low_coverage_scores_are_disclosed():
    table = pd.read_csv(RESULTS / "comparison_results.csv")
    low = table[table["coverage"].lt(0.8)]
    assert set(low["comparison"]) == {"near_vs_far_rectum"}
    coverage = low.set_index("signature")["coverage"]
    text = " ".join((ROOT / "manuscript/limitations.md").read_text(encoding="utf-8").split())
    for signature in ("tier1_field", "stress_genes"):
        assert f"{100 * coverage[signature]:.0f}% of the" in text
