"""Protocol v2 code on synthetic data only. No test reads a real expression value."""
import ast
import gzip
import hashlib
import json
import re
import sys
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "experiments/protocol_v2"
RESULTS = ROOT / "results/protocol_v2"
DOI = "https://doi.org/10.5281/zenodo.18273645"                    # the form of a real one; the record itself does not matter here


@pytest.fixture(scope="module")
def code():
    """Import the program modules by their own folder, and remove them again so that other tests find theirs."""
    names = ["h1", "secondary", "run", "run_other", "dry_run", "simulate", "arrays", "anchor_inflation", "freeze"]
    before, known = list(sys.path), set(sys.modules)
    sys.path[:0] = [str(FOLDER), str(ROOT / "experiments/phase_iv"), str(ROOT / "scripts")]
    try:
        yield {name: __import__(name) for name in names}
    finally:
        sys.path[:] = before
        for name in set(sys.modules) - known:
            if name in {*names, "core", "posthoc", "run_analysis", "expected_precision"}:
                del sys.modules[name]


OPENED: set[Path] = set()
sys.addaudithook(lambda event, details: event == "open" and isinstance(details[0], str) and OPENED.add(Path(details[0])))


@contextmanager
def only_bound_files(run):
    """Fails if the program opens a repository file that the freeze does not cover."""
    OPENED.clear()
    yield
    used = {path.resolve() for path in OPENED}
    used = {path.relative_to(ROOT).as_posix() for path in used if path.is_relative_to(ROOT) and path.is_file()}
    skipped = ("tests/", ".git/", ".pytest_cache/", ".venv/", "venv/")
    unbound = {name for name in used if not name.startswith(skipped) and "site-packages" not in name and not name.endswith(".pyc")} - set(run.bound_files())
    assert not unbound, f"read but not bound by the freeze: {sorted(unbound)}"


def test_an_unbound_file_is_noticed(code):
    run = code["run"]
    with pytest.raises(AssertionError, match="README.md"), only_bound_files(run):
        (ROOT / "README.md").read_text(encoding="utf-8")
    bound = run.bound_files()
    assert len(bound) == len(set(bound)) and all((ROOT / name).is_file() for name in bound)
    for name in ("results/tables/supplementary_full_raw_cel_de_results.csv", "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv",
                 "data/metadata/gse44076_samples.csv", "data/metadata/phase_iv_sample_manifest.csv", "results/tables/supplementary_sample_metadata.csv",
                 "config/immediate_early_stress_genes.tsv", "config/sampling_depth_genes.tsv", "config/msigdb_hallmark_v7.5.1.csv",
                 "requirements-lock.txt", "results/phase_iv/FREEZE.json"):
        assert name in bound


def test_every_imported_program_is_bound(code):
    """Follows all imports in the source code, also those inside functions, so that it does not depend on other tests."""
    bound, folders, seen = set(code["run"].bound_files()), [FOLDER, ROOT / "experiments/phase_iv", ROOT / "scripts", ROOT], set()
    waiting = sorted(FOLDER.glob("*.py"))
    while waiting:
        path = waiting.pop()
        seen.add(path.relative_to(ROOT).as_posix())
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else [node.module or ""] if isinstance(node, ast.ImportFrom) else []
            for name in names:
                found = [f / (name.replace(".", "/") + ".py") for f in folders if (f / (name.replace(".", "/") + ".py")).is_file()]
                assert found or not (ROOT / name.split(".")[0]).is_dir(), f"{path.name} imports {name}"
                waiting += [f for f in found[:1] if f.relative_to(ROOT).as_posix() not in seen]
    assert seen <= bound, sorted(seen - bound)
    assert {"experiments/phase_iv/run_analysis.py", "experiments/phase_iv/core.py", "experiments/phase_iv/posthoc.py", "scripts/expected_precision.py"} <= seen


def test_older_freeze_and_environment_are_checked(code, tmp_path):
    run, names = code["run"], json.loads((ROOT / "results/phase_iv/FREEZE.json").read_text(encoding="utf-8"))
    run.check_older_freeze(tmp_path)
    (tmp_path / "GSE90627_series_matrix.txt.gz").write_bytes(b"another file")
    with pytest.raises(SystemExit, match="Phase IV freeze"):
        run.check_older_freeze(tmp_path)
    changed = tmp_path / "FREEZE.json"
    changed.write_text(json.dumps(names | {"repository_files": names["repository_files"] | {"config/sampling_depth_genes.tsv": "0"}}), encoding="utf-8")
    with pytest.raises(SystemExit, match="sampling_depth_genes"):
        run.check_older_freeze(None, changed)
    for name in ("run.py", "run_other.py"):
        assert "    check_environment(" in (FOLDER / name).read_text(encoding="utf-8")
    assert "    check_older_freeze()" in (FOLDER / "run.py").read_text(encoding="utf-8")


def test_reply_of_the_authors_counts_only_before_the_data_are_opened(code, tmp_path, monkeypatch):
    run, tool = code["run"], code["freeze"]
    header = (ROOT / run.REPLY).read_text(encoding="utf-8").splitlines()[0]
    source, freeze = tmp_path / "reply.csv", tmp_path / "FREEZE.json"
    source.write_text(f"{header}\nR1,yes,\nR2,no,\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="deviation"):
        tool.record_reply(freeze, source)                                     # no freeze yet
    freeze.write_text("{}", encoding="utf-8")
    tool.record_reply(freeze, source)
    assert json.loads((tmp_path / "FREEZE_REPLY.json").read_text())["sha256"] == run.sha256(source)
    with pytest.raises(SystemExit, match="once"):
        tool.record_reply(freeze, source)
    (tmp_path / "FREEZE_REPLY.json").unlink()
    with pytest.raises(SystemExit, match="Zenodo registration"):
        run.record_opening(freeze)
    for wrong in ("https://osf.io/7kq3d\n", "https://doi.org/10.5281/zenodo.XXXXXXXX\n", f"{DOI}\nsecond line\n"):
        (tmp_path / "REGISTRATION.txt").write_text(wrong, encoding="utf-8")
        with pytest.raises(SystemExit, match="Zenodo registration"):
            run.record_opening(freeze)
        assert not (tmp_path / "OPENED.json").exists()
    (tmp_path / "REGISTRATION.txt").write_text(f"{DOI}\n", encoding="utf-8")
    log = run.record_opening(freeze)
    assert json.loads(log.read_text())["registration"] == DOI
    assert json.loads(log.read_text())["freeze_sha256"] == run.sha256(freeze)
    with pytest.raises(SystemExit, match="before the data are opened"):
        tool.record_reply(freeze, source)
    freeze.write_text("{ }", encoding="utf-8")
    with pytest.raises(SystemExit, match="after the data were opened"):
        run.record_opening(freeze)
    with pytest.raises(SystemExit, match="patient codes"):
        tool.check_reply(pd.DataFrame({"patient": ["X"], "neoadjuvant": ["no"], "tumor_height_cm": [""]}), {"R1"})


def test_reply_allows_one_analysis_at_most(code):
    patients = [f"R{i}" for i in range(20)]
    distance = pd.Series(6.0, patients)
    allowed = code["h1"].reply_patients
    empty = pd.DataFrame({"patient": [], "neoadjuvant": [], "tumor_height_cm": []}, dtype=str)
    assert allowed(empty, distance, 15, 10) is None
    both = pd.DataFrame({"patient": patients, "neoadjuvant": ["No"] * 12 + ["yes"] * 8, "tumor_height_cm": "12"})
    label, chosen = allowed(both, distance, 15, 10)
    assert "treatment" in label and chosen == patients[:12]
    assert allowed(both.assign(neoadjuvant=["no"] * 9 + ["yes"] * 11), distance, 15, 10) is None      # too few; height is not used instead
    label, chosen = allowed(both.assign(neoadjuvant="", tumor_height_cm=["12"] * 15 + [""] * 5), distance, 15, 10)
    assert "above the rectum" in label and chosen == patients[:15]


def test_freeze_tool_names_every_data_file(code, tmp_path):
    tool, text = code["freeze"], (FOLDER / "run.py").read_text(encoding="utf-8") + (FOLDER / "run_other.py").read_text(encoding="utf-8")
    assert len(tool.SOURCES) == 20 and all(source.startswith("https://") or (ROOT / source).exists() for source in tool.SOURCES.values())
    for name in ("GSE319878_countsNDI.csv.gz", "sra.gene_sums.SRP068609.G026.gz", "GPL6947.annot.gz", "human.gene_sums.G026.gtf.gz"):
        assert name in tool.SOURCES and name in text
    with pytest.raises(SystemExit, match="exactly the data files"):
        tool.write(tmp_path, tmp_path / "FREEZE.json")
    stored = json.loads((ROOT / "results/phase_iv/FREEZE.json").read_text(encoding="utf-8"))["input_files"]["Homo_sapiens.gene_info.gz"]
    assert code["run"].sha256(ROOT / tool.SOURCES["Homo_sapiens.gene_info.gz"]) == stored


def test_real_data_stay_closed_until_the_freeze(code, tmp_path):
    run, freeze, cache = code["run"], tmp_path / "FREEZE.json", tmp_path / "cache"
    cache.mkdir()
    (cache / "data.gz").write_bytes(gzip.compress(b"synthetic", mtime=1))
    with pytest.raises(SystemExit, match="not frozen"):
        run.check_freeze(cache, freeze)

    def store(**changes):
        files = {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in run.bound_files()}
        content = {"files": files, "data": {"data.gz": {"content_sha256": hashlib.sha256(b"synthetic").hexdigest()}}}
        freeze.write_text(json.dumps(content | changes), encoding="utf-8")
        return content

    complete = store()
    run.check_freeze(cache, freeze)
    (cache / "data.gz").write_bytes(gzip.compress(b"synthetic", mtime=2))             # packed again, same content
    run.check_freeze(cache, freeze)
    (cache / "data.gz").write_bytes(gzip.compress(b"something else"))
    with pytest.raises(SystemExit, match="data.gz changed after the freeze"):
        run.check_freeze(cache, freeze)
    (cache / "data.gz").write_bytes(gzip.compress(b"synthetic"))
    (tmp_path / "FREEZE_REPLY.json").write_text(json.dumps({"sha256": "0" * 64}), encoding="utf-8")
    with pytest.raises(SystemExit, match="gse90627_reply.csv changed"):                # the amendment must fit the file
        run.check_freeze(cache, freeze)
    (tmp_path / "FREEZE_REPLY.json").unlink()
    first = run.bound_files()[0]
    store(files=complete["files"] | {first: "0" * 64})
    with pytest.raises(SystemExit, match="changed after the freeze"):
        run.check_freeze(cache, freeze)
    store(files={name: value for name, value in complete["files"].items() if name != first})      # an incomplete freeze does not open the data
    with pytest.raises(SystemExit, match="do not list the same files"):
        run.check_freeze(cache, freeze)
    store(data={})
    with pytest.raises(SystemExit, match="data do not list the same files"):
        run.check_freeze(cache, freeze)
    for name, call in (("run.py", "check_freeze(Path(sys.argv[1]))"), ("run_other.py", "check_freeze(cache)")):
        assert call in (FOLDER / name).read_text(encoding="utf-8")


def test_genes_and_samples_are_the_ones_the_protocol_names():
    genes = pd.read_csv(FOLDER / "genes.csv")
    assert (len(genes), (genes["direction"] == 1).sum(), (genes["direction"] == -1).sum()) == (9128, 82, 80)
    samples = pd.read_csv(FOLDER / "samples.csv", dtype=str, keep_default_na=False)
    people = samples.groupby(["dataset", "layer", "site"])["person"].nunique()
    assert people["GSE90627", "mucosa", "near"] == people["GSE90627", "mucosa", "far"] == 32
    assert people["GSE66407", "mucosa", "sigmoid"] == 14 and people["GSE319878", "mucosa", "rectum"] == 57
    trial = samples[samples["dataset"].eq("SRP068609") & samples["layer"].eq("epithelium")]
    assert trial["person"].nunique() == 17 and trial[trial["treatment"].eq("placebo")]["person"].nunique() == 17
    assert trial.groupby("person")["visit"].nunique().value_counts().to_dict() == {2: 16, 1: 1}
    assert trial.groupby(["person", "visit"])["treatment"].nunique().eq(1).all()      # both sites share visit and treatment
    assert trial.groupby(["person", "visit"])["site"].nunique().eq(2).all()
    anchors = pd.read_csv(FOLDER / "anchors.csv", dtype=str)
    assert anchors.groupby("dataset")["person"].nunique().to_dict() == {"GSE44076": 98, "GSE90627": 32, "TCGA-COAD": 41, "TCGA-READ": 9}


def test_one_value_per_person_paired_within_the_visit(code):
    rows = [("A", "1", "rectum", "a", 5), ("A", "1", "rectum", "b", 7), ("A", "1", "sigmoid", "c", 1), ("A", "2", "rectum", "d", 4),
            ("A", "2", "sigmoid", "e", 1), ("B", "1", "rectum", "f", 9), ("B", "2", "sigmoid", "g", 1), ("C", "1", "rectum", "h", 2),
            ("C", "1", "sigmoid", "i", 3), ("C", "1", "left", "j", 50)]
    table = pd.DataFrame(rows, columns=["person", "visit", "site", "sample", "value"])
    found = code["h1"].person_differences(table.set_index("sample")["value"], table, "sigmoid")
    assert found.to_dict() == {"A": 4.0, "C": -1.0}      # A: mean of 6 - 1 and 4 - 1; B has no visit with both sites


def test_residual_interval_equals_welch_and_carries_both_errors(code):
    rng = np.random.default_rng(3)
    shift, healthy = pd.Series(rng.normal(0.035, 0.04, 32)), pd.Series(rng.normal(0.01, 0.02, 14))
    row = code["h1"].compare(shift, [healthy], 0.0175)
    welch = stats.ttest_ind(shift, healthy, equal_var=False).confidence_interval()
    assert (row["residual_low"], row["residual_high"]) == pytest.approx((welch.low, welch.high))
    assert row["residual_high"] - row["residual_low"] > row["shift_high"] - row["shift_low"]
    # Fieller: at each limit the difference top - ratio x shift sits exactly t standard errors from zero.
    limit = stats.t.ppf(0.975, 13)
    for bound in (row["percent_low"], row["percent_high"]):
        ratio = bound / 100
        error = np.sqrt(healthy.var() / 14 + ratio**2 * shift.var() / 32)
        assert abs(healthy.mean() - ratio * shift.mean()) / error == pytest.approx(limit)
    average = code["h1"].compare(shift, [healthy, healthy + 0.02], 0.0175)
    assert average["healthy"] == pytest.approx(healthy.mean() + 0.01)      # plain average of two studies
    alone = code["h1"].compare(shift, [], 0.0175)
    assert (alone["residual"], alone["percent_explained"]) == (alone["shift"], 0)


@pytest.mark.parametrize(("residual", "healthy_low", "expected"), [
    ((0.018, 0.050), -0.01, "not explained"), ((0.018, 0.050), 0.001, "not explained"), ((0.001, 0.030), 0.001, "partly explained"),
    ((0.001, 0.016), 0.001, "partly explained"), ((0.001, 0.016), -0.01, "explained"), ((-0.020, 0.017), 0.02, "explained"),
    ((-0.030, -0.001), 0.02, "over-explained"), ((-0.030, 0.0), 0.02, "explained"), ((-0.010, 0.040), 0.01, "inconclusive"), ((0.001, 0.030), -0.01, "inconclusive")])
def test_decision_rule(code, residual, healthy_low, expected):
    assert code["h1"].decide({"ci_low": residual[0], "ci_high": residual[1]}, {"ci_low": healthy_low}, 0.0175) == expected


def test_disagreeing_studies_give_no_conclusion(code):
    overall = code["h1"].overall_outcome
    assert overall("explained", "not explained") == overall("not explained", "explained") == "inconclusive"
    assert overall("over-explained", "not explained") == overall("not explained", "over-explained") == "inconclusive"
    assert overall("explained", "explained", "not explained") == overall("not explained", "not explained", "explained") == "inconclusive"
    assert overall("explained", "inconclusive") == overall("explained", "partly explained", "over-explained") == "explained"
    assert overall("over-explained", "explained", "explained") == "over-explained"
    assert overall("partly explained", "explained", "not explained") == "partly explained"


def test_too_few_people_give_no_conclusion(code):
    row = code["h1"].compare(pd.Series(np.arange(32.0)), [pd.Series([0.1, 0.2, 0.3, 0.4])], 0.0175)
    assert row["outcome"] == "inconclusive" and "residual" not in row
    samples = pd.DataFrame({"person": [], "visit": [], "site": [], "sample": []})
    assert code["h1"].person_differences(pd.Series(dtype=float), samples, "sigmoid").empty


def test_holm_family_has_a_fixed_size(code):
    planned = yaml.safe_load((FOLDER / "config.yaml").read_text(encoding="utf-8"))["secondary_family"]
    table = code["secondary"].holm_family({planned[0]: 0.004, planned[8]: 0.02}, planned).set_index("test")
    assert len(table) == 10 and table["p_holm"].iloc[[0, 8, 3]].tolist() == pytest.approx([0.04, 0.18, 1])
    with pytest.raises(ValueError, match="planned family"):
        code["secondary"].holm_family({"a new test": 0.01}, planned)


def test_score_scale_checks(code):
    h1 = code["h1"]
    genes = pd.DataFrame({"direction": [1, -1, 0, 0]}, index=list("abcd"))
    counts = pd.DataFrame({"s": [0.0, 8.0, 4.0, 2.0]}, index=list("abcd"))
    assert h1.response(np.log2(counts + 1), genes, 3.0, 1.0) == pytest.approx(0.25)      # b falls from rank 4 to 2; a silent gene stays silent
    table = h1.scale_table({"near_far": 0.10, "primary": 0.10, "replication": 0.07}, {"near_far": 0.30, "primary": 0.15, "replication": 0.30},
                           [0.8, 1.25], [0.67, 1.5])
    assert table["comparable"].to_dict() == {"near_far": True, "primary": False, "replication": False}
    assert table.loc["primary", "factor_to_near_far_scale"] == pytest.approx(2)
    corrected = h1.scale_table({"near_far": 0.1, "primary": 0.1}, {"near_far": 0.30, "primary": 0.306}, [0.8, 1.25], [0.67, 1.5], {"primary": 1.02})
    assert corrected.loc["primary", ["tumor_ratio_uncorrected", "tumor_ratio"]].tolist() == pytest.approx([1.02, 1.0])
    assert corrected.loc["near_far", "tumor_ratio"] == 1
    assert h1.final_outcome("explained", "partly explained", False) == "inconclusive"
    assert h1.final_outcome("over-explained", "explained", False) == "inconclusive"
    assert h1.final_outcome("explained", "explained", False) == h1.final_outcome("explained", "inconclusive", True) == "explained"


def test_exchanged_samples_show_in_sex_genes(code):
    samples = pd.DataFrame({"person": ["A", "A", "B", "B"], "sample": list("wxyz")})
    values = pd.DataFrame([[9, 9, 1, 9], [1, 1, 9, 1], [5, 5, 5, 5]], index=["1", "2", "3"], columns=list("wxyz"))
    symbols = pd.Series({"1": "RPS4Y1", "2": "XIST", "3": "EPCAM"})
    assert code["h1"].mixed_sex_people(values, symbols, samples) == ["B"]
    assert code["h1"].mixed_sex_people(values.loc[["1", "3"]], symbols, samples) == []


def test_distances_bound_the_position_of_the_far_sample(code):
    distance = pd.read_csv(ROOT / "results/audit_2027/gse90627_distances.csv")["resection_end_cm"]
    table = code["h1"].above_rectum(distance, [0, 5, 10, 12], 15).set_index("tumor_height_cm")["far_sample_above_rectum"]
    assert table.to_dict() == {0: (distance > 15).sum(), 5: (distance > 10).sum(), 10: 32, 12: 32}
    assert code["h1"].linear_factor(pd.Series([11.75, 44.0]), 1, 21.5) == 0.75
    assert round(code["h1"].linear_factor(distance, 1, 21.5), 2) == 0.56


def test_raw_array_pipeline(code):
    arrays, rng = code["arrays"], np.random.default_rng(3)
    data = code["dry_run"].array_file(np.array([5.0, 7.5, 9.0]), 2)
    assert arrays.intensities(data).tolist() == [5.0, 7.5, 9.0, 0.0]
    with pytest.raises(ValueError, match="Command Console"):
        arrays.intensities(b"CEL text")
    block = rng.normal(size=(1, 5, 1)) + rng.normal(size=(1, 1, 6))                    # an additive table is recovered
    assert np.ptp(arrays.median_polish(block)[0] - block[0].mean(axis=0)) < 1e-9
    equal = arrays.quantile_normalize(rng.normal(size=(50, 3)))
    assert np.allclose(np.sort(equal, axis=0), np.sort(equal, axis=0)[:, :1])
    signal = rng.exponential(500, 40_000)
    raw = signal + rng.normal(100, 10, 40_000)
    corrected = arrays.background(raw)                                                  # RMA is known to overcorrect simulated data
    assert corrected.min() > 0 and (np.diff(corrected[np.argsort(raw)]) >= 0).all()
    assert abs(np.median(corrected - signal)) < 0.5 * abs(np.median(raw - signal))
    row = pd.read_csv(RESULTS / "raw_array_check.csv").iloc[0]
    assert row["arrays"] == 246 and row["missing_probe_sets"] == 0 and row["correlation"] > 0.999 and row["median_absolute_difference"] < 0.02


def test_anchor_inflation(code):
    tool, rng = code["anchor_inflation"], np.random.default_rng(5)
    noise = rng.normal(0, 1, (400, 20))                                                 # no gene changes: the selecting half shows a change, the other none
    table = tool.inflation(noise, noise, 10, 0.0, 30, 1)
    assert table["same_half"].mean() > 0.5 and abs(table["other_half"].mean()) < 0.1
    row = pd.read_csv(RESULTS / "anchor_inflation.csv").iloc[0]
    config = yaml.safe_load((FOLDER / "config.yaml").read_text(encoding="utf-8"))["scale"]["anchor_inflation"]
    assert config == {"primary": round(row["inflation"], 3), "primary_raw": round(row["inflation"], 3)}
    assert row["inflation"] == pytest.approx(row["same_half"] / row["other_half"], abs=1e-3)


def test_markers_at_the_detection_floor(code):
    samples = pd.DataFrame([(p, "1", s, p + s) for p in "ABCD" for s in ("rectum", "sigmoid")], columns=["person", "visit", "site", "sample"])
    near = samples["site"].eq("rectum").to_numpy()
    log2 = pd.DataFrame([np.where(near, 6.0, 4.0), np.where(near, 6.0, 1.0), np.full(8, 1.0)], index=["both", "one", "none"], columns=samples["sample"])
    log2 += np.random.default_rng(1).normal(0, 0.01, log2.shape)
    table = code["secondary"].marker_table(log2, log2 > 2, samples, "sigmoid", ["both", "one", "none", "absent"], 0.5).set_index("gene")
    assert table["status"].to_dict() == {"both": "measured", "one": "size is a lower limit", "none": "below the detection floor", "absent": "not measured"}
    assert table.loc["both", "log2_difference"] == pytest.approx(2, abs=0.05) and np.isnan(table.loc["none", "log2_difference"])
    with pytest.raises(ValueError, match="silent genes"):
        code["secondary"].array_floor(log2, pd.Series({"both": "OR1A1"}), "^OR", 0.95)


def test_enrichment_finds_a_planted_set_only(code):
    secondary, rng = code["secondary"], np.random.default_rng(5)
    genes = [f"g{i}" for i in range(3000)]
    abundance = pd.Series(rng.normal(size=3000), index=genes)
    statistic = abundance + pd.Series(rng.normal(size=3000), index=genes)      # strong genes have high statistics by themselves
    strong = abundance.nlargest(600).sample(60, random_state=1).index
    plain = secondary.enrichment(statistic, abundance, pd.Series(1, index=strong), 4000, 100, 1)
    assert statistic[strong].mean() > 1 and 0.01 < plain["p_one_sided"] < 0.99      # matching removes the effect of abundance
    statistic[strong] += 1
    planted = secondary.enrichment(statistic, abundance, pd.Series(1, index=strong), 4000, 100, 1)
    assert planted["p_one_sided"] < 0.001 and planted["genes"] == 60
    shared = rng.normal(size=200)
    independent = pd.DataFrame(rng.normal(size=(40, 200)), index=genes[:40])
    direction = pd.Series(1, index=genes[:40])
    assert secondary.correlation_inflation(independent, direction) == pytest.approx(1, abs=0.3)
    assert secondary.correlation_inflation(independent * 0 + shared, direction) == pytest.approx(40)
    units = secondary.procurement_units(pd.Series([2.0, -4.0, 0.0], list("abc")), pd.Series([1.0, -2.0, 0.0], list("abc")))
    assert (units["delay_units_needed"], units["share_of_squared_field_effect"]) == pytest.approx((2, 1))


def test_marker_adjustment_matches_statsmodels(code):
    import statsmodels.api as sm
    rng = np.random.default_rng(8)
    x = rng.normal(0.1, 0.1, 23)
    y = 0.02 + 0.1 * x + rng.normal(0, 0.02, 23) * (1 + 5 * np.abs(x))
    found = code["secondary"].adjusted_shift(y, x)
    fit = sm.OLS(y, sm.add_constant(x)).fit()
    robust = fit.get_robustcov_results("HC3", use_t=True)
    assert (found["ci_low"], found["ci_high"], found["slope_p"]) == pytest.approx((*fit.conf_int()[0], fit.pvalues[1]))
    assert (found["hc3_low"], found["hc3_high"]) == pytest.approx(tuple(robust.conf_int()[0]))
    assert found["largest_leverage"] == pytest.approx(fit.get_influence().hat_matrix_diag.max())
    index = [f"P{i}" for i in range(23)]
    table = code["secondary"].robustness(pd.Series(y, index), pd.Series(x, index), [1.0, 0.5], 1, 2000).set_index("analysis")
    assert len(table) == 1 + 23 + 1 + 2
    assert table.loc["marker reliability 1.0", "adjusted"] == pytest.approx(found["adjusted"])
    assert table.loc["marker reliability 0.5", "adjusted"] == pytest.approx(y.mean() - 2 * found["slope"] * x.mean())


def write_delay_files(folder, genes, effect):
    """GSE37175 and its annotation in the real formats: six patients, first time in two replicates, known change at the last time."""
    rng = np.random.default_rng(4)
    columns = [(p, t, r) for p in range(6) for t in ("T0", "T3") for r in ("A", "B")[: 2 if t == "T0" else 1]]
    values = np.column_stack([8 + effect * (t == "T3") + rng.normal(0, 0.1, len(genes)) for _, t, _ in columns])
    with gzip.open(folder / "GSE37175_series_matrix.txt.gz", "wt") as handle:
        handle.write("!Sample_title\t" + "\t".join(f'"Normal colon tissue patient {p} {t} {r} CL1"' for p, t, r in columns) + "\n")
        handle.write("!Sample_geo_accession\t" + "\t".join(f'"S{i}"' for i in range(len(columns))) + "\n")
        handle.write('"ID_REF"\t' + "\t".join(f'"S{i}"' for i in range(len(columns))) + "\n")
        handle.writelines(f'"P{g}"\t' + "\t".join(f"{v:.3f}" for v in row) + "\n" for g, row in zip(genes, values, strict=True))
    with gzip.open(folder / "GPL6947.annot.gz", "wt") as handle:
        handle.write("ID\tGene ID\n" + "".join(f"P{g}\t{g}\n" for g in genes))


def test_other_program_runs_from_start_to_end_on_synthetic_files(code, tmp_path):
    """Random numbers in place of every cohort and of the stored GSE44076 statistics, so that no real result is calculated."""
    from run_analysis import Data

    other, config = code["run_other"], code["run_other"].settings()
    config |= {"draws": 500, "classifier": {"repeats": 1, "permutations": 2}}
    config["enrichment"] = config["enrichment"] | {"random_sets": 1000}
    config["phase_iv"]["classifier"] = config["phase_iv"]["classifier"] | {"candidates": ["ridge_hallmark"]}

    class Synthetic(Data):
        def expression(self, accession):
            if accession not in self.loaded:
                rng, table = np.random.default_rng(len(accession)), self.manifest[self.manifest["accession"].eq(accession)]
                self.loaded[accession] = pd.DataFrame(rng.normal(size=(len(self.reference), len(table))), self.reference.index, table["geo_accession"])
            return self.loaded[accession]

    data, rng = Synthetic(tmp_path, False), np.random.default_rng(6)
    reference = data.reference
    named = reference.index[reference["gene_symbol"].isin(config["enrichment"]["resection_up"] + config["enrichment"]["resection_down"])]
    genes = reference.index[:1500].union(named)
    assert len(named) == 10
    effect = np.r_[np.full(60, 2.0), np.full(60, -2.0), np.zeros(len(genes) - 120)]
    write_delay_files(tmp_path, genes, effect)
    field = pd.DataFrame({"gene_symbol": reference.loc[genes, "gene_symbol"], "moderated_statistic": 2 * effect + rng.normal(size=len(genes)),
                          "log2_fold_change": 3 * effect, "average_expression": rng.normal(8, 2, len(genes))})
    probes = pd.read_csv(ROOT / "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv", dtype=str)
    probes = probes[probes["mapping_status"].eq("mapped_unique") & probes["entrez_id"].isin(genes)].drop_duplicates("entrez_id")
    arrays = pd.read_csv(ROOT / "data/metadata/gse44076_samples.csv", dtype=str)["geo_accession"]
    values = pd.DataFrame(rng.normal(8, 1, (len(probes), len(arrays))), probes["probe_id"], arrays).round(3)
    with gzip.open(tmp_path / "GSE44076_series_matrix.txt.gz", "wt", compresslevel=1) as handle:
        handle.write("!series_matrix_table_begin\n")
        handle.write("\t".join(['"ID_REF"', *(f'"{name}"' for name in arrays)]) + "\n")
        values.to_csv(handle, sep="\t", header=False)
        handle.write("!series_matrix_table_end\n")
    with only_bound_files(code["run"]):
        other.check_environment()
        other.settings()
        assert len(other.field_statistics()) > 10_000
        Data(tmp_path, False)
        tables = other.analyze(tmp_path, data, field, {"healthy difference, GSE66407": 0.5}, config)
    h2 = tables["h2_enrichment"].set_index("set")
    assert h2.loc["delay after resection (GSE37175)", "p_adjusted"] < 0.001 < 0.01 < h2.loc["resection against biopsy (PMC4294341)", "p_adjusted"]
    assert tables["bias_delay_units"]["delay_units_needed"].iloc[0] == pytest.approx(3, abs=0.1)
    assert tables["classifier_selection_permutation"]["fits"].iloc[0] == 3 * 5
    family = tables["secondary_family"].set_index("test")
    assert len(family) == 10 and family["p"].notna().sum() == 4
    table = tables["marker_adjustment_robustness"]
    for name, patients in (("near_vs_far_crypts", 23), ("near_vs_far_rectum", 32)):
        part = table[table["comparison"].eq(name)]["analysis"]
        assert part.str.startswith("without marker").sum() == 7
        assert part.str.match(r"without (PX|R)\d+$").sum() == patients
    assert {"without PX3", "crypt top only", "crypt bottom only", "common slope"} <= set(table["analysis"])


def test_classifier_check_repeats_the_choice_of_the_model(code):
    calls = []
    def auc_of(kind, x, y):
        calls.append(kind)
        return {"a": 0.6, "b": 0.7}[kind] if y.tolist() == [1, 1, 0, 0] else 0.65
    result = code["secondary"].selection_permutation({"a": None, "b": None}, np.array([1, 1, 0, 0]), auc_of, 19, 1)
    assert result["best_auc"] == 0.7 and calls.count("a") == calls.count("b") == 20
    config = {"seed": 1, "phase_iv": yaml.safe_load((ROOT / "experiments/phase_iv/config.yaml").read_text(encoding="utf-8"))}
    x, y = np.random.default_rng(2).normal(size=(25, 12)), np.repeat([1, 0], [15, 10])
    found = code["run_other"].classifier_check({"ridge_hallmark": x}, y, config, repeats=1, permutations=3)
    assert found["fits"] == 4 * 5 and 0.25 <= found["p"] <= 1


def test_delay_profile_is_read_from_the_series_format(code, tmp_path):
    genes = [str(i) for i in range(1, 41)]
    write_delay_files(tmp_path, genes, np.r_[np.full(5, 2.0), np.full(5, -2.0), np.zeros(30)])
    change, statistic = code["run_other"].delay_profile(tmp_path, pd.Index(genes))
    chosen = code["run_other"].top_genes(statistic, 5)
    assert set(chosen[chosen > 0].index) == set(genes[:5]) and set(chosen[chosen < 0].index) == set(genes[5:10])
    assert change["1"] == pytest.approx(2, abs=0.2)


def test_complete_program_recovers_a_known_answer(code):
    """Synthetic files in the real formats, all of the shift explained by position; a smaller background keeps it short."""
    config = yaml.safe_load((FOLDER / "config.yaml").read_text(encoding="utf-8"))
    people = [f"R{i}" for i in range(1, 15)]
    reply = pd.DataFrame({"patient": people, "neoadjuvant": "no", "tumor_height_cm": ""})
    with only_bound_files(code["run"]):
        code["run"].check_environment()
        code["run"].check_older_freeze()
        row = code["dry_run"].one_case("all", 1.0, 0.05, 1.0, "explained", seed=11, background=1200, reply=reply)
    assert row["raw_outcome"] == "explained" and 0.9 < row["raw_tumor_ratio"] < 1.1
    assert row["roles"].count("sensitivity from the authors' reply: patients without neoadjuvant treatment") == 1
    assert row["as_expected"] and row["interval_holds_truth"] and row["units_comparable"]
    assert row["percent_explained"] == pytest.approx(100, abs=12)
    assert set(row["tests"].split("; ")) < set(config["secondary_family"]) and "marker HOXD10, GSE66407" in row["tests"]
    assert row["overall_outcome"] == "explained"
    assert row["HOXD10"] < 0 < row["HOXD13"] and row["PRAC1"] == "below the detection floor"


def test_stored_dry_run_and_simulation(code):
    dry = pd.read_csv(RESULTS / "synthetic_dry_run.csv")
    assert len(dry) == 8 and dry["as_expected"].all()
    last = dry.iloc[-1]                                                                 # compressed only by the processing of the deposited values
    assert (last["final_outcome"], last["raw_outcome"], last["overall_outcome"]) == ("not explained", "explained", "inconclusive")
    stored = pd.read_csv(RESULTS / "decision_probabilities.csv")
    assert np.allclose(stored[code["simulate"].OUTCOMES].sum(axis=1), 1, atol=0.003)
    config = yaml.safe_load((FOLDER / "config.yaml").read_text(encoding="utf-8"))
    shift, spread = code["simulate"].near_far_shift()[0], code["simulate"].published_spreads()["middle"]
    assert config["observed_shift"] == pytest.approx(shift, abs=1e-6) and config["margin"] == pytest.approx(shift / 2, abs=1e-4)
    cell = stored[stored["near_far_shift"].str.startswith("fixed") & stored["margin"].str.startswith("half") & stored["dataset"].str.contains("primary")
                  & stored["spread"].eq("middle")].set_index("percent_truly_explained")
    for percent in (0, 50, 100):
        again = code["simulate"].simulate(np.random.default_rng(99), (14,), spread, shift * percent / 100, config["margin"], True)
        assert all(again[name] == pytest.approx(cell.loc[percent, name], abs=0.02) for name in code["simulate"].OUTCOMES)
        assert cell.loc[percent, "most_likely"] == "inconclusive"
    ranges = code["simulate"].required_differences(config)
    pd.testing.assert_frame_equal(ranges, pd.read_csv(RESULTS / "required_healthy_difference.csv"))
    assert pd.read_csv(RESULTS / "interval_coverage.csv")["coverage"].between(0.94, 0.96).all()


def test_protocol_text_matches_the_stored_results():
    text = (ROOT / "docs/PROTOCOL_V2.md").read_text(encoding="utf-8")
    table = pd.read_csv(RESULTS / "decision_probabilities.csv")
    table = table[table["near_far_shift"].str.startswith("fixed") & table["margin"].str.startswith("half") & table["percent_truly_explained"].ne(-50)]
    names = ["over-explained", "explained", "partly explained", "not explained", "inconclusive"]
    for _, row in table.iterrows():
        cells = [f"**{100 * row[n]:.0f}%**" if row["most_likely"] == n else f"{100 * row[n]:.0f}%" for n in names]
        assert f"| {row['dataset']} | {row['spread']} | {row['healthy_difference']:+.3f} ({row['percent_truly_explained']}%) | {' | '.join(cells)} |" in text
    for row in pd.read_csv(RESULTS / "synthetic_dry_run.csv").itertuples():
        assert f"| {row.residual:+.3f} ({row.residual_low:+.3f} to {row.residual_high:+.3f}) | {row.tumor_ratio:.2f} | {row.final_outcome} | {row.raw_outcome} | {row.overall_outcome} |" in text
    primary = table[table["dataset"].str.contains("primary")]
    falling = primary[primary["percent_truly_explained"].lt(0)]
    assert len(falling) == 6 and falling["most_likely"].eq("not explained").all()
    middle = falling[falling["spread"].eq("middle")].set_index("healthy_difference")["not explained"]
    assert (round(100 * middle[-0.010]), round(100 * middle[-0.019])) == (83, 98)
    assert all(part in text for part in ("-0.010 gives \"not explained\" in 83%", "-0.019 in 98%"))
    assert "83%" in (ROOT / "docs/STATE.md").read_text(encoding="utf-8")
    inflation = pd.read_csv(RESULTS / "anchor_inflation.csv").iloc[0]
    assert f"{inflation['same_half']:.3f} in the selecting half and {inflation['other_half']:.3f} in the other" in text and "1.019" in text
    primary = primary[primary["percent_truly_explained"].ge(0)]
    unclear = primary[primary["most_likely"].eq("inconclusive")]["inconclusive"]
    assert len(unclear) == 6 and (round(100 * unclear.min()), round(100 * unclear.max())) == (64, 98) and "64 to 98%" in text
    middle = pd.read_csv(RESULTS / "required_healthy_difference.csv").set_index(["dataset", "spread"]).loc[("GSE66407 (primary)", "middle")]
    assert (middle["not_explained_up_to"], round(middle["explained_from"], 3)) == (-0.003, 0.038)
    stored = pd.read_csv(ROOT / "results/phase_iv/comparison_results.csv")
    stored = stored[stored["comparison"].eq("near_vs_far_rectum")].set_index("signature")
    for name, share in (("stress_genes", 75), ("sampling_depth_genes", 56)):
        row = stored.loc[name]
        assert f"{row['mean_difference']:+.3f} ({row['ci_low']:.3f} to {row['ci_high']:.3f}), with {share}%" in text and round(100 * row["coverage"]) == share


def test_frozen_files_are_unchanged(code):
    """The data files are not in the repository; the programs compare them before they open anything."""
    run, stored = code["run"], json.loads((RESULTS / "FREEZE.json").read_text(encoding="utf-8"))
    assert set(stored["files"]) == set(run.bound_files()) and set(stored["data"]) == set(code["freeze"].SOURCES)
    amended = {run.REPLY} if (RESULTS / "FREEZE_REPLY.json").exists() else set()
    assert [name for name, digest in stored["files"].items() if name not in amended and run.sha256(ROOT / name) != digest] == []
    assert len(stored["commit_of_the_frozen_files"]) == 40 and all(len(entry["content_sha256"]) == 64 for entry in stored["data"].values())


OSF_QUESTIONS = ("Title", "Description", "Contributors", "License", "Subject", "Tags", "Research questions", "Hypotheses", "Datasets used", "Data availability",
                 "Data access", "Data identifiers", "Access date", "Data collection procedures", "Codebook", "Codebook documentation", "Manipulated variables",
                 "Manipulated variables documentation", "Measured variables", "Missing data", "Unit of analysis", "Statistical outliers", "Sampling weights",
                 "Prior Publication/Dissemination", "Prior knowledge", "Statistical models", "Effect size", "Statistical power", "Inference criteria",
                 "Assumption Violation/Model Non-Convergence", "Reliability and Robustness Testing", "Exploratory analysis")


def test_registration_text_is_complete_and_names_the_freeze(code):
    text = (ROOT / "docs/REGISTRATION.md").read_text(encoding="utf-8")
    stored = json.loads((RESULTS / "FREEZE.json").read_text(encoding="utf-8"))
    assert code["run"].sha256(RESULTS / "FREEZE.json") in text and stored["commit_of_the_frozen_files"] in text
    assert f"{len(stored['files'])} files and {len(stored['data'])} data files" in text
    answers = dict(re.findall(r"^### (.+?)\n(.+?)(?=\n##|\Z)", text, re.M | re.S))
    assert tuple(answers) == OSF_QUESTIONS and all(answer.strip() for answer in answers.values())
    assert "[OWNER" not in text                                                           # every field of the owner is filled in
    for dataset in {"GSE90627", "GSE66407", "SRP068609", "GSE319878", "GSE44076", "GSE37175"}:
        assert dataset in answers["Datasets used"] and dataset in answers["Access date"] and dataset in answers["Data identifiers"]
    assert "GSE90627 and GSE37175: first analyzed on 6 December 2026" in answers["Access date"]
    for part in ("NOT BLIND AND IS POST HOC", "+0.0351 (standard error 0.0072, 32 patients)", "would NOT confirm field cancerization", "0.0175", "83%", "98%"):
        assert part in text
    assert "@" not in text                                                                # no mail address
    assert "deposited on Zenodo" in text and "osf.io" not in text


@pytest.mark.parametrize("text", [
    "", "\n", "TODO\n", "<link>\n", "https://doi.org/10.5281/zenodo.\n", "https://doi.org/10.5281/zenodo.XXXXXXXX\n", "https://doi.org/10.5281/zenodo.<digits>\n",
    "https://doi.org/10.5281/zenodo.NUMBER\n", "https://doi.org/10.5281/zenodo.1234567\n", "https://doi.org/10.5281/zenodo.12345678\n",
    "https://doi.org/10.5281/zenodo.00000000\n", "https://doi.org/10.5281/zenodo.99999999\n", "https://doi.org/10.5281/zenodo.01827364\n",                 # placeholders
    "https://osf.io/7kq3d\n", "https://doi.org/10.17605/OSF.IO/7KQ3D\n",                                                                                # OSF
    f"{DOI} \n", f" {DOI}\n", f"{DOI}\n\n", f"{DOI}\n{DOI}\n", f"see {DOI}\n", f"{DOI}.\n", f"{DOI}/\n", f"{DOI}v1\n", f"# {DOI}\n",                   # extra text
    "http://doi.org/10.5281/zenodo.18273645\n", "https://zenodo.org/records/18273645\n", "10.5281/zenodo.18273645\n", "https://doi.org/10.5072/zenodo.18273645\n",
    "https://doi.org/10.5281/zenodo.१८२७३६४५\n", "https://doiXorg/10.5281/zenodo.18273645\n", "https://doi.org/10.5281/ZENODO.18273645\n"])
def test_the_lock_refuses_everything_but_one_complete_doi(code, text):
    assert not code["run"].is_registration_link(text)


def test_the_lock_accepts_a_complete_doi(code):
    """Also fails if the stored REGISTRATION.txt holds anything else. Run it after the DOI is stored and before run.py."""
    accepts = code["run"].is_registration_link
    assert accepts(DOI) and accepts(f"{DOI}\n")
    stored = RESULTS / "REGISTRATION.txt"
    assert not stored.exists() or accepts(stored.read_text(encoding="utf-8"))


def test_zenodo_package_matches_the_stored_files():
    """The zip is not in the repository, so only its entry is checked."""
    folder = ROOT / "reports/zenodo_package"
    table = pd.read_csv(folder / "checksums.csv").set_index("file")
    sources = {"REGISTRATION.pdf": folder / "REGISTRATION.pdf", "PROTOCOL_V2.md": ROOT / "docs/PROTOCOL_V2.md", "FREEZE.json": RESULTS / "FREEZE.json"}
    for name, path in sources.items():
        content, row = path.read_bytes(), table.loc[name]
        assert (row["bytes"], row["sha256"], row["md5"]) == (len(content), hashlib.sha256(content).hexdigest(), hashlib.md5(content).hexdigest())
    archive, = set(table.index) - set(sources)
    account, text = (path.read_text(encoding="utf-8") for path in (folder / "README.md", ROOT / "docs/REGISTRATION.md"))
    commit = re.search(r"Commit that added the freeze: ([0-9a-f]{40})\.", text)[1]
    assert archive == f"colorectal-field-cancerization_{commit[:7]}.zip" and account.count(commit) == 2
    assert table.loc["FREEZE.json", "sha256"] in account and "@" not in account


def test_second_freeze_changed_only_the_registry_and_the_wording(code):
    """The registry changed before any data were opened. The data and every other frozen file are those of the first freeze."""
    first, second = (json.loads((RESULTS / name).read_text(encoding="utf-8")) for name in ("FREEZE_2027-01-01.json", "FREEZE.json"))
    assert code["run"].sha256(RESULTS / "FREEZE_2027-01-01.json") == "7fc569527cb6b84dd99a140c46cd6dfb94f7d9c7d25ff34ed82b60f79ab59b1c"
    assert second["data"] == first["data"] and set(second["files"]) == set(first["files"])
    changed = {name for name, digest in second["files"].items() if digest != first["files"][name]}
    assert changed == {"docs/PROTOCOL_V2.md", "experiments/protocol_v2/config.yaml", "experiments/protocol_v2/run.py"}


def test_scripts_of_the_format_test_are_kept_as_they_ran(code):
    folder = ROOT / "reports/protocol_v2_format_test"
    account = (folder / "README.md").read_text(encoding="utf-8")
    scripts = sorted(folder.glob("*.py"))
    assert len(scripts) == 4 and all(code["run"].sha256(script) in account for script in scripts)


def test_no_result_exists_before_the_registration():
    text = (ROOT / "docs/PROTOCOL_V2.md").read_text(encoding="utf-8")
    assert "only if `results/protocol_v2/FREEZE.json` exists" in text
    if not all((RESULTS / name).exists() for name in ("FREEZE.json", "REGISTRATION.txt", "OPENED.json")):
        assert not any((RESULTS / name).exists() for name in ("h1_residual.csv", "h1_people.csv", "marker_direction.csv", "h2_enrichment.csv"))
    for word in ("Over-explained.", "Explained.", "Partly explained.", "Not explained.", "Inconclusive."):      # one prepared sentence for each outcome
        assert f'**{word}** "' in text
    assert "not** a confirmation of H3" in text and "F13" in text and "**Post hoc.**" in text
