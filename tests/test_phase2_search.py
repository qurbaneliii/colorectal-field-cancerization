"""The Phase 2 screening tables must be complete, and the counts in the text must match them."""
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "results/search_2027"
TEXT = (ROOT / "docs/PHASE2_SEARCH.md").read_text(encoding="utf-8")


def read(name: str) -> pd.DataFrame:
    return pd.read_csv(FOLDER / name, dtype=str, keep_default_na=False)


@pytest.fixture(scope="module")
def search():
    """Import by path only for this module."""
    before = list(sys.path)
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import search_literature
    finally:
        sys.path[:] = before
    return search_literature


def test_every_record_has_one_decision_and_a_reason(search):
    search.check()
    other = read("other_sources.csv")
    assert other["record"].is_unique
    assert other["decision"].isin(search.DECISIONS).all() and other["reason"].ne("").all()


def test_a_record_without_a_reason_is_caught(search, tmp_path, monkeypatch):
    for name in ("queries.csv", "pubmed_screening.csv", "geo_screening.csv"):
        table = read(name)
        if name == "geo_screening.csv":
            table.loc[3, "reason"] = ""
        table.to_csv(tmp_path / name, index=False)
    monkeypatch.setattr(search, "FOLDER", tmp_path)
    with pytest.raises(SystemExit, match="1 records have no decision or no reason"):
        search.check()


def test_stored_queries_are_the_queries_in_the_script(search):
    log = read("queries.csv").set_index("query")["text"]
    assert log.to_dict() == {name: " ".join(query.split()) for name, (_, query) in search.QUERIES.items()}


@pytest.mark.parametrize("label, name", [("PubMed, three queries", "pubmed_screening.csv"),
                                         ("GEO, three queries", "geo_screening.csv"),
                                         ("Other routes", "other_sources.csv"),
                                         ("Second search, nine queries", "second_screening.csv")])
def test_counts_in_the_text_match_the_tables(label, name):
    row = next(line for line in TEXT.splitlines() if line.startswith(f"| {label}"))
    stated = [int(cell.replace(",", "")) for cell in row.strip("| ").split(" | ")[1:]]
    found = read(name)["decision"].value_counts()
    assert stated == [int(found.sum()), *(int(found.get(key, 0)) for key in ("include", "background", "exclude"))]


def test_uses_in_the_text_match_the_included_records():
    use = {}
    for name in ("pubmed_screening.csv", "geo_screening.csv"):
        table = read(name)
        use[name] = table.loc[table["decision"].eq("include"), "reason"].str[0].value_counts()
    papers, series = use.values()
    assert (f"{papers['F']} on mucosa near tumors, {papers['P']} on procurement, {papers['S']} on bowel segments"
            in " ".join(TEXT.split()))
    assert f"Included series: {series['S']}, {series['P']} and {series['F']}" in " ".join(TEXT.split())


def test_every_dataset_has_all_fields_and_the_named_ones_are_there():
    table = read("datasets.csv")
    assert f"all {len(table)} entries" in TEXT
    assert table["dataset"].is_unique and table.ne("").all(axis=None)
    names = " ".join(table.loc[table["named_by_owner"].eq("yes"), "dataset"])
    for needed in ("GSE9254", "SRP068609", "GSE76987", "GSE44076", "BarcUVa-Seq", "GSE37175", "reference 5"):
        assert needed in names
    included = read("geo_screening.csv").query("decision == 'include'")["record"]
    assert all(" ".join(table["dataset"]).count(record) for record in included)


def test_second_search_is_logged_and_its_new_series_are_evaluated(search):
    log = read("second_queries.csv").set_index("query")["text"]
    assert log.to_dict() == {name: " ".join(query.split()) for name, (_, query) in search.SECOND.items()}
    table = read("second_screening.csv")
    new = table[table["decision"].eq("include") & table["first_search"].eq("no") & table["source"].isin(["gds", "arrayexpress"])]
    datasets = " ".join(read("datasets.csv")["dataset"])
    assert len(new) == 5 and all(record in datasets for record in new["record"])


def test_an_open_decision_in_the_second_search_is_caught(search, tmp_path, monkeypatch):
    read("second_queries.csv").to_csv(tmp_path / "second_queries.csv", index=False)
    table = read("second_screening.csv")
    table.loc[5, "decision"] = ""
    table.to_csv(tmp_path / "second_screening.csv", index=False)
    monkeypatch.setattr(search, "FOLDER", tmp_path)
    with pytest.raises(SystemExit, match="1 records have no decision or no reason"):
        search.check_second()


def test_marker_evidence_keeps_the_three_comparisons_apart():
    table = read("marker_evidence.csv")
    assert table.ne("").all(axis=None)
    assert set(table["comparison"]) == {"right vs left colon", "sigmoid vs rectum", "upper vs lower rectum"}
    sources = table["source"].str.extract(r"^((?:PMC|PMID |doi )[^ ,]+)")[0]
    assert sources.notna().all()
    assert (len(table), sources.nunique()) == (15, 12) and "Fifteen results from twelve sources" in TEXT
    # The direction of HOXD genes between sigmoid and rectum must be shown from both sides.
    pair = table[table["comparison"].eq("sigmoid vs rectum") & table["genes"].str.contains("HOXD")]
    assert set(pair["higher_in"]) == {"sigmoid", "rectum"}


def test_expected_precision_is_reproducible_and_matches_the_text():
    before = list(sys.path)
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import expected_precision as precision
    finally:
        sys.path[:] = before
    stored = pd.read_csv(FOLDER / "expected_precision.csv")
    pd.testing.assert_frame_equal(precision.table(), stored, atol=1e-4, check_dtype=False)
    contrasts = {"Sigmoid, rectum": "sigmoid vs rectum", "Left colon, rectum": "left colon vs rectum",
                 "Right colon, rectum": "right colon or cecum vs rectum", "Right, left colon": "right vs left colon"}
    rows = [line.strip("| ").split(" | ") for line in TEXT.splitlines() if line.startswith("| ") and line.count(" | ") == 5]
    rows = [cells for cells in rows if cells[0] in contrasts]
    assert len(rows) == 11
    for contrast, name, _, widths, detectable, _ in rows:
        match = stored[stored["contrast"].eq(contrasts[contrast])]
        name = "together" if "together" in name else re.search(r"(GSE|SRP)\d+", name)[0]
        match = match[match["dataset"].str.contains(name) & (match["dataset"].str.contains("together") == (name == "together"))]
        assert len(match) == 1
        row = match.iloc[0]
        assert widths == ", ".join(f"{row[f'half_width_{level}']:.4f}" for level in ("low", "middle", "high"))
        assert detectable == f"{row['detectable_middle']:.4f}"
    small = stored.set_index("dataset").loc["GSE9254"]
    assert small["separates_0_from_shift"] == "no"
    # By hand: 14 pairs, spread 1: t(0.975, 13) / sqrt(14) = 2.1604 / 3.7417
    assert precision.half_width(1.0, 14, None)[2] == pytest.approx(0.5774, abs=1e-4)


def test_residual_precision_is_reproducible_and_limits_h1(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    import expected_precision as precision
    stored = pd.read_csv(FOLDER / "expected_residual_precision.csv")
    pd.testing.assert_frame_equal(precision.residual_table(), stored, atol=1e-4, check_dtype=False)
    levels = ("low", "middle", "high")
    lines = TEXT[TEXT.index("### Precision of the residual"):].splitlines()
    shown = [line.strip("| ").split(" | ")[3] for line in lines if line.startswith(("| Known exactly", "| Rectum against"))]
    assert shown == [", ".join(f"{row[f'half_width_{level}']:.4f}" for level in levels) for _, row in stored.iterrows()]
    # The owner's independent values, normal quantile.
    owner = {"GSE66407": (0.016, 0.020, 0.026), "SRP068609, epithelium": (0.016, 0.019, 0.024),
             "GSE66407 and SRP068609 together": (0.015, 0.017, 0.020), "GSE319878": (0.014, 0.015, 0.017)}
    for dataset, values in owner.items():
        row = stored.set_index("dataset").loc[dataset]
        assert all(abs(row[f"half_width_normal_{level}"] - value) < 0.001 for level, value in zip(levels, values, strict=True))
    # By hand for 14 pairs and the middle spread: 1.96 * sqrt(0.0072126**2 + 0.0268089**2 / 14) = 0.0199
    assert stored.set_index("dataset").loc["GSE66407", "half_width_normal_middle"] == pytest.approx(0.0199, abs=1e-4)
    # No healthy dataset can push the interval below the floor set by GSE90627.
    assert stored[[f"half_width_{level}" for level in levels]].min(axis=None) == stored.loc[0, "half_width_low"]
    for path in ("docs/PHASE2_SEARCH.md", "docs/STATE.md", "docs/FINDINGS.md"):
        text = (ROOT / path).read_text(encoding="utf-8")
        assert "**H1 can be tested with open data" not in text and "**H1** can be tested with open data" not in text


def test_only_titles_and_identifiers_are_stored():
    """Abstracts belong to their publishers, and sample records can hold birth dates."""
    assert list(read("pubmed_screening.csv")) == ["record", "year", "title", "queries", "decision", "reason"]
    assert list(read("geo_screening.csv")) == ["record", "year", "samples", "title", "queries", "decision", "reason"]
    assert list(read("second_screening.csv")) == ["record", "source", "year", "title", "first_search", "queries", "decision", "reason"]
    for path in FOLDER.glob("*.csv"):
        assert not re.search(r"\b\d{1,2}/\d{1,2}/(19|20)\d{2}\b", path.read_text(encoding="utf-8")), path.name
