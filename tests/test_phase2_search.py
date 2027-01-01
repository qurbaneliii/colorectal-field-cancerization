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
                                         ("Other routes", "other_sources.csv")])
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


def test_only_titles_and_identifiers_are_stored():
    """Abstracts belong to their publishers, and sample records can hold birth dates."""
    assert list(read("pubmed_screening.csv")) == ["record", "year", "title", "queries", "decision", "reason"]
    assert list(read("geo_screening.csv")) == ["record", "year", "samples", "title", "queries", "decision", "reason"]
    for path in FOLDER.glob("*.csv"):
        assert not re.search(r"\b\d{1,2}/\d{1,2}/(19|20)\d{2}\b", path.read_text(encoding="utf-8")), path.name
