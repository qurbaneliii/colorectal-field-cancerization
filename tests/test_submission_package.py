"""The PLOS ONE package keeps the journal limits and the numbers of the generated manuscript."""
import csv
import re
from pathlib import Path

from scripts import build_submission_package as package


def words(text: str) -> int:
    return len(re.sub(r"^#.*$|\*\*", "", text, flags=re.M).split())


def test_article_has_every_section_figure_and_cited_reference():
    text = package.manuscript(reading=False)
    headings = re.findall(r"^# (.*)", text, re.M)
    assert headings[1:] == ["Abstract", "Introduction", "Materials and methods", "Results", "Discussion", "Conclusions",
                            "Data and code availability", "Acknowledgments", "References", "Supporting information"]
    assert [text.count(f"**Fig {n}.") for n in (1, 2, 3)] == [1, 1, 1]
    assert "Funding" not in text and "competing interests" not in text and "File: `" not in text
    assert words(package.section("abstract")) <= 300


def test_supplement_shows_an_image_for_every_figure_and_keeps_reference_numbers(root: Path):
    text = package.supplement()
    captions = re.findall(r"\*\*Figure S(\d+)\.", text)
    assert captions == [str(n) for n in range(1, 22)]
    assert all(Path(name).is_file() for name in re.findall(r"!\[\]\(([^)]+)\)", text))
    references = (root / "manuscript/references.md").read_text(encoding="utf-8")
    for number, start in re.findall(r"^(\d+)\\\. (.{40})", text, re.M):
        assert f"{number}. {start}" in references


def test_checklist_covers_all_tripod_ai_items(root: Path):
    with (root / "config/plos_one/tripod_ai.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == len({row["item"] for row in rows}) == 52
    assert all(row["comment"] for row in rows if row["where"] == "-")
    headings = set(re.findall(r"^#+ (.*)", (root / "manuscript/manuscript.md").read_text(encoding="utf-8"), re.M))
    for row in rows:
        for part in re.findall(r"(?:S1 Appendix|Results|Discussion): ([^;(]+)", row["where"]):
            assert part.split(" and Figure")[0].strip() in headings, part


def test_conference_abstract_repeats_the_published_numbers():
    text = package.config("conference_abstract")
    assert words(text.split("\n\n", 2)[2]) <= 250
    known = package.section("abstract")
    for number in re.findall(r"[+-]?\d\.\d{3}", text):
        assert number in known, number


def test_open_confirmations_are_marked_in_the_declarations():
    drafts = [package.config(name) for name in ("ethics", "ai_use", "submission_form")]
    assert all(text.count("[[") == text.count("]]") for text in drafts)
    assert package.form()
