"""Build the PLOS ONE submission files from the generated manuscript sections.

Run scripts/build_manuscript_outputs.py first. Needs pandoc, LibreOffice, python-docx and Pillow, which are
not part of the locked analysis environment. Text marked [[...]] in config/plos_one needs the author's
confirmation. It is highlighted in the drafts, and --final refuses to build while any is left.
"""
from __future__ import annotations

import argparse
import csv
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT, CONFIG, FIGURES = ROOT / "manuscript", ROOT / "config/plos_one", ROOT / "results/figures"
GENES = ("CEMIP", "CLC", "DYNC1H1", "EGR1", "ETV4", "FOS", "FOSB", "FOXQ1", "HOXB13", "HOXD8", "HOXD13", "PRAC1",
         "SNORA12", "VIP")


def section(name: str) -> str:
    return (MANUSCRIPT / f"{name}.md").read_text(encoding="utf-8").strip()


def config(name: str) -> str:
    return (CONFIG / f"{name}.md").read_text(encoding="utf-8").strip()


def demote(text: str) -> str:
    return re.sub(r"^#", "##", text, flags=re.M)


def italic_genes(text: str) -> str:
    return re.sub(rf"(?<![\w*`/])({'|'.join(GENES)})(?![\w*`])", r"*\1*", text)


def citation_keys(references: str) -> dict[str, int]:
    """Map the keys used in config/plos_one to the numbers of the generated reference list."""
    first_author = {"sanz": "Sanz-Pamplona", "balounova": "Balounova", "kanth": "Kanth", "guo": "Guo H, Zeng",
                    "skrzypczak": "Skrzypczak"}
    return {key: int(re.search(rf"^(\d+)\. {name}", references, re.M)[1]) for key, name in first_author.items()}


def cite(text: str, keys: dict[str, int]) -> str:
    return re.sub(r"\[@(\w+)\]", lambda match: f"[{keys[match[1]]}]", text)


def literal_list(lines: list[str]) -> str:
    """Keep the printed numbers, because Word would renumber a list that skips some."""
    return "\n\n".join(re.sub(r"^(\d+)\.", r"\1\\.", line) for line in lines)


def legends() -> tuple[dict[int, str], list[tuple[str, str, list[str]]]]:
    main, supplementary = section("figure_legends").split("## Supplementary figures")
    captions = {}
    for block in re.split(r"\n(?=\*\*Figure \d)", main)[1:]:
        text = re.sub(r"\s+File: `\w+`\.", "", block).strip()
        captions[int(re.match(r"\*\*Figure (\d+)", text)[1])] = text.replace("**Figure ", "**Fig ", 1)
    extra = []
    for block in re.split(r"\n(?=\*\*Figure S\d)", supplementary)[1:]:
        files = re.findall(r"`(\w+)`", " ".join(re.findall(r"Files?: (.*)", block, re.S)))
        text = re.sub(r"\s*Files?: .*", "", block, flags=re.S).strip()
        extra.append((re.match(r"\*\*Figure (S\d+)", text)[1], text, files))
    return captions, extra


def figure_sources(captions: str) -> list[str]:
    return re.findall(r"File: `(\w+)`", captions.split("## Supplementary figures")[0])


def place_captions(text: str, captions: dict[int, str], images: list[str] | None) -> str:
    """Put each caption after the first paragraph that cites its figure."""
    paragraphs, done, result = text.split("\n\n"), set(), []
    for paragraph in paragraphs:
        result.append(paragraph)
        for number in sorted(captions):
            if number not in done and re.search(rf"Fig {number}(?!\d)", paragraph):
                done.add(number)
                if images:
                    result.append(f"![]({FIGURES / images[number - 1]}.png){{width=16.5cm}}")
                result.append(captions[number])
    if done != set(captions):
        raise ValueError(f"Figures never cited: {set(captions) - done}")
    return "\n\n".join(result)


def manuscript(reading: bool) -> str:
    title, author, affiliation, contact = section("title_page").split("\n\n")[:4]
    references = section("references")
    keys = citation_keys(references)
    captions, _ = legends()
    methods = section("methods").replace("# Methods", "# Materials and methods", 1)
    methods += "\n\n" + cite(config("ethics"), keys) + "\n\n" + config("ai_use")
    body = "\n\n".join([
        section("introduction"), methods, section("results"), section("discussion"), demote(section("limitations")),
        section("conclusion").replace("# Conclusion", "# Conclusions", 1), section("data_and_code_availability"),
        section("acknowledgments"),
    ])
    body = body.replace("supplementary methods", "S1 Appendix")
    body = re.sub(r"\bFigure (\d)", r"Fig \1", body)
    body = place_captions(italic_genes(body), {n: italic_genes(c) for n, c in captions.items()},
                          figure_sources(section("figure_legends")) if reading else None)
    cited = {int(n) for group in re.findall(r"\[(\d+(?:, \d+)*)\]", body) for n in group.split(", ")}
    listed = [line for line in references.splitlines() if re.match(r"\d+\. ", line)
              and int(line.split(".")[0]) in cited]
    if [int(line.split(".")[0]) for line in listed] != list(range(1, len(cited) + 1)):
        raise ValueError("The article must cite an unbroken run of references")
    supporting = [
        "**S1 Appendix. Supplementary methods, results and figures.** Full account of the first-stage analysis, "
        f"with Figures S1 to S{len(legends()[1])}.",
        "**S2 Appendix. TRIPOD+AI checklist.** Where each reporting item is addressed, and what is not reported.",
    ]
    place = "[[ADD: city and country]]"
    return "\n\n".join([
        title, f"{author}^1\\*^", f"^1^ {affiliation}, {place}", "\\* " + contact, "\\newpage",
        section("abstract"), "\\newpage", body, "# References", literal_list(listed),
        "# Supporting information", *supporting,
    ])


def supplement() -> str:
    text = re.sub(r"^# Supplementary materials", "# S1 Appendix. Supplementary methods, results and figures",
                  section("supplementary_materials"))
    numbers = {int(n) for group in re.findall(r"\[(\d+(?:, \d+)*)\]", text) for n in group.split(", ")}
    listed = [line for line in section("references").splitlines()
              if re.match(r"\d+\. ", line) and int(line.split(".")[0]) in numbers]
    figures = []
    for _, caption, files in legends()[1]:
        if not files:
            raise ValueError(f"No image named in the legend: {caption[:60]}")
        size = "" if len(files) == 1 else "{width=8.8cm}"
        figures += [" ".join(f"![]({FIGURES / name}.png){size}" for name in files), italic_genes(caption)]
    return "\n\n".join([
        text.split("\n", 1)[0], "Supporting information for: " + section("title_page").split("\n")[0].lstrip("# "),
        italic_genes(text.split("\n", 1)[1]), "## Supplementary figures", *figures,
        "## References", "Numbers are those of the main article; later numbers are cited only here.",
        literal_list(listed),
    ])


def checklist() -> str:
    rows = list(csv.DictReader((CONFIG / "tripod_ai.csv").open(encoding="utf-8")))
    table = [f"| {r['item']} | {r['topic']}: {r['requirement'][0].lower() + r['requirement'][1:]} | {r['where']} | "
             f"{r['comment']} |" for r in rows]
    return "\n".join([
        "# S2 Appendix. TRIPOD+AI checklist", "",
        "Items follow Collins GS et al. BMJ 2024;385:e078378, shortened. The study proposes no prediction model for "
        "use: its models serve to show confounding and as technical benchmarks. Section names refer to the article "
        "or to S1 Appendix. A dash means that the item is not addressed there.", "",
        "| Item | Requirement | Where | Comment |", "|---|---|---|---|", *table,
    ])


def form() -> str:
    title, short = section("title_page").split("\n")[0].lstrip("# "), section("title_page").split("Running title: ")[1]
    if len(title) > 250 or len(short) > 100:
        raise ValueError("Title too long for PLOS ONE")
    return config("submission_form").format(
        title=title, short_title=short, keywords=section("keywords").split("\n\n", 1)[1],
        availability=section("data_and_code_availability").split("\n\n", 1)[1])


def highlight(document) -> int:
    """Turn [[...]] into highlighted text and return how many were found."""
    from docx.enum.text import WD_COLOR_INDEX

    count = 0
    for paragraph in document.paragraphs:
        while "[[" in "".join(run.text for run in paragraph.runs):
            count += 1
            inside = False
            for run in list(paragraph.runs):
                if inside or "[[" in run.text:
                    before, start, after = run.text.partition("[[") if not inside else ("", "", run.text)
                    marked, end, rest = after.partition("]]")
                    run.text = before
                    new = paragraph.add_run("[" * bool(start) + marked + "]" * bool(end))
                    new.font.highlight_color = WD_COLOR_INDEX.YELLOW
                    new.italic = run.italic
                    run._r.addnext(new._r)
                    if rest:
                        tail = paragraph.add_run(rest)
                        tail.italic = run.italic
                        new._r.addnext(tail._r)
                    inside = not end
                    if end:
                        break
            else:
                raise ValueError(f"Unclosed marker: {paragraph.text[:80]}")
    return count


def write_docx(markdown: str, path: Path, submission: bool = False, landscape: bool = False,
               margin: float = 2.2) -> int:
    from docx import Document
    from docx.enum.section import WD_ORIENT
    from docx.enum.text import WD_LINE_SPACING, WD_PARAGRAPH_ALIGNMENT
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Cm, Pt, RGBColor

    markdown = markdown.replace(">=", "≥").replace("<=", "≤")
    markdown = re.sub(r"(?<=\d\.\d{3})-(?=\d\.\d{3})", "\N{EN DASH}", markdown)
    markdown = re.sub(r"(?<![\w.;:/()-])-(?=\d)|(?<=\()-(?=\d)", "\N{MINUS SIGN}", markdown)
    markdown = markdown.replace("\\newpage", '```{=openxml}\n<w:p><w:r><w:br w:type="page"/></w:r></w:p>\n```')
    subprocess.run(["pandoc", "-f", "markdown-implicit_figures-smart", "-t", "docx", "-o", str(path)],
                   input=markdown.encode(), check=True)
    document = Document(path)
    size = 12 if submission else 10.5
    for style in document.styles:
        if style.type != 1:
            continue
        style.font.name = "Times New Roman"
        fonts = style.element.get_or_add_rPr().get_or_add_rFonts()
        for attribute in list(fonts.attrib):
            if "Theme" in attribute:
                del fonts.attrib[attribute]
        for name in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
            fonts.set(qn(name), "Times New Roman")
        if style.name.startswith("Heading"):
            level = int(style.name[-1])
            style.font.size, style.font.color.rgb, style.font.bold = Pt(max(18 - 2 * level, size)), RGBColor(0, 0, 0), True
            style.font.italic = False
            style.paragraph_format.space_before, style.paragraph_format.space_after = Pt(12), Pt(4)
        elif style.name in ("Normal", "Body Text", "First Paragraph", "Compact"):
            style.font.size = Pt(size)
            style.paragraph_format.line_spacing_rule = (
                WD_LINE_SPACING.DOUBLE if submission else WD_LINE_SPACING.SINGLE)
            style.paragraph_format.space_before, style.paragraph_format.space_after = Pt(0), Pt(6)
    page = document.sections[0]
    page.page_width, page.page_height = (Cm(29.7), Cm(21)) if landscape else (Cm(21), Cm(29.7))
    page.orientation = WD_ORIENT.LANDSCAPE if landscape else WD_ORIENT.PORTRAIT
    page.left_margin = page.right_margin = page.top_margin = page.bottom_margin = Cm(margin)
    if submission:
        lines = OxmlElement("w:lnNumType")
        lines.set(qn("w:countBy"), "1")
        lines.set(qn("w:restart"), "continuous")
        page._sectPr.insert_element_before(lines, "w:pgNumType", "w:cols", "w:docGrid")
    footer = page.footer.paragraphs[0]
    footer.alignment = WD_PARAGRAPH_ALIGNMENT.CENTER
    footer._p.get_or_add_pPr().insert_element_before(OxmlElement("w:suppressLineNumbers"), "w:jc")
    for kind, text in (("begin", None), (None, "PAGE"), ("end", None)):
        run = footer.add_run()
        if kind:
            element = OxmlElement("w:fldChar")
            element.set(qn("w:fldCharType"), kind)
        else:
            element = OxmlElement("w:instrText")
            element.text = text
        run._r.append(element)
    usable = page.page_width - page.left_margin - page.right_margin
    for table in document.tables:
        format_table(table, usable)
    for shape in document.inline_shapes:
        for side in ("distT", "distB", "distL", "distR"):
            shape._inline.set(side, "0")
        ratio = min(usable / shape.width, Cm(19) / shape.height, 1)
        shape.width, shape.height = int(shape.width * ratio), int(shape.height * ratio)
    for paragraph in document.paragraphs:
        if paragraph._p.findall(".//" + qn("w:drawing")) or paragraph.text.startswith(("Table ",)):
            paragraph.paragraph_format.keep_with_next = True
    count = highlight(document)
    document.core_properties.author = "Qurbanəli Feyzullayev"
    document.core_properties.title = path.stem.replace("_", " ")
    document.save(path)
    return count


def format_table(table, usable: int) -> None:
    from docx.enum.text import WD_LINE_SPACING
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Pt

    table.autofit = False
    weights = []
    for column in table.columns:
        texts = [cell.text for cell in column.cells]
        longest_word = max((len(word) for text in texts for word in text.split()), default=1)
        weights.append(max(longest_word * 1.15 + 2.5, min(max(map(len, texts)), 60) ** 0.75 * 1.4))
    widths = [int(usable * weight / sum(weights)) for weight in weights]
    for column, width in zip(table.columns, widths, strict=True):
        column.width = width
        for cell in column.cells:
            cell.width = width
            for paragraph in cell.paragraphs:
                paragraph.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
                paragraph.paragraph_format.space_after = Pt(1)
                for run in paragraph.runs:
                    run.font.size = Pt(8.5)
    properties = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for edge in ("top", "bottom", "insideH"):
        element = OxmlElement(f"w:{edge}")
        for key, value in (("val", "single"), ("sz", "4"), ("space", "0"), ("color", "808080")):
            element.set(qn(f"w:{key}"), value)
        borders.append(element)
    properties.append(borders)
    for index, row in enumerate(table.rows):
        flags = row._tr.get_or_add_trPr()
        flags.append(OxmlElement("w:cantSplit"))
        if index == 0:
            flags.append(OxmlElement("w:tblHeader"))
            for cell in row.cells:
                for run in (run for paragraph in cell.paragraphs for run in paragraph.runs):
                    run.font.bold = True


def write_figures(output: Path) -> None:
    from PIL import Image

    for number, name in enumerate(figure_sources(section("figure_legends")), 1):
        image = Image.open(FIGURES / f"{name}.png").convert("RGB")
        if not (789 <= image.width <= 2250 and image.height <= 2625):
            raise ValueError(f"{name} is outside the PLOS ONE size limits: {image.size}")
        image.save(output / f"Fig{number}.tif", compression="tiff_lzw", dpi=(300, 300))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "dist/plos_one")
    parser.add_argument("--final", action="store_true", help="fail while confirmations are missing")
    parser.add_argument("--extra", type=Path, nargs="*", default=[], help="more Markdown files, such as a letter")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    words = len(re.sub(r"^#.*$", "", section("abstract"), flags=re.M).split())
    short = len(config("conference_abstract").split("\n\n", 2)[2].replace("**", "").split())
    if words > 300 or short > 250:
        raise ValueError(f"Abstract too long: {words} and {short} words")
    documents = {
        "Manuscript": (manuscript(False), {"submission": True}),
        "Manuscript_with_figures": (manuscript(True), {}),
        "S1_Appendix": (supplement(), {"margin": 1.5}),
        "S2_Appendix": (checklist(), {"landscape": True}),
        "Submission_form_answers": (form(), {}),
        "Conference_abstract": (config("conference_abstract"), {}),
        **{path.stem: (path.read_text(encoding="utf-8"), {}) for path in args.extra},
    }
    missing = {name: write_docx(text, output / f"{name}.docx", **options)
               for name, (text, options) in documents.items()}
    if args.final and any(missing.values()):
        raise SystemExit(f"Confirmations still missing: {missing}")
    write_figures(output)
    subprocess.run(["soffice", "--headless", "--convert-to", "pdf", "--outdir", str(output),
                    *(str(output / f"{name}.docx") for name in documents)], check=True, capture_output=True)
    print(f"Abstract {words} words, conference abstract {short} words. To confirm: {missing}")


if __name__ == "__main__":
    main()
