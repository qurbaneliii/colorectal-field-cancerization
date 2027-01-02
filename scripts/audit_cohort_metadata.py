"""Cohort audit from sample metadata only. No expression value is read.

fetch DIR   download the sample records (GEO "brief" view has no value table)
derive DIR  write samples.csv, counts.csv, overlap.csv and sources.csv
render      refresh the generated tables of docs/COHORT_AUDIT.md from those files and cohorts.csv

cohorts.csv is written by hand: one row per cohort, every field, from the cited records.

GSE161023 is taken from the stored sample table. Its left-colon outcome column is
dropped on reading and never counted.
"""

from __future__ import annotations

import collections
import csv
import gzip
import hashlib
import io
import re
import statistics
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/cohort_audit"
DOC = ROOT / "docs/COHORT_AUDIT.md"
RETRIEVED = "2027-01-02"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}&targ={}&form=text&view=brief"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TCGA = (
    "https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/tcga/"
    "metadata/{}/{}/tcga.tcga.{}.MD.gz"
)
SDRF = "https://www.ebi.ac.uk/biostudies/files/{0}/{0}.sdrf.txt"
GSE = (
    "GSE44076 GSE41258 GSE4107 GSE106582 GSE90627 GSE97689 GSE37175 GSE76987 GSE315715 GSE23194 "
    "GSE23011 GSE20916 GSE66407 GSE319878 GSE193677 GSE11223 GSE20881 GSE48634 GSE139179 "
    "GSE105074 GSE179285 GSE9254 GSE55258 GSE65114 GSE111889 GSE185224 GSE282122 GSE50746 "
    "GSE67106 GSE46513 GSE166427 GSE68468 GSE101764"
).split()
MTAB = ["E-MTAB-9658", "E-MTAB-5464", "E-MTAB-8803"]
COLUMNS = ["cohort", "sample", "donor", "arm", "group", "segment", "sex", "age"]
# arm: control = recorded as healthy, normal or control; patient = normal mucosa of a person
# with a lesion or an earlier cancer; other = lesion, other disease, other organ or cell line.


def get(url: str, data: bytes | None = None) -> bytes:
    for wait in (0, 3, 10, 30):
        time.sleep(wait + 0.4)
        try:
            with urllib.request.urlopen(url, data, timeout=120) as reply:
                return reply.read()
        except OSError as error:
            last = error
    raise SystemExit(f"{url}: {last}")


def fetch(folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    jobs = {f"{a}.{t}.txt": GEO.format(a, t) for a in GSE for t in ("self", "gsm")}
    jobs |= {f"{p}.MD.gz": TCGA.format(p[-2:], p, p) for p in ("COAD", "READ")}
    jobs |= {f"{a}.sdrf.txt": SDRF.format(a) for a in MTAB}
    for name, url in jobs.items():
        path = folder / name
        if not path.exists():
            body = get(url)
            if b"table_begin" in body:
                raise SystemExit(f"{name}: holds a data table, discarded")
            path.write_bytes(body)
    path = folder / "SRP068609.xml"
    if not path.exists():
        found = get(EUTILS + "esearch.fcgi?db=sra&retmax=1000&term=SRP068609").decode()
        query = {"db": "sra", "id": ",".join(re.findall(r"<Id>(\d+)</Id>", found))}
        query |= {"rettype": "full", "retmode": "xml"}
        path.write_bytes(get(EUTILS + "efetch.fcgi", urllib.parse.urlencode(query).encode()))


def geo(folder: Path, accession: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    text = (folder / f"{accession}.gsm.txt").read_text(encoding="utf-8", errors="replace")
    if "table_begin" in text:
        raise SystemExit(f"{accession}: holds a data table")
    for line in text.splitlines():
        if line.startswith("^SAMPLE"):
            rows.append({"gsm": line.split(" = ")[1]})
        elif rows and line.startswith("!Sample_"):
            key, _, value = line[8:].partition(" = ")
            if key == "characteristics_ch1":
                name, colon, rest = value.partition(":")
                key, value = (name.strip().lower(), rest.strip()) if colon else (key, value)
            elif key not in ("title", "source_name_ch1", "description"):
                continue
            rows[-1][key] = (rows[-1].get(key, "") + " ; " + value).strip(" ;")
    return rows


def first(pattern: str, text: str) -> str:
    match = re.search(pattern, text)
    return match.group(1) if match else ""


def parse_geo(accession: str, x: dict[str, str]) -> tuple[str, str, str, str, str, str]:
    """donor, arm, group, segment, sex, age, each as recorded."""
    title, source = x.get("title", ""), x.get("source_name_ch1", "")
    sex = x.get("sex") or x.get("gender") or x.get("demographics_gender") or ""
    age = x.get("age") or x.get("study_eligibility_age_at_endo") or x.get("age sample") or ""
    g = lambda *names: next((x[n] for n in names if x.get(n)), "")  # noqa: E731
    if accession == "GSE44076":
        group = g("sample type")
        arm = {"Mucosa": "control", "Normal": "patient"}.get(group, "other")
        return g("individual id"), arm, source, g("location"), sex, age
    if accession == "GSE41258":
        group = g("tissue") or "Cell line"
        arm = "patient" if group == "Normal Colon" else "other"
        donor = "no person" if group == "Cell line" else g("patient id")
        return donor, arm, group, g("anatomic location"), sex, age
    if accession == "GSE4107":
        arm = "control" if "healthy" in title else "patient"
        return title.split()[0], arm, title.split(" ", 1)[1].replace("’", "'"), "", sex, age
    if accession in ("GSE106582", "GSE101764"):
        arm = "patient" if g("tissue") == "mucosa" else "other"
        return g("patientid"), arm, g("tissue"), "", sex, age
    if accession == "GSE90627":
        group = title.rsplit("_", 1)[0]
        arm = "other" if "Cancer" in group else "patient"
        return first(r"patient(\d+)$", title), arm, group, "", sex, age
    if accession == "GSE97689":
        group = "next to tumor" if "next to" in title else "mucosa"
        return first(r"px\s*(\d+)$", title), "patient", group, "", sex, age
    if accession == "GSE37175":
        return g("patient"), "patient", g("time point"), "", sex, age
    if accession == "GSE76987":
        code = x["description"].split(" ; ")[-1]
        group = g("tissue")
        arm = {"Con": "control", "Uni": "patient"}.get(group[:3], "other")
        donor = first(r"^(\d+)", code) or code
        return donor, arm, group, first(r"(right|left) colon", group), sex, age
    if accession == "GSE315715":
        kind, number = title.split()
        arm = "control" if kind == "Control" else "patient" if "Mucosa" in kind else "other"
        return f"{kind.replace('Mucosa', '')}{number}", arm, kind, g("location"), sex, age
    if accession in ("GSE23194", "GSE23011"):
        donor = title.split()[-1]
        arm = "control" if donor.startswith("NOR") else "other" if "HNPC" in donor else "patient"
        arm = "other" if donor.startswith("HNOR") else arm
        return donor, arm, g("disease state", "disease status"), "", sex, age
    if accession == "GSE20916":
        group = g("malignacy", "tissue") + (f", {g('protocol')}" if g("protocol") else "")
        control = group == "normal colon, colonoscopy"
        patient = group in ("normal colon, surgery", "distant normal colon", "normal colon")
        arm = "control" if control else "patient" if patient else "other"
        return "", arm, group, g("localization"), sex, age
    if accession == "GSE66407":
        group = g("diagnosis") or "not recorded"
        return g("patient"), "control" if group == "Control" else "other", group, g("tissue"), sex, age
    if accession == "GSE319878":
        code = re.match(r"(?:Clev|P)(\d{4})_?([CRS])?\d*", title.replace("_S2", "S2"))
        # Three titles write the site digit without its letter; those donors lack only site S.
        return code.group(1), "control", "normal biopsy", code.group(2) or "S", sex, age
    if accession == "GSE193677":
        group = g("ibd_disease")
        arm = "control" if group == "Control" else "other"
        return first(r"reGRID_(\d+)_", title), arm, group, g("regionre"), sex, age
    if accession in ("GSE11223", "GSE20881"):
        birth, done = g("birth date").split("/"), g("procedure date").split("/")
        years = ""
        if len(birth) == 3 and len(done) == 3:
            b, p = [int(v) for v in birth], [int(v) for v in done]
            born = 1900 + b[2] if b[2] > 10 else 2000 + b[2]
            # One birth year is written with four digits and is impossible; it stays empty.
            years = str(2000 + p[2] - born - ((p[0], p[1]) < (b[0], b[1]))) if b[2] < 100 else ""
        group = g("disease")
        arm = "control" if group in ("Normal", "healthy") else "other"
        status = g("inflammation_status", "inflammation status")
        segment = g("anatomic_location", "anatomic location")
        return g("patient"), arm, f"{group} {status}".strip(), segment, sex, years
    if accession == "GSE48634":
        group = g("disease state")
        arm = "control" if "healthy" in group else "other"
        return first(r"(P\d+)$", title), arm, group, g("tissue"), sex, age
    if accession == "GSE139179":
        arm = "control" if g("disease state") == "healthy" else "other"
        return g("patient id"), arm, g("disease state"), g("exact location").lower(), sex, age
    if accession == "GSE105074":
        donor = g("patient id")
        arm = "control" if donor.startswith("HC") else "other"
        return donor, arm, donor[:2], g("tissue"), sex, age
    if accession == "GSE179285":
        arm = "control" if g("diagnosis") == "Healthy control" else "other"
        segment = first(r"(sigmoid colon|ascending/descending colon|terminal ileum)", source)
        sex = "" if sex == "not determined" else sex
        return title.split("_")[0], arm, g("diagnosis"), segment, sex, age
    if accession == "GSE9254":
        donor = first(r"colon_(\d+)_", title)
        return donor, "patient", "normal, from a resection", source.split(", ")[1], sex, age
    if accession == "GSE55258":
        return first(r"patient(\d+)", title), "control", "healthy", source, sex, age
    if accession == "GSE65114":
        donor = re.search(r"([AH]C)_?(\d+)_", title)
        arm = "control" if donor.group(1) == "HC" else "other"
        return "".join(donor.groups()), arm, g("disease state"), g("colonic location"), sex, age
    if accession == "GSE111889":
        arm = "control" if g("disease status") == "Non IBD" else "other"
        return "", arm, g("disease status"), g("biopsy location"), sex, age
    if accession == "GSE185224":
        return g("individual"), "control", "organ donor", "pooled regions", sex, age
    if accession == "GSE282122":
        arm = "control" if g("disease") == "Healthy" else "other"
        return g("patient"), arm, g("disease"), g("site"), sex, age
    if accession == "GSE50746":
        arm = "patient" if g("tissue") == "normal mucosa" else "other"
        return title.split("_")[0], arm, g("tissue"), g("location"), sex, age
    if accession == "GSE67106":
        donor = first(r"(?:Control|Patient) ?([A-Z]?\d+)", g("patient number"))
        arm = "control" if g("diagnosis") == "Control" else "other"
        return donor, arm, g("diagnosis"), g("biopsy location"), sex, age
    if accession == "GSE46513":
        group = g("disease")
        arm = "control" if "no polyps" in group else "patient" if "matched" in group else "other"
        return "", arm, group, g("location"), sex, age
    return "", "other", "", "", sex, age


def collect(folder: Path) -> list[list[str]]:
    rows = []
    for accession in GSE:
        if accession in ("GSE166427", "GSE68468", "GSE101764"):
            continue  # mirrors and methylation partners, used for the overlap test only
        for x in geo(folder, accession):
            rows.append([accession, x["gsm"], *parse_geo(accession, x)])
    for package in ET.parse(folder / "SRP068609.xml").getroot().iter("EXPERIMENT_PACKAGE"):
        sample = package.find("SAMPLE")
        x = {a.findtext("TAG"): a.findtext("VALUE") for a in sample.iter("SAMPLE_ATTRIBUTE")}
        title = (sample.findtext("TITLE") or "").lower()
        if x["tissue"] != "colon":
            continue
        layer = "epithelium" if "epi" in title else "stroma"
        segment = "sigmoid" if "sigmoid" in title else "rectum"
        run = package.find(".//RUN").get("accession")
        group = f"healthy, {layer}, visit {title[-1]}"
        rows.append(["SRP068609", run, x["isolate"], "control", group, segment, x["sex"], x["age"]])
    for name in ("COAD", "READ"):
        with gzip.open(folder / f"{name}.MD.gz", "rt", encoding="utf-8", errors="replace") as file:
            for x in csv.DictReader(file, delimiter="\t"):
                group = x["cgc_sample_sample_type"]
                arm = "patient" if group == "Solid Tissue Normal" else "other"
                keys = ("xml_anatomic_neoplasm_subdivision", "cgc_case_gender", "cgc_case_age_at_diagnosis")
                values = ["" if x[k] == "NA" else x[k] for k in keys]
                barcode = x["gdc_cases.samples.portions.analytes.aliquots.submitter_id"]
                rows.append([f"TCGA-{name}", barcode, x["gdc_cases.submitter_id"], arm, group, *values])
    for accession in MTAB:
        seen = set()
        text = (folder / f"{accession}.sdrf.txt").read_text(encoding="utf-8", errors="replace")
        for x in csv.DictReader(io.StringIO(text), delimiter="\t"):
            if x["Source Name"] in seen:
                continue
            seen.add(x["Source Name"])
            c = {k[16:-1]: v for k, v in x.items() if k and k.startswith("Characteristics[")}
            site = c.get("sampling site", "")
            arm = "patient" if "normal tissue" in site else "control" if c["disease"] == "normal" else "other"
            group, sex, age = site or c["disease"], c.get("sex", ""), c.get("age", "")
            donor = c["individual"]
            rows.append([accession, x["Source Name"], donor, arm, group, c["organ part"], sex, age]
                        if "organ part" in c
                        else [accession, x["Source Name"], donor, arm, group, c["organism part"], sex, age])
    with (ROOT / "results/gse161023/samples.csv").open(encoding="utf-8") as file:
        for x in csv.DictReader(file):
            status = x.pop("crc_status")
            if x["site"] != "RIGHT":
                status = "outcome closed"  # never counted
            arm = {"0": "control", "1": "patient"}.get(status, "other")
            group = {"0": "non-CRC", "1": "CRC"}.get(status, status or "outcome not recorded")
            sex = {"1": "F", "0": "M"}.get(x["sex_code"], "")
            rows.append(["GSE161023", x["geo_accession"], "", arm, group, x["site"].lower(), sex, x["age"]])
    clean = {"na": "", "n/a": "", "none": "", "nan": ""}
    return [[clean.get(v.strip().lower(), v.strip()) for v in row] for row in rows]


NOT_COLORECTAL = re.compile(r"ileum|bulb|duoden|valv", re.I)
RIGHT = re.compile(r"^(asc\w+( |_|$)(?!/)|ascending \(|c[aeo]+cum|append|right|C$)", re.I)
LEFT = re.compile(r"^(desc|sigm|left|S$|colon (de?sc?end|sigm))", re.I)
RECTUM = re.compile(r"^(rectum|R$)", re.I)


def side(segment: str) -> str:
    """right (cecum, ascending), left (descending, sigmoid), rectum, or nothing."""
    names = (("rectum", RECTUM), ("right", RIGHT), ("left", LEFT))
    return next((name for name, pattern in names if pattern.search(segment)), "")


def count(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """One line per cohort and arm, and one per cohort, arm and segment."""
    groups: dict[tuple[str, str, str], list[dict[str, str]]] = collections.defaultdict(list)
    for row in rows:
        for arm in ("all", row["arm"]):
            groups[row["cohort"], arm, "all"].append(row)
        if row["arm"] != "other":
            groups[row["cohort"], row["arm"], row["segment"] or "not recorded"].append(row)
    table = []
    for (cohort, arm, segment), part in groups.items():
        people: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
        for row in part:
            if row["donor"] != "no person":  # cell lines
                people[row["donor"] or row["sample"]].append(row)
        known = all(row["donor"] for row in part)
        ages = []
        for person in people.values():
            years = [float(re.sub(r"[^\d.]", "", r["age"])) for r in person if re.search(r"\d", r["age"])]
            ages += [min(years)] if years else []
        sexes = collections.Counter(
            next((r["sex"][0].upper() for r in person if r["sex"]), "?") for person in people.values()
        )
        sites = [
            {r["segment"] for r in person if r["segment"] and not NOT_COLORECTAL.search(r["segment"])}
            for person in people.values()
        ]
        repeated = [
            max(collections.Counter((r["group"], r["segment"]) for r in person).values()) > 1
            for person in people.values()
        ]
        conflict = [
            len({r["sex"] for r in person if r["sex"]}) > 1
            or len({r["age"] for r in person if r["age"]}) > 1
            for person in people.values()
        ]
        table.append(
            {
                "cohort": cohort,
                "arm": arm,
                "segment": segment,
                "samples": str(len(part)),
                "donors": str(len(people)) if known else "no donor key",
                "donors_with_colorectal_site": str(sum(map(bool, sites))) if known else "",
                "donors_two_or_more_colorectal_sites": str(sum(len(s) > 1 for s in sites)) if known else "",
                "donors_repeated_in_one_site_and_group": str(sum(repeated)) if known else "",
                "donors_with_two_sexes_or_ages": str(sum(conflict)) if known else "",
                "male": str(sexes["M"]),
                "female": str(sexes["F"]),
                "sex_missing": str(sexes["?"]),
                "age_known": str(len(ages)),
                "age_min_median_max": (
                    f"{min(ages):g}-{statistics.median(ages):g}-{max(ages):g}" if ages else ""
                ),
                "first_sample": min((r["sample"] for r in part), key=lambda v: (len(v), v)),
                "last_sample": max((r["sample"] for r in part), key=lambda v: (len(v), v)),
            }
        )
    return sorted(table, key=lambda r: (r["cohort"], r["arm"], r["segment"] != "all", r["segment"]))


def overlaps(folder: Path, rows: list[dict[str, str]]) -> list[dict[str, str]]:
    donors = collections.defaultdict(set)
    for row in rows:
        donors[row["cohort"], row["arm"]].add(row["donor"])
        donors[row["cohort"], "any"].add(row["donor"])
    table = []

    def add(pair: str, test: str, shared: int, of: str, result: str) -> None:
        table.append(dict(pair=pair, test=test, shared=str(shared), of=of, result=result))

    def raw(accession: str) -> list[dict[str, str]]:
        return geo(folder, accession)

    a, b = raw("GSE11223"), raw("GSE20881")
    born = [{x["patient"]: x["birth date"] for x in s if x["disease"] in ("Normal", "healthy")} for s in (a, b)]
    same = sum(born[1].get(k) == v for k, v in born[0].items())
    add("GSE11223 / GSE20881", "patient number and birth date of the control donors", same,
        f"{len(born[0])} and {len(born[1])}", "same people: count once")
    normal = {x["gsm"] for x in a if x["disease"] == "Normal"}
    cited = {first(r"(GSM\d+)", x["title"]) for x in b if x["disease"] == "healthy"}
    add("GSE11223 / GSE20881", "GSM named in the title of each control array", len(normal & cited),
        f"{len(normal)} and {len(cited)}", "same arrays")
    owner = {x["gsm"]: x["patient"] for x in a}
    site = {x["gsm"]: x["anatomic_location"] for x in a}
    control = [(first(r"(GSM\d+)", x["title"]), x) for x in b if x["disease"] == "healthy"]
    add("GSE11223 / GSE20881", "bowel segment of the same control array in both series",
        sum(site[k] == x["anatomic location"] for k, x in control), f"{len(control)} arrays", "agrees")
    add("GSE11223 / GSE20881", "patient number of the same control array in both series",
        sum(owner[k] == x["patient"] for k, x in control), f"{len(control)} arrays",
        "DISAGREES: donor keys are wrong in one of the two series")
    for name, series, key in (("GSE11223", a, "anatomic_location"), ("GSE20881", b, "anatomic location")):
        pairs = collections.Counter((x["patient"], x[key]) for x in series if x["disease"] in ("Normal", "healthy"))
        twice = {person for (person, _), n in pairs.items() if n > 1}
        add(name, "control donors with two or more arrays of one segment", len(twice), "30",
            "plausible donor keys" if len(twice) < 3 else "implausible donor keys")
    other = [{x["patient"] for x in s if x["disease"] not in ("Normal", "healthy")} for s in (a, b)]
    add("GSE11223 / GSE20881", "patient number of the people with bowel disease", len(other[0] & other[1]),
        f"{len(other[0])} and {len(other[1])}", "none shared")

    info = [collections.defaultdict(set), collections.defaultdict(set)]
    for row in rows:
        if row["cohort"] in ("GSE66407", "GSE67106"):
            group = re.sub(r"^n?i(?=[CU])", "", row["group"])
            info[row["cohort"] == "GSE67106"][row["donor"]].add((group, row["age"]))
    same_people = [k for k in info[1] if info[1][k] == info[0].get(k)]
    add("GSE66407 / GSE67106", "patient number, diagnosis and age", len(same_people),
        f"{len(info[0])} and {len(info[1])}", "same people: count once; B11, B57 and G3 not found")
    controls = [k for k in same_people if k in donors["GSE67106", "control"]]
    add("GSE66407 / GSE67106", "the same, control donors only", len(controls),
        f"{len(donors['GSE66407', 'control'])} and {len(donors['GSE67106', 'control'])}", "count once")

    ids = [{x["gsm"] for x in raw(s)} for s in ("GSE44076", "GSE166427")]
    add("GSE44076 / GSE166427", "GSM", len(ids[0] & ids[1]), f"{len(ids[0])} and {len(ids[1])}",
        "subseries; the other 240 samples are methylation (GSE131013)")
    cel = []
    for s in ("GSE41258", "GSE68468"):
        text = (folder / f"{s}.gsm.txt").read_text(encoding="utf-8", errors="replace")
        cel.append({re.sub(r"^\D?0*", "", v) for v in re.findall(r"/GSM\d+_(\S+)\.CEL\.gz", text)})
    add("GSE41258 / GSE68468", "raw file name without first letter and zeros", len(cel[0] & cel[1]),
        f"{len(cel[0])} and {len(cel[1])}", "same arrays deposited twice")
    ids = [{x["patientid"] for x in raw(s)} for s in ("GSE106582", "GSE101764")]
    add("GSE106582 / GSE101764", "patient number", len(ids[0] & ids[1]),
        f"{len(ids[0])} and {len(ids[1])}", "same patients, methylation")
    for pair, arm, note in (
        (("GSE48634", "GSE105074"), "control", "codes of two lists, P and HC: not comparable"),
        (("GSE23194", "GSE23011"), "any", "no shared label; same programme, so not excluded"),
        (("GSE4107", "GSE97689"), "any", "codes of two lists: not comparable"),
        (("TCGA-COAD", "TCGA-READ"), "any", "no case in both"),
    ):
        one, two = donors[pair[0], arm], donors[pair[1], arm]
        add(" / ".join(pair), f"donor code ({arm})", len(one & two), f"{len(one)} and {len(two)}", note)
    return table


def write(name: str, rows: list[dict[str, str]]) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / name).open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(name: str) -> list[dict[str, str]]:
    with (OUT / name).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def listed(path: Path) -> str:
    """Samples a GEO record names: the list of the series, or the sample records themselves."""
    text = path.read_text(encoding="utf-8", errors="replace") if path.suffix == ".txt" else ""
    return str(len(set(re.findall(r"^(?:!Series_sample_id|\^SAMPLE) = (GSM\d+)", text, re.M))) or "")


def derive(folder: Path) -> None:
    rows = [dict(zip(COLUMNS, row, strict=True)) for row in collect(folder)]
    write("samples.csv", rows)
    write("counts.csv", count(rows))
    write("overlap.csv", overlaps(folder, rows))
    urls = {f"{a}.{t}.txt": GEO.format(a, t) for a in GSE for t in ("self", "gsm")}
    urls |= {f"{p}.MD.gz": TCGA.format(p[-2:], p, p) for p in ("COAD", "READ")}
    urls |= {f"{a}.sdrf.txt": SDRF.format(a) for a in MTAB}
    urls["SRP068609.xml"] = EUTILS + "efetch.fcgi?db=sra (all records found with SRP068609)"
    write(
        "sources.csv",
        [
            {
                "record": name,
                "retrieved": RETRIEVED,
                "geo_samples": listed(folder / name),
                "bytes": str((folder / name).stat().st_size),
                "sha256": hashlib.sha256((folder / name).read_bytes()).hexdigest(),
                "url": url,
            }
            for name, url in urls.items()
        ],
    )


HEADINGS = {
    "cohort": "Cohort", "scope": "Scope", "role_now": "Role so far", "verdict": "Proposed role",
    "reason": "Reason", "people": "People", "samples": "Samples", "ids": "Sample IDs",
    "donor_key": "How people were counted", "label_source": "Label source", "tissue": "Tissue",
    "distance": "Distance from tumor", "segment": "Bowel segment", "collection": "Collection method",
    "treatment": "Treatment and health status", "age": "Age (min-median-max)", "sex": "Sex",
    "platform": "Platform", "batch": "Batch", "duplicates": "Duplicates",
    "shared_donors": "People shared with other series", "sex_check": "Sex check",
    "outliers": "Outliers", "missing_fields": "Missing", "access": "Access", "sources": "Sources",
}  # fmt: skip
ARMS = ("control", "patient")


def grid(head: list[str], rows: list[list[str]]) -> str:
    lines = [head, ["---"] * len(head), *rows]
    return "\n".join("| " + " | ".join(c.replace("|", "/") for c in line) + " |" for line in lines)


def tables() -> dict[str, str]:
    """The generated blocks of the document, by name."""
    cohorts, counts = read("cohorts.csv"), read("counts.csv")
    whole = {(c["cohort"], c["arm"]): c for c in counts if c["segment"] == "all"}
    absent = "NOT RUN: no record opened"

    def arms(cohort: str, cell) -> str:
        parts = [f"{arm} {cell(whole[cohort, arm])}" for arm in ARMS if (cohort, arm) in whole]
        return "; ".join(parts) or absent

    full = []
    for row in cohorts:
        name = row["cohort"]
        total = whole.get((name, "all"))
        known = total and total["donors"] != "no donor key"
        people = arms(name, lambda c: c["donors"]) + (f"; all {total['donors']}" if total else "")
        span = f"{total['first_sample']} to {total['last_sample']}" if total else absent
        extra = {
            "people": people if known or not total else "NOT RUN: no person key",
            "samples": arms(name, lambda c: c["samples"]) + (f"; all {total['samples']}" if total else ""),
            "ids": span,
            "age": arms(name, lambda c: c["age_min_median_max"] or "NOT RUN: not in the record"),
            "sex": arms(name, lambda c: f"{c['male']} M / {c['female']} F / {c['sex_missing']} missing"),
        }
        full.append(row | extra)
    order = list(HEADINGS)
    short = ["cohort", "scope", "people", "verdict", "reason"]
    donor = []
    sites = []
    for row in cohorts:
        for arm in ARMS:
            c = whole.get((row["cohort"], arm))
            if not c:
                continue
            parts = [d for d in counts if (d["cohort"], d["arm"]) == (row["cohort"], arm)][1:]
            blank = sum(int(d["samples"]) for d in parts if d["segment"] == "not recorded")
            keyed = c["donors"] != "no donor key"
            units = int(c["donors"]) if keyed else int(c["samples"])
            donor.append(
                [
                    row["cohort"], arm, c["samples"],
                    c["donors"] if keyed else "NOT RUN",
                    c["donors_with_colorectal_site"] or "NOT RUN",
                    c["donors_two_or_more_colorectal_sites"] or "NOT RUN",
                    c["donors_repeated_in_one_site_and_group"] or "NOT RUN",
                    f"{c['sex_missing']} of {units}", f"{units - int(c['age_known'])} of {units}",
                    f"{blank} of {c['samples']}", f"{c['first_sample']} to {c['last_sample']}",
                ]  # fmt: skip
            )
            cells = [
                f"{d['segment']} {d['samples']}" + (f" ({d['donors']})" if keyed else "") for d in parts
            ]
            sites.append([row["cohort"], arm, "; ".join(cells)])
    places: dict[str, dict[str, set[str]]] = collections.defaultdict(lambda: collections.defaultdict(set))
    for row in read("samples.csv"):
        if row["arm"] == "control" and row["donor"] and row["segment"]:
            places[row["cohort"]][row["donor"]] |= {side(row["segment"]), *re.findall("(?i)^.*sigm", row["segment"])}
    pairs = []
    for row in cohorts:
        people = list(places.get(row["cohort"], {}).values())
        both = [
            sum(one in p and two in p for p in people)
            for one, two in (("right", "left"), ("right", "rectum"), ("left", "rectum"))
        ]
        sigma = sum("rectum" in p and any("sigm" in v.lower() for v in p) for p in people)
        if sum(both):
            usable = whole[row["cohort"], "control"]
            pairs.append([row["cohort"], usable["donors"], usable["donors_with_colorectal_site"],
                          *map(str, both), str(sigma)])  # fmt: skip
    return {
        "pairs": grid(
            ["Cohort", "Control people", "With a colorectal sample", "Right and left colon",
             "Right colon and rectum", "Left colon and rectum", "Of these, sigmoid and rectum"], pairs),
        "summary": grid([HEADINGS[k] for k in short], [[r[k] for k in short] for r in full]),
        "cohorts": grid([HEADINGS[k] for k in order], [[r[k] for k in order] for r in full]),
        "donors": grid(
            ["Cohort", "Arm", "Samples", "People", "People with a recorded colorectal segment",
             "People with two or more colorectal segments",
             "People with two or more samples of one segment and group", "Sex missing", "Age missing",
             "Samples without a segment", "First and last sample of the arm"], donor),
        "segments": grid(["Cohort", "Arm", "Samples (people) per segment, as written in the record"], sites),
        "overlap": grid(
            ["Series", "Compared", "Shared", "Of", "Result"], [list(r.values()) for r in read("overlap.csv")]
        ),
    }  # fmt: skip


def render(text: str) -> str:
    for name, table in tables().items():
        start, end = f"<!-- generated: {name} -->", f"<!-- end: {name} -->"
        if text.count(start) != 1 or text.count(end) != 1:
            raise SystemExit(f"{DOC.name}: markers of {name} missing")
        text = text.split(start)[0] + f"{start}\n{table}\n{end}" + text.split(end)[1]
    return text


if __name__ == "__main__":
    command = sys.argv[1] if len(sys.argv) > 1 else ""
    if command in ("fetch", "derive"):
        {"fetch": fetch, "derive": derive}[command](Path(sys.argv[2]))
    elif command == "render":
        DOC.write_text(render(DOC.read_text(encoding="utf-8")), encoding="utf-8")
    else:
        raise SystemExit(__doc__)
