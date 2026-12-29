"""Build the Phase IV sample manifest from GEO sample records. No expression value is read.

Usage: python experiments/phase_iv/build_manifest.py CACHE_DIR
Procurement comes from the study paper or the GEO record named in `procurement_source`.
It is never inferred from disease group or side. Anything unstated stays "unverified".
"""
from __future__ import annotations

import re
import sys
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "data/metadata/phase_iv_sample_manifest.csv"
URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}&targ=gsm&form=text&view=brief"
SCOPE, SURGERY, UNKNOWN = "endoscopic_biopsy", "surgical_resection", "unverified"
SOURCE = {
    "GSE315715": "Paper PMC13813600, Sample collection",
    "GSE76987": "Paper PMC4941619, Methods",
    "GSE23194": "GEO series summary: endoscopic biopsies",
    "GSE23011": "GEO series summary: endoscopic biopsies",
    "GSE97689": "Not stated in GEO or the abstract (PMID 29885515); paper is paywalled",
    "GSE90627": "Paper PMC5617410, Methods",
    "GSE20916": "GEO protocol field and paper PMC2948500, Methods",
    "GSE106582": "GEO extraction protocol: patients undergoing surgery",
}


def records(accession: str, cache: Path) -> list[dict]:
    path = cache / f"{accession}_samples.txt"
    if not path.exists():
        urllib.request.urlretrieve(URL.format(accession), path)
    rows = []
    for block in path.read_text(encoding="utf-8").split("^SAMPLE = ")[1:]:
        row = {"geo_accession": block.split()[0], "characteristics": {}}
        for key, value in re.findall(r"!Sample_(\w+) = (.*)", block):
            if key.startswith("characteristics") and ": " in value:
                name, text = value.split(": ", 1)
                row["characteristics"][name] = text
            else:
                row.setdefault(key, value)
        rows.append(row)
    return rows


def describe(accession: str, row: dict) -> dict | None:
    """Return donor, group, site, procurement and matrix column for one sample."""
    title, field = row["title"], row["characteristics"]
    gsm = row["geo_accession"]
    if accession == "GSE315715":
        group = {
            "adjacent mucosa to CRA": "adenoma_adjacent", "healthy colorectal mucosa": "healthy",
            "adjacent mucosa to CRC": "crc_adjacent", "colorectal carcinoma (CRC)": "tumor",
            "colorectal adenoma (CRA)": "adenoma",
        }[field["tissue"]]
        kind, number = title.split()
        return dict(
            donor=f"{kind.removesuffix('Mucosa')}_{number}", group=group, site=field["location"],
            procurement=SURGERY if group in ("crc_adjacent", "tumor") else SCOPE,
            distance_cm="5" if "adjacent" in group else "", age=field["age"], sex=field["Sex"],
            column=f"{gsm}_{kind}_{number}",
        )
    if accession == "GSE76987":
        prefix, number = title.replace(" ", "").split("-")
        if prefix not in ("UR", "UL", "CR", "CL"):
            return None
        patient = re.findall(r"!?\b(\d+)N", row["_block"])[-1]
        cohort = field["patient cohort"]
        return dict(
            donor=f"P{patient}", group="healthy" if prefix[0] == "C" else "polyp_uninvolved",
            site="right" if prefix[1] == "R" else "left", procurement=SCOPE,
            subgroup=cohort, column=f"{prefix}-{number}",
        )
    if accession in ("GSE23194", "GSE23011"):
        text = " ".join([title, *field.values()])
        group = "prior_crc" if "curative" in text else "healthy"
        group = "lynch_carrier" if "HNPCC" in text else group
        donor = title.split()[-1]
        return dict(donor=donor, group=group, site=UNKNOWN, procurement=SCOPE, sex="F", column=gsm)
    if accession == "GSE97689":
        number = re.search(r"px ?(\d+)", title).group(1)
        near = "next to tumor" in title
        return dict(
            donor=f"PX{number}", group="near" if near else "far", site=UNKNOWN,
            fraction="top" if "top" in title else "bottom", procurement=UNKNOWN,
            distance_cm="adjacent" if near else ">=20", column=gsm,
        )
    if accession == "GSE90627":
        number = re.search(r"patient(\d+)", title).group(1)
        source = row["source_name_ch1"]
        group = (
            "tumor" if source.startswith("Tumor") else "n1" if "1 cm" in source
            else "n5" if "5 cm" in source else "proximal"
        )
        distance = {"n1": "1", "n5": "5", "proximal": "resection_end", "tumor": "0"}[group]
        return dict(
            donor=f"R{number}", group=group, site="rectum", procurement=SURGERY,
            distance_cm=distance, age=field["age"].rstrip("y"), sex=field["gender"], column=gsm,
        )
    if accession == "GSE20916":
        if field.get("tissue") != "normal colon" or "protocol" not in field:
            return None
        surgery = field["protocol"] == "surgery"
        # GEO gives no patient ID, so identical sex, age and site are treated as one patient.
        donor = "_".join([field["Sex"], field["age"], field["localization"], field["protocol"]])
        return dict(
            donor=donor, group="crc_adjacent" if surgery else "healthy",
            site=field["localization"], procurement=SURGERY if surgery else SCOPE,
            age=field["age"], sex=field["Sex"], column=gsm,
        )
    if accession == "GSE106582":
        return dict(
            donor=field["patientid"], group="tumor" if field["tissue"] == "tumor" else "crc_normal",
            site=UNKNOWN, procurement=SURGERY, age=field["age"], sex=field["gender"], column=gsm,
        )
    raise ValueError(accession)


def main(cache: Path) -> None:
    rows = []
    for accession, source in SOURCE.items():
        text = None
        for row in records(accession, cache):
            text = text or (cache / f"{accession}_samples.txt").read_text(encoding="utf-8")
            start = text.index(row["geo_accession"])
            row["_block"] = text[start:text.find("^SAMPLE", start)]
            described = describe(accession, row)
            if described:
                rows.append({
                    "accession": accession, "geo_accession": row["geo_accession"],
                    "platform": row["platform_id"], **described, "procurement_source": source,
                })
    order = [
        "accession", "geo_accession", "donor", "group", "subgroup", "site", "fraction",
        "distance_cm", "procurement", "procurement_source", "age", "sex", "platform", "column",
    ]
    table = pd.DataFrame(rows).reindex(columns=order).fillna("")
    table.to_csv(OUTPUT, index=False)
    print(table.groupby(["accession", "group", "procurement"])["donor"].agg(["size", "nunique"]))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]))
