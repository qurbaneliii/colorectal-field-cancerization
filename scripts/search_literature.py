"""Run the documented Phase 2 searches of PubMed and GEO and keep the screening tables complete.

Usage: python scripts/search_literature.py            run the searches and add new records
       python scripts/search_literature.py --check    only verify the stored tables

Only identifiers, titles, years and sample counts are stored. No expression value is downloaded. The
criteria are in docs/PHASE2_SEARCH.md. Decisions are written by hand into the screening tables; this script
adds records without a decision and never changes one that is there.
"""
from __future__ import annotations

import argparse
import datetime
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "results/search_2027"
SERVICE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

TISSUE = ('(colorectal[tiab] OR colon[tiab] OR colonic[tiab] OR rectal[tiab] OR rectum[tiab] '
          'OR "bowel mucosa"[tiab] OR "intestinal mucosa"[tiab])')
EXPRESSION = ('(transcriptom*[tiab] OR "gene expression"[tiab] OR "RNA-seq"[tiab] OR "RNA sequencing"[tiab] '
              'OR microarray*[tiab] OR "expression profil*"[tiab] '
              'OR "transcript expression"[tiab] OR "expression analysis"[tiab] OR "expression array*"[tiab] OR "aberrant expression"[tiab])')
SERIES = ('(colon OR colonic OR colorectal OR rectum OR rectal OR sigmoid) AND "Homo sapiens"[Organism] '
          'AND gse[Entry Type] AND ("expression profiling by array"[DataSet Type] '
          'OR "expression profiling by high throughput sequencing"[DataSet Type])')

QUERIES = {
    "pubmed_field": ("pubmed", f"""{TISSUE} AND {EXPRESSION} AND ("field cancerization"[tiab]
        OR "field cancerisation"[tiab] OR "field effect*"[tiab] OR "field defect*"[tiab] OR "field change*"[tiab]
        OR "normal-appearing"[tiab] OR "adjacent normal"[tiab] OR "normal adjacent"[tiab]
        OR "tumor-adjacent"[tiab] OR "tumour-adjacent"[tiab] OR "adjacent mucosa"[tiab]
        OR "mucosa adjacent"[tiab] OR "adjacent to tumor"[tiab] OR "adjacent to the tumor"[tiab]
        OR "adjacent to tumour"[tiab] OR "uninvolved mucosa"[tiab] OR "uninvolved colon*"[tiab] OR "distance from the tumor"[tiab]
        OR "distance from the tumour"[tiab])"""),
    "pubmed_procurement": ("pubmed", f"""{TISSUE} AND {EXPRESSION} AND ("cold ischemi*"[tiab]
        OR "warm ischemi*"[tiab] OR "cold ischaemi*"[tiab] OR "warm ischaemi*"[tiab] OR "ischemia time"[tiab]
        OR "ischaemia time"[tiab] OR "tissue handling"[tiab] OR preanalytic*[tiab] OR "pre-analytic*"[tiab]
        OR "time to fixation"[tiab] OR "tissue degradation"[tiab] OR "collection method*"[tiab]
        OR "sampling method*"[tiab] OR anesthe*[tiab] OR anaesthe*[tiab])"""),
    "pubmed_segment": ("pubmed", f"""{TISSUE} AND {EXPRESSION} AND (healthy[tiab] OR "normal mucosa"[tiab]
        OR "normal colon*"[tiab] OR "normal human"[tiab]) AND ("ascending colon"[tiab] OR sigmoid[tiab]
        OR cecum[tiab] OR caecum[tiab] OR "proximal and distal"[tiab] OR "proximal colon"[tiab]
        OR "distal colon"[tiab] OR "right and left"[tiab] OR "left and right"[tiab] OR "bowel segment*"[tiab]
        OR "colonic segment*"[tiab] OR "along the colon"[tiab] OR "regional variation"[tiab]
        OR "regional difference*"[tiab])"""),
    "geo_field": ("gds", f"""{SERIES} AND ("field cancerization" OR "field effect" OR "adjacent normal"
        OR "normal adjacent" OR "tumor-adjacent" OR "normal mucosa" OR "normal-appearing" OR uninvolved)"""),
    "geo_procurement": ("gds", f"""{SERIES} AND (ischemia OR ischaemia OR "tissue handling" OR preanalytical
        OR anesthesia OR "tissue degradation" OR "sampling method")"""),
    "geo_segment": ("gds", f"""{SERIES} AND (healthy OR "normal mucosa" OR "normal colon" OR "non-IBD")
        AND (ascending OR sigmoid OR cecum OR transverse OR "proximal colon" OR "distal colon"
        OR "colon segments")"""),
}
# Papers and series known before the search. A query that misses many of them is too narrow.
KNOWN = {
    "pubmed": {
        "32764205": "Dampier 2020", "29057876": "Aran 2017", "24967636": "Soneson 2014", "24316131": "Hawthorn 2014",
        "24597571": "Sanz-Pamplona 2014", "28977850": "Guo 2017, GSE90627", "27401218": "Knight 2016, PMC5111881",
        "33423702": "PMC7797135", "18056783": "GSE9254", "23308215": "GSE37175", "33937989": "Vaughan-Shaw 2021",
    },
    "gds": {a: a for a in ("GSE9254", "GSE37175", "GSE44076", "GSE76987", "GSE90627", "GSE97689")},
}
DECISIONS = {"include", "exclude", "background"}


def ask(tool: str, fields: dict) -> dict:
    """One request to the NCBI service, repeated when the service is busy."""
    body = urllib.parse.urlencode({**fields, "retmode": "json"}).encode()
    for attempt in range(5):
        time.sleep(0.4 + 2 * attempt)  # the service allows three requests per second
        try:
            with urllib.request.urlopen(SERVICE + tool + ".fcgi", data=body, timeout=60) as reply:
                answer = json.load(reply)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError):
            continue
        if "esearchresult" in answer or "result" in answer:
            return answer
    raise RuntimeError(f"No usable answer from {tool}")


def search(database: str, query: str) -> list[str]:
    answer = ask("esearch", {"db": database, "term": " ".join(query.split()), "retmax": 5000})["esearchresult"]
    if int(answer["count"]) != len(answer["idlist"]):
        raise RuntimeError("The list of records is incomplete")
    return answer["idlist"]


def describe(database: str, identifiers: list[str]) -> pd.DataFrame:
    rows = []
    for start in range(0, len(identifiers), 200):
        part = identifiers[start:start + 200]
        answer = ask("esummary", {"db": database, "id": ",".join(part)})["result"]
        for uid in answer["uids"]:
            item = answer[uid]
            if database == "pubmed":
                rows.append({"record": uid, "year": item["pubdate"][:4], "title": item["title"]})
            else:
                rows.append({"record": item["accession"], "year": item["pdat"][:4], "samples": item["n_samples"],
                             "title": item["title"]})
    return pd.DataFrame(rows).replace(r"\s+", " ", regex=True)


def table_path(database: str) -> Path:
    return FOLDER / ("pubmed_screening.csv" if database == "pubmed" else "geo_screening.csv")


def run() -> None:
    FOLDER.mkdir(parents=True, exist_ok=True)
    log, found = [], {"pubmed": {}, "gds": {}}
    for name, (database, query) in QUERIES.items():
        records = describe(database, search(database, query)).set_index("record")
        for record, row in records.iterrows():
            entry = found[database].setdefault(record, {**row.to_dict(), "queries": []})
            entry["queries"].append(name)
        seen = [label for key, label in KNOWN[database].items() if key in records.index]
        log.append({"query": name, "database": database, "date": datetime.date.today().isoformat(),
                    "records": len(records), "known_records_found": "; ".join(seen), "text": " ".join(query.split())})
        print(f"{name}: {len(records)} records, known: {', '.join(seen) or 'none'}")
    pd.DataFrame(log).to_csv(FOLDER / "queries.csv", index=False, lineterminator="\n")
    for database, entries in found.items():
        table = pd.DataFrame.from_dict(entries, orient="index").rename_axis("record").reset_index()
        table["queries"] = table["queries"].str.join(" ")
        table = table.assign(decision="", reason="")
        if table_path(database).exists():
            old = pd.read_csv(table_path(database), dtype=str, keep_default_na=False).set_index("record")
            for column in ("decision", "reason"):
                table[column] = table["record"].map(old[column]).fillna("")
        table.to_csv(table_path(database), index=False, lineterminator="\n")
        missed = [label for key, label in KNOWN[database].items() if key not in entries]
        print(f"{database}: {len(table)} different records; known records missed: {', '.join(missed) or 'none'}")


def check() -> None:
    log = pd.read_csv(FOLDER / "queries.csv").set_index("query")
    for database in ("pubmed", "gds"):
        table = pd.read_csv(table_path(database), dtype=str, keep_default_na=False)
        if table["record"].duplicated().any():
            raise SystemExit(f"{database}: a record appears twice")
        open_rows = table[~table["decision"].isin(DECISIONS) | table["reason"].eq("")]
        if len(open_rows):
            raise SystemExit(f"{database}: {len(open_rows)} records have no decision or no reason")
        for name, (source, _) in QUERIES.items():
            if source == database and table["queries"].str.split().map(lambda q, n=name: n in q).sum() != log.loc[name, "records"]:
                raise SystemExit(f"{name}: the number of records differs from the log")
        print(f"{database}: {len(table)} records, {table['decision'].value_counts().to_dict()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true")
    check() if parser.parse_args().check else run()
