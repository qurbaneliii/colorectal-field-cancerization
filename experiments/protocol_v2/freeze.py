"""Protocol v2: fetch the data files and freeze the protocol, without reading an expression value.

Usage: python experiments/protocol_v2/freeze.py download CACHE_DIR   fetch what is missing, compare with FREEZE.json if it exists
       python experiments/protocol_v2/freeze.py write CACHE_DIR      write results/protocol_v2/FREEZE.json, once
       python experiments/protocol_v2/freeze.py reply                record a reply of the GSE90627 authors, only before the data are opened
Files are copied and hashed as bytes. Nothing in them is read.
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
import tarfile
import urllib.request
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd
from run import OUTPUT, REPLY, ROOT, bound_files, check_older_freeze, content_sha256, sha256

GEO, RECOUNT = "https://ftp.ncbi.nlm.nih.gov/geo", "https://recount-opendata.s3.amazonaws.com/recount3/release/human"


def _series(accession: str, name: str, folder: str = "suppl") -> str:
    return f"{GEO}/series/{accession[:-3]}nnn/{accession}/{folder}/{name}"


def _annotation(platform: str) -> str:
    return f"{GEO}/platforms/{platform[:-3]}nnn/{platform}/annot/{platform}.annot.gz"


SOURCES = {f"{a}_series_matrix.txt.gz": _series(a, f"{a}_series_matrix.txt.gz", "matrix")
           for a in ("GSE90627", "GSE66407", "GSE44076", "GSE37175", "GSE97689")}
SOURCES |= {f"{a}_RAW.tar": _series(a, f"{a}_RAW.tar") for a in ("GSE66407", "GSE44076", "GSE315715")}
SOURCES |= {f"GSE76987_{side}ColonProcessed.xlsx": _series("GSE76987", f"GSE76987_{side}ColonProcessed.xlsx") for side in ("Left", "Right")}
SOURCES |= {f"{p}.annot.gz": _annotation(p) for p in ("GPL6244", "GPL6947")}
SOURCES |= {f"tcga.gene_sums.{p}.G026.gz": f"{RECOUNT}/data_sources/tcga/gene_sums/AD/{p}/tcga.gene_sums.{p}.G026.gz" for p in ("COAD", "READ")}
SOURCES |= {
    "GSE319878_countsNDI.csv.gz": _series("GSE319878", "GSE319878_countsNDI.csv.gz"),
    "sra.gene_sums.SRP068609.G026.gz": f"{RECOUNT}/data_sources/sra/gene_sums/09/SRP068609/sra.gene_sums.SRP068609.G026.gz",
    "human.gene_sums.G026.gtf.gz": f"{RECOUNT}/annotations/gene_sums/human.gene_sums.G026.gtf.gz",
    "GPL17077.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17077&targ=self&form=text&view=data",
    # NCBI changes this file every day, so the copy of 29 December 2026 that Phase IV used is kept in the repository.
    "Homo_sapiens.gene_info.gz": "data/reference/Homo_sapiens.gene_info.gz",
    "pd.hg.u219.sqlite": "https://bioconductor.org/packages/release/data/annotation/src/contrib/pd.hg.u219_3.12.0.tar.gz",
}


def fetch(name: str, source: str, target: Path) -> None:
    if not source.startswith("https://"):
        shutil.copyfile(ROOT / source, target)
        return
    part = target.with_name(target.name + ".part")
    with urllib.request.urlopen(source) as answer, part.open("wb") as handle:
        shutil.copyfileobj(answer, handle)
    if source.endswith(".tar.gz"):
        with tarfile.open(part) as tar, tar.extractfile(f"pd.hg.u219/inst/extdata/{name}") as inside, target.open("wb") as handle:
            shutil.copyfileobj(inside, handle)
        part.unlink()
    else:
        part.rename(target)


def download(cache: Path, freeze: Path = OUTPUT / "FREEZE.json") -> None:
    cache.mkdir(parents=True, exist_ok=True)
    for name, source in SOURCES.items():
        if not (cache / name).exists():
            print("fetching", name)
            fetch(name, source, cache / name)
    if freeze.exists():
        stored = json.loads(freeze.read_text(encoding="utf-8"))["data"]
        changed = [name for name in SOURCES if content_sha256(cache / name) != stored[name]["content_sha256"]]
        if changed:
            raise SystemExit(f"Not the frozen files: {changed}. The source changed. Record a deviation first.")


def write(cache: Path, freeze: Path = OUTPUT / "FREEZE.json") -> None:
    if freeze.exists():
        raise SystemExit("FREEZE.json exists and is never replaced.")
    found = {path.name for path in cache.iterdir()}
    if found != set(SOURCES):
        raise SystemExit(f"The cache must hold exactly the data files. Different: {sorted(found ^ set(SOURCES))}")
    if subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip():
        raise SystemExit("Commit every change first.")
    if "DRAFT" in (ROOT / "docs/PROTOCOL_V2.md").read_text(encoding="utf-8"):
        raise SystemExit("The protocol still calls itself a draft.")
    if (ROOT / REPLY).read_text(encoding="utf-8").count("\n") != 1:
        raise SystemExit("The file for the authors' reply must be empty at the freeze.")
    check_older_freeze(cache)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    content = {
        "frozen_at_utc": datetime.now(UTC).isoformat(timespec="seconds"), "commit_of_the_frozen_files": commit,
        "statement": "Written before any expression value of GSE66407, SRP068609 or GSE319878 was read. Only headers, row names, sample "
                     "records and runs on random numbers were used. GSE90627 and GSE44076 were analyzed before, so every test is post hoc.",
        "files": {name: sha256(ROOT / name) for name in bound_files()},
        "data": {name: {"source": SOURCES[name], "bytes": (cache / name).stat().st_size, "sha256": sha256(cache / name),
                        "content_sha256": content_sha256(cache / name)} for name in sorted(SOURCES)},
    }
    freeze.write_text(json.dumps(content, indent=1) + "\n", encoding="utf-8")
    print(f"{len(content['files'])} files and {len(content['data'])} data files. SHA-256 of FREEZE.json: {sha256(freeze)}")


def check_reply(reply: pd.DataFrame, patients: set[str]) -> None:
    height = reply["tumor_height_cm"]
    if (not len(reply) or set(reply["patient"]) - patients or reply["patient"].duplicated().any()
            or set(reply["neoadjuvant"].str.lower()) - {"yes", "no", ""} or not all(re.fullmatch(r"(\d+(\.\d+)?)?", h) for h in height)):
        raise SystemExit("The reply needs patient codes of samples.csv, yes or no for treatment, and heights in cm.")


def record_reply(freeze: Path = OUTPUT / "FREEZE.json", source: Path = ROOT / REPLY) -> None:
    amendment = freeze.with_name("FREEZE_REPLY.json")
    if not freeze.exists() or freeze.with_name("OPENED.json").exists() or amendment.exists():
        raise SystemExit("A reply can be recorded once, after the freeze and before the data are opened. Otherwise it is a deviation.")
    samples = pd.read_csv(ROOT / "experiments/protocol_v2/samples.csv", dtype=str)
    check_reply(pd.read_csv(source, dtype=str, keep_default_na=False), set(samples.loc[samples["dataset"].eq("GSE90627"), "person"]))
    amendment.write_text(json.dumps({"recorded_at_utc": datetime.now(UTC).isoformat(timespec="seconds"), "file": REPLY,
                                     "sha256": sha256(source), "freeze_sha256": sha256(freeze)}, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] in ("download", "write"):
        {"download": download, "write": write}[sys.argv[1]](Path(sys.argv[2]))
    elif sys.argv[1:] == ["reply"]:
        record_reply()
    else:
        sys.exit(__doc__)
