"""Audit of finding F2: near and far labels, probe targets and the size of the marker shift.

Usage: python scripts/audit_labels_and_probes.py --cache DIR --raw DIR

DIR (cache) is the folder filled by experiments/phase_iv/download.py. DIR (raw) holds, from NCBI,
GSE90627_family.soft.gz, GSE97689_family.soft.gz, GSE90627_RAW.tar, GSE97689_RAW.tar and
GRCh38_latest_rna.fna.gz (RefSeq transcripts), and from Bioconductor pd.hugene.1.0.st.v1.sqlite
(package version 3.14.1). Nothing is imported from the analysis code.

Two inputs are stored beside the results because they cannot be read from those files:
  gse90627_distances.csv        distance of each resection end, Supplementary Table 1 of PMC5617410
  gpl6244_marker_probes.csv     HuGene 1.0 ST probes of four genes, pd.hugene.1.0.st.v1 3.14.1. The package
                                stores a probe from 3' to 5'; its complement is the transcript it binds

Without --cache and --raw only marker_summary.csv is rebuilt, from the stored marker_levels.csv.
"""
from __future__ import annotations

import argparse
import gzip
import io
import re
import sqlite3
import struct
import tarfile
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "results/audit_2027"
MANIFEST = ROOT / "data/metadata/phase_iv_sample_manifest.csv"
SITES = {  # manifest group: GEO source text, GEO title, short code in GEO file names
    "proximal": ("as far as possible", "ProximalEnd", "N15"), "n5": ("5 cm", "5cm", "N5"),
    "n1": ("1 cm", "1cm", "N1"), "tumor": ("Tumor tissue", "RectalCancerTissue", "T"),
}
AGILENT = {
    "HOXB13": "A_24_P365015", "HOXD10": "A_23_P381368", "HOXD13": "A_33_P3246268", "PRAC1": "A_23_P15619",
    "HOXD8": "A_23_P210164", "HOXD11": "A_23_P143029", "HOXD12": "A_23_P154420",
}
MARKERS = ("HOXB13", "HOXD10", "HOXD13", "PRAC1")
ENTREZ = {"HOXB13": "10481", "HOXD10": "3236", "HOXD13": "3239", "PRAC1": "84366"}
PREFIX, WORD, CHUNK = 12, 20, 40_000_000  # search transcripts for shared runs of at least 20 bases
FLOOR = 32.0  # raw units, close to the local background of these arrays (about 35)


def soft_samples(path: Path) -> dict[str, dict]:
    """Title, source, description, characteristics and raw file name of every GEO sample."""
    found, current = {}, None
    with gzip.open(path, "rt", errors="replace") as handle:
        for line in handle:
            if line.startswith("^"):
                current = line.split("=")[1].strip() if line.startswith("^SAMPLE") else None
                if current:
                    found[current] = {"characteristics": [], "files": []}
            elif current and line.startswith("!Sample_"):
                key, _, value = line[8:].strip().partition(" = ")
                if key.startswith("characteristics"):
                    found[current]["characteristics"].append(value)
                elif key.startswith("supplementary_file"):
                    found[current]["files"].append(value.rsplit("/", 1)[-1])
                elif key in {"title", "source_name_ch1", "description"}:
                    found[current][key] = value
    return found


def check_rectum(gsm: str, row: pd.Series, geo: dict) -> dict[str, bool]:
    """GSE90627: patient number and site must agree in every field of the record."""
    source, title, code = SITES[row["group"]]
    number = int(row["donor"][1:])
    text = " ; ".join(geo["characteristics"])
    return {
        "source_agrees": [k for k, v in SITES.items() if v[0] in geo["source_name_ch1"]] == [row["group"]],
        "title_agrees": geo["title"].endswith(f"{title}_patient{number}"),
        "characteristics_agree": (
            int(re.search(r"rectal cancer patient ?(\d+)", text)[1]) == number
            and re.search(r"gender: (\w+)", text)[1].lower() == row["sex"] and re.search(r"age: (\d+)", text)[1] == row["age"].rstrip("y")
            and ("Tumor tissue" in text) == (row["group"] == "tumor")
        ),
        "file_agrees": bool(re.fullmatch(rf"{gsm}_CC0*{number}\.{code}\.txt\.gz", geo["files"][0])),
        "description_agrees": bool(re.fullmatch(rf"CC0*{number}\.{code}", geo["description"])),
    }


def check_crypts(gsm: str, row: pd.Series, geo: dict) -> dict[str, bool]:
    """GSE97689: MT is mucosa next to the tumor and M is far mucosa; 1 is crypt top and 3 is bottom."""
    near, number = row["group"] == "near", int(row["donor"][2:])
    digit = {"top": "1", "bottom": "3"}[row["fraction"]]
    name = re.match(rf"{gsm}_(\d+)(MT|M)[-_ ]?(\d)", geo["files"][0])
    told = re.search(r"from (MT|M) (top|bottom) crypt fraction for px ?(\d+)", geo["description"])
    return {
        "source_agrees": ("next to tumor" in geo["source_name_ch1"]) == near,
        "title_agrees": (
            ("next to tumor" in geo["title"]) == near and row["fraction"] in geo["title"]
            and int(re.search(r"px ?(\d+)", geo["title"])[1]) == number
        ),
        "characteristics_agree": any("next to tumor" in c for c in geo["characteristics"]) == near,
        "file_agrees": (name[2] == "MT") == near and name[3] == digit,
        "description_agrees": (
            (told[1] == "MT") == near and told[2] == row["fraction"] and int(told[3]) == number
        ),
    }


def series_matrix(path: Path) -> pd.DataFrame:
    text = gzip.open(path, "rt").read().split("!series_matrix_table_begin\n")[1].split("\n!series")[0]
    table = pd.read_csv(io.StringIO(text), sep="\t", index_col=0)
    table.index = table.index.astype(str)
    return table


def member(path: Path, place: tuple[str, int, int]) -> bytes:
    with path.open("rb") as handle:
        handle.seek(place[1])
        return gzip.decompress(handle.read(place[2]))


def read_agilent(path: Path, place: tuple[str, int, int]) -> pd.DataFrame:
    """Processed and median signal of every probe on one Feature Extraction file."""
    text = re.sub(r"\r\n?", "\n", member(path, place).decode("latin1"))
    columns = ["ControlType", "ProbeName", "gProcessedSignal", "gMedianSignal", "gIsWellAboveBG"]
    table = pd.read_csv(io.StringIO(text[text.index("\nFEATURES") + 1:]), sep="\t", usecols=columns)
    table = table[table["ControlType"].eq(0)].drop(columns="ControlType")
    return table.groupby("ProbeName").median().astype("float32")


def read_cel(path: Path, place: tuple[str, int, int]) -> np.ndarray:
    """Cell intensities of one Affymetrix CEL file, version 4."""
    data = member(path, place)
    if struct.unpack("<ii", data[:8]) != (64, 4):
        raise ValueError(f"{place[0]} is not a version 4 CEL file")
    cells, offset = struct.unpack("<i", data[16:20])[0], 20
    for _ in range(3):
        offset += 4 + struct.unpack("<i", data[offset:offset + 4])[0]
    fields = np.dtype([("mean", "<f4"), ("sd", "<f4"), ("pixels", "<i2")])
    return np.frombuffer(data, dtype=fields, count=cells, offset=offset + 16)["mean"]


def read_all(reader, path: Path, ending: str) -> dict:
    with tarfile.open(path) as archive:
        places = [(m.name, m.offset_data, m.size) for m in archive if m.name.endswith(ending)]
    with ProcessPoolExecutor() as pool:
        found = list(pool.map(partial(reader, path), places, chunksize=2))
    return {place[0].split("_")[0]: item for place, item in zip(places, found, strict=True)}


def cluster_medians(cells: dict[str, np.ndarray], layout: Path) -> pd.DataFrame:
    """Median log2 intensity per transcript cluster, without background correction or normalization."""
    with sqlite3.connect(f"file:{layout}?mode=ro", uri=True) as database:
        probes = pd.read_sql("select m.meta_fsetid as cluster, p.fid from core_mps m "
                             "join pmfeature p on p.fsetid = m.fsetid", database).drop_duplicates()
    index, names = probes["fid"].to_numpy(int) - 1, probes["cluster"].astype(str).to_numpy()
    table = pd.DataFrame({g: np.log2(np.maximum(v[index], 1)) for g, v in cells.items()})
    return table.groupby(names).median()


def match_columns(deposited: pd.DataFrame, raw: pd.DataFrame) -> pd.DataFrame:
    """Which raw file has the highest rank correlation with each deposited column, over all shared rows."""
    both = np.vstack([deposited.rank().to_numpy().T, raw.rank().to_numpy().T])
    block = np.corrcoef(both)[:deposited.shape[1], deposited.shape[1]:]
    similar = pd.DataFrame(block, index=deposited.columns, columns=raw.columns)
    return pd.DataFrame({
        "own_raw_file_is_best_match": similar.idxmax(axis=1) == similar.index,
        "rank_correlation_with_own_raw_file": [similar.loc[g, g] for g in similar.index],
    }, index=similar.index)


def label_audit(cache: Path, raw: Path, signals: dict, crypt_raw: pd.DataFrame) -> pd.DataFrame:
    manifest = pd.read_csv(MANIFEST, dtype=str, keep_default_na=False)
    agilent = np.log2(pd.DataFrame({g: t["gProcessedSignal"] for g, t in signals.items()}))
    parts = []
    for accession, check, values in (
        ("GSE90627", check_rectum, agilent), ("GSE97689", check_crypts, crypt_raw),
    ):
        geo = soft_samples(raw / f"{accession}_family.soft.gz")
        table = manifest[manifest["accession"].eq(accession)].set_index("geo_accession")
        if set(table.index) != set(geo):
            raise ValueError(f"{accession}: the manifest and GEO list different samples")
        deposited = series_matrix(cache / f"{accession}_series_matrix.txt.gz")
        deposited = deposited.loc[deposited.index.intersection(values.index)].dropna()
        matched = match_columns(deposited, values.loc[deposited.index])
        for gsm, row in table.iterrows():
            parts.append({
                "accession": accession, "geo_accession": gsm, "patient": row["donor"],
                "manifest_group": row["group"], "crypt_fraction": row["fraction"],
                "geo_title": geo[gsm]["title"], "geo_source": geo[gsm]["source_name_ch1"],
                "geo_description": geo[gsm]["description"], "raw_file": geo[gsm]["files"][0],
                **check(gsm, row, geo[gsm]), **matched.loc[gsm].to_dict(),
            })
    return pd.DataFrame(parts)


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def word_hash(codes: np.ndarray) -> np.ndarray:
    """Number of the 12 bases that start at each position."""
    value = np.zeros(len(codes) - PREFIX + 1, dtype=np.int32)
    for shift in range(PREFIX):
        value = value * 4 + codes[shift:len(codes) - PREFIX + 1 + shift]
    return value


def transcript_hits(probes: dict[str, str], fasta: Path) -> tuple[dict[str, dict], dict[str, dict], int]:
    """Longest match of each probe and of its reverse complement in every RefSeq gene, 20 bases or more."""
    with gzip.open(fasta) as handle:
        records = handle.read().split(b">")[1:]
    genes, bodies = [], []
    for record in records:
        header, _, body = record.partition(b"\n")
        named = re.findall(r"\(([^()]+)\)", header.decode().split(", ")[0])
        genes.append(named[-1] if named else header.decode().split()[0])
        bodies.append(body.replace(b"\n", b"").upper())
    text = b"|".join(bodies)
    starts = np.cumsum([0] + [len(body) + 1 for body in bodies[:-1]])
    sense, antisense = {k: {} for k in probes}, {k: {} for k in probes}
    words: dict[int, list] = {}
    code = np.zeros(256, dtype=np.int32)
    code[list(b"ACGT")] = range(4)
    for name, sequence in probes.items():
        for found, strand in ((sense, sequence), (antisense, reverse_complement(sequence))):
            hashes = word_hash(code[np.frombuffer(strand.encode(), dtype=np.uint8)])
            for place in range(len(strand) - WORD + 1):
                words.setdefault(int(hashes[place]), []).append((found[name], strand.encode(), place))
    wanted = np.zeros(4**PREFIX, dtype=bool)
    wanted[list(words)] = True
    letters = np.frombuffer(text, dtype=np.uint8)
    for first in range(0, len(letters), CHUNK):
        hashes = word_hash(code[letters[first:first + CHUNK + PREFIX - 1]])
        for place in first + np.flatnonzero(wanted[hashes]):
            for found, strand, offset in words[int(hashes[place - first])]:
                size = PREFIX
                while offset + size < len(strand) and text[place + size:place + size + 1] == strand[offset + size:offset + size + 1]:
                    size += 1
                if size >= WORD:
                    gene = genes[np.searchsorted(starts, place, side="right") - 1]
                    found[gene] = max(found.get(gene, 0), size)
    return sense, antisense, len(genes)


def probe_audit(cache: Path, raw: Path) -> pd.DataFrame:
    """Probes per gene, strand and transcript matches for the four markers named in F2."""
    with (cache / "GPL17077.txt").open(errors="replace") as handle:
        rows = [line.rstrip("\n").split("\t") for line in handle if not line.startswith(("#", "!", "^"))]
    agilent = pd.DataFrame([r for r in rows[1:] if len(r) == len(rows[0])], columns=rows[0]).set_index("ID")
    affymetrix = pd.read_csv(OUTPUT / "gpl6244_marker_probes.csv", dtype=str)
    with gzip.open(cache / "GPL6244.annot.gz", "rt") as handle:
        clusters = [line.split("\t")[:4] for line in handle if line[:1].isdigit()]
    probes = {f"GPL17077 {AGILENT[g]}": agilent.loc[AGILENT[g], "SEQUENCE"] for g in MARKERS}
    probes |= {f"GPL6244 {r.feature_id}": r.target_sequence for r in affymetrix.itertuples()}
    sense, antisense, count = transcript_hits(probes, raw / "GRCh38_latest_rna.fna.gz")
    parts = []
    for gene in MARKERS:
        own = affymetrix[affymetrix["gene"].eq(gene)]
        for platform, accession, keys, strand, on_array in (
            ("GPL17077", "GSE90627", [f"GPL17077 {AGILENT[gene]}"], "", (
                agilent["LOCUSLINK_ID"].eq(ENTREZ[gene]) & ~agilent["CONTROL_TYPE"].eq("TRUE")).sum()),
            ("GPL6244", "GSE97689", [f"GPL6244 {i}" for i in own["feature_id"]], own["strand"].iloc[0],
             sum(c[3] == ENTREZ[gene] for c in clusters)),
        ):
            names = {gene, "PRAC"} if gene == "PRAC1" else {gene}
            parts.append({
                "gene": gene, "platform": platform, "accession": accession,
                "probe_id": AGILENT[gene] if platform == "GPL17077" else own["transcript_cluster"].iloc[0],
                "probes_or_clusters_for_gene": int(on_array),
                "location": (agilent.loc[AGILENT[gene], "CHROMOSOMAL_LOCATION"] if platform == "GPL17077"
                             else f"{own['chromosome'].iloc[0]} ({strand})"),
                "sequences": len(keys),
                "sequences_fully_in_gene": sum(
                    max((sense[k].get(n, 0) for n in names), default=0) == len(probes[k]) for k in keys),
                "other_genes_same_strand": ";".join(sorted(set().union(*(sense[k] for k in keys)) - names)),
                "genes_opposite_strand": ";".join(sorted(set().union(*(antisense[k] for k in keys)))),
                "transcripts_searched": count,
            })
    return pd.DataFrame(parts)


def marker_levels(cache: Path, signals: dict) -> pd.DataFrame:
    """GSE90627: raw and deposited level of each marker in every sample."""
    manifest = pd.read_csv(MANIFEST, dtype=str, keep_default_na=False).set_index("geo_accession")
    deposited = series_matrix(cache / "GSE90627_series_matrix.txt.gz")
    distance = pd.read_csv(OUTPUT / "gse90627_distances.csv").set_index("patient")["resection_end_cm"]
    parts = []
    for gsm, table in signals.items():
        patient = manifest.loc[gsm, "donor"]
        for gene, probe in AGILENT.items():
            parts.append({
                "patient": patient, "resection_end_cm": distance[patient], "site": manifest.loc[gsm, "group"],
                "gene": gene, "raw_processed_signal": table.loc[probe, "gProcessedSignal"],
                "raw_median_signal": table.loc[probe, "gMedianSignal"],
                "well_above_background": int(table.loc[probe, "gIsWellAboveBG"]),
                "deposited_log2": deposited[gsm].get(probe),
            })
    return pd.DataFrame(parts).sort_values(["gene", "patient", "site"], key=lambda c: (
        c.str[1:].astype(int) if c.name == "patient" else c), ignore_index=True)


def marker_summary(levels: pd.DataFrame) -> pd.DataFrame:
    """Floor, order along the bowel and dependence on the distance of the resection end."""
    rows = []
    for gene, part in levels.groupby("gene"):
        entry = {"gene": gene}
        by_site = part.groupby("site")
        for site in ("proximal", "n5", "n1", "tumor"):
            entry[f"raw_median_{site}"] = by_site["raw_median_signal"].median()[site]
            entry[f"above_background_{site}"] = by_site["well_above_background"].mean()[site]
        raw = part.pivot(index="patient", columns="site", values="raw_processed_signal")
        floored = np.log2(raw.clip(lower=FLOOR))
        entry["near_minus_far_raw_log2"] = (np.log2(raw["n1"]) - np.log2(raw["proximal"])).mean()
        entry["near_minus_far_floored"] = (floored["n1"] - floored["proximal"]).mean()
        if part["deposited_log2"].notna().all():
            level = part.pivot(index="patient", columns="site", values="deposited_log2")
            cm = part.groupby("patient")["resection_end_cm"].first()[level.index]
            steps = {"near_minus_far": level["n1"] - level["proximal"], "n5_minus_far": level["n5"] - level["proximal"],
                     "near_minus_n5": level["n1"] - level["n5"]}
            shift = steps["near_minus_far"]
            entry |= {"near_minus_far_median": shift.median(), "near_minus_far_trimmed": stats.trim_mean(shift, 0.1),
                      "patients_higher_near": int((shift > 0).sum()), "patients": len(shift)}
            entry["n5_between_far_and_near"] = int(
                level["n5"].between(level[["n1", "proximal"]].min(axis=1), level[["n1", "proximal"]].max(axis=1)).sum())
            for name, step in steps.items():
                fit = stats.spearmanr(cm, step)
                entry |= {name: step.mean(), f"{name}_spearman_with_cm": fit.statistic, f"{name}_spearman_p": fit.pvalue}
        rows.append(entry)
    return pd.DataFrame(rows)


def write(table: pd.DataFrame, name: str) -> None:
    table.to_csv(OUTPUT / name, index=False, float_format="%.6g", lineterminator="\n")
    print(f"{name}: {len(table)} rows")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--raw", type=Path)
    args = parser.parse_args()
    if bool(args.cache) != bool(args.raw):
        parser.error("--cache and --raw belong together")
    if args.cache:
        signals = read_all(read_agilent, args.raw / "GSE90627_RAW.tar", ".txt.gz")
        cells = read_all(read_cel, args.raw / "GSE97689_RAW.tar", ".CEL.gz")
        crypts = cluster_medians(cells, args.raw / "pd.hugene.1.0.st.v1.sqlite")
        write(marker_levels(args.cache, signals), "marker_levels.csv")
        write(label_audit(args.cache, args.raw, signals, crypts), "label_audit.csv")
        write(probe_audit(args.cache, args.raw), "marker_probes.csv")
    write(marker_summary(pd.read_csv(OUTPUT / "marker_levels.csv")), "marker_summary.csv")


if __name__ == "__main__":
    main()
