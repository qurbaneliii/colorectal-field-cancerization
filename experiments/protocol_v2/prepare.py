"""Fix the genes and samples of protocol v2 from annotation and sample records. No expression value is read.

Usage: python experiments/protocol_v2/prepare.py CACHE_DIR
Writes genes.csv (common background; direction 1, -1 or 0), samples.csv (one row per array or library) and anchors.csv
(paired tumor and normal samples that show the size of the same score on each platform).
CACHE_DIR holds the public files named in SOURCES. They are downloaded when missing.
"""
from __future__ import annotations

import csv
import gzip
import re
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ElementTree
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "experiments/phase_iv"))
import core  # noqa: E402

GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}&targ={}&view={}&form=text"
RECOUNT = "https://recount-opendata.s3.amazonaws.com/recount3/release/human/annotations/gene_sums/"
SOURCES = {
    "GPL19833.txt": GEO.format("GPL19833", "self", "full"),
    "GSE66407_gsm.txt": GEO.format("GSE66407", "gsm", "brief"),
    "GSE319878_PhenoNDI.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE319nnn/GSE319878/suppl/GSE319878_PhenoNDI.csv.gz",
    "human.gene_sums.G026.gtf.gz": RECOUNT + "human.gene_sums.G026.gtf.gz",
    **{f"tcga.tcga.{p}.MD.gz": f"https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/tcga/metadata/{p[-2:]}/{p}/tcga.tcga.{p}.MD.gz"
       for p in ("COAD", "READ")},
    "Homo_sapiens.gene_info.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
}
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SEGMENT = {"sigmoideum": "sigmoid", "rectum": "rectum", "descendens": "left",
           "R": "right", "L": "left", "Re": "rectum"}
COLUMNS = ["dataset", "person", "sample", "site", "visit", "treatment", "layer", "distance_cm", "note"]


def download(cache: Path) -> None:
    cache.mkdir(parents=True, exist_ok=True)
    for name, url in SOURCES.items():
        if not (cache / name).exists():
            urllib.request.urlretrieve(url, cache / name)
    target = cache / "SRP068609.xml"
    if not target.exists():
        found = urllib.request.urlopen(EUTILS + "esearch.fcgi?db=sra&retmax=500&term=SRP068609").read()
        identifiers = ",".join(node.text for node in ElementTree.fromstring(found).iter("Id"))
        form = urllib.parse.urlencode({"db": "sra", "id": identifiers, "rettype": "full", "retmode": "xml"}).encode()
        target.write_bytes(urllib.request.urlopen(EUTILS + "efetch.fcgi", form).read())


def genes(cache: Path) -> pd.DataFrame:
    """Entrez genes that every platform can measure, with the locked direction of the tumor-direction score."""
    reference = core.reference_genes()
    entrez = core.ensembl_entrez(cache / "Homo_sapiens.gene_info.gz")
    with open(cache / "GPL19833.txt", encoding="utf-8", errors="replace") as handle:
        array = [line.split("_at\t")[0] for line in handle if re.match(r"ENSG\d+_at\t", line)]
    with gzip.open(cache / "human.gene_sums.G026.gtf.gz", "rt") as handle:
        sequenced = {re.search(r'gene_id "(ENSG\d+)', line)[1] for line in handle if "\tgene\t" in line}
    stored = pd.read_csv(ROOT / "results/phase_iv/gene_contrasts.csv.gz", dtype={"entrez_id": str})
    measured = [
        reference.index,                                                       # GSE44076, origin of the score
        pd.Index(stored.loc[stored["near_vs_far_rectum"].notna(), "entrez_id"]),  # GSE90627, deposited table
        pd.Index(entrez.reindex(array).dropna()),                              # GSE66407
        pd.Index(entrez.reindex(sorted(sequenced)).dropna()),                  # recount3, GENCODE 26
    ]
    common = measured[0]
    for index in measured[1:]:
        common = common[common.isin(index)]
    signature = pd.read_csv(ROOT / "results/phase_iv/signature_genes.csv", dtype={"entrez_id": str})
    direction = signature[signature["signature"].eq("tumor_direction")].set_index("entrez_id")["direction"]
    table = reference.loc[common, ["gene_symbol"]].assign(direction=direction.reindex(common).fillna(0).astype(int))
    return table.rename_axis("entrez_id").sort_index()


def gse66407(cache: Path) -> list[dict]:
    rows = []
    for block in (cache / "GSE66407_gsm.txt").read_text(encoding="utf-8", errors="replace").split("^SAMPLE = ")[1:]:
        field = dict(re.findall(r"!Sample_characteristics_ch1 = ([^:\n]+): (.*)", block))
        if field.get("diagnosis") == "Control" and field["tissue"] in SEGMENT:
            rows.append({"dataset": "GSE66407", "person": "C" + field["patient"], "sample": block.split()[0],
                         "site": SEGMENT[field["tissue"]], "visit": "1", "layer": "mucosa",
                         "note": "biopsy numbers out of bowel order" if field["patient"] == "53" else ""})
    return rows


def srp068609(cache: Path) -> list[dict]:
    rows = []
    for package in ElementTree.parse(cache / "SRP068609.xml").getroot().iter("EXPERIMENT_PACKAGE"):
        field = {node.findtext("TAG"): node.findtext("VALUE") or "" for node in package.iter("SAMPLE_ATTRIBUTE")}
        text = " ".join([package.findtext(".//SAMPLE/TITLE") or "", field.get("Colon location", ""), field.get("cell_type", "")]).lower()
        if field["tissue"] != "colon":
            continue
        library = package.findtext(".//LIBRARY_NAME")
        for run in package.iter("RUN"):
            rows.append({"dataset": "SRP068609", "person": "L" + field["isolate"], "sample": run.get("accession"),
                         "site": "rectum" if "rect" in text else "sigmoid", "visit": library[-1],
                         "treatment": field["treatment"], "layer": "epithelium" if "epit" in text else "stroma"})
    return rows


def gse319878(cache: Path) -> list[dict]:
    with gzip.open(cache / "GSE319878_PhenoNDI.csv.gz", "rt") as handle:
        return [{"dataset": "GSE319878", "person": row["ID_2"], "sample": row["ID"], "site": SEGMENT[row["Location"]],
                 "visit": "1", "layer": "mucosa"} for row in csv.DictReader(handle)]


def gse90627() -> list[dict]:
    manifest = pd.read_csv(ROOT / "data/metadata/phase_iv_sample_manifest.csv", dtype=str, keep_default_na=False)
    distance = pd.read_csv(ROOT / "results/audit_2027/gse90627_distances.csv", dtype=str).set_index("patient")["resection_end_cm"]
    stage = pd.read_csv(HERE / "gse90627_stage.csv").set_index("patient")["tnm_stage"]      # Supplementary Table 1 of PMC5617410
    part = manifest[manifest["accession"].eq("GSE90627") & manifest["group"].isin(["n1", "proximal"])]
    return [{"dataset": "GSE90627", "person": row.donor, "sample": row.geo_accession,
             "site": "near" if row.group == "n1" else "far", "visit": "1", "layer": "mucosa",
             "distance_cm": "1" if row.group == "n1" else distance[row.donor], "note": f"stage {stage[row.donor]}"} for row in part.itertuples()]


def usable(table: pd.DataFrame) -> pd.DataFrame:
    """Keep people with a sample from the near site (rectum) and one from a far site at the same visit and in the same layer."""
    near = table["site"].isin(["near", "rectum"])
    keys = ["dataset", "person", "visit", "layer"]
    complete = table.groupby(keys)["site"].transform(lambda site: site.isin(["near", "rectum"]).any() and not site.isin(["near", "rectum"]).all())
    assert near.any()
    return table[complete]


def samples(cache: Path) -> pd.DataFrame:
    table = pd.DataFrame(gse90627() + gse66407(cache) + srp068609(cache) + gse319878(cache), columns=COLUMNS).fillna("")
    table = usable(table)
    if table["sample"].duplicated().any():
        raise ValueError("A sample appears twice")
    return table.sort_values(["dataset", "layer", "person", "visit", "site", "sample"]).reset_index(drop=True)


def anchors(cache: Path) -> pd.DataFrame:
    """People with both a primary tumor and normal mucosa: GSE90627 (Agilent), GSE44076 (HG-U219), TCGA (RNA-seq)."""
    manifest = pd.read_csv(ROOT / "data/metadata/phase_iv_sample_manifest.csv", dtype=str, keep_default_na=False)
    near = manifest[manifest["accession"].eq("GSE90627") & manifest["group"].isin(["tumor", "n1"])]
    first = pd.DataFrame({"dataset": "GSE90627", "person": near["donor"], "sample": near["geo_accession"], "site": near["group"].replace("n1", "normal")})
    arrays = pd.read_csv(ROOT / "data/metadata/gse44076_samples.csv", dtype=str)
    arrays = arrays[arrays["tissue_class"].isin(["tumor", "adjacent_normal"])]
    second = pd.DataFrame({"dataset": "GSE44076", "person": arrays["patient_id"], "sample": arrays["geo_accession"],
                           "site": arrays["tissue_class"].replace("adjacent_normal", "normal")})
    parts = [first, second]
    for project in ("COAD", "READ"):
        table = pd.read_csv(cache / f"tcga.tcga.{project}.MD.gz", sep="\t", usecols=["external_id", "tcga_barcode"], dtype=str)
        parts.append(pd.DataFrame({"dataset": f"TCGA-{project}", "person": table["tcga_barcode"].str[:12], "sample": table["external_id"],
                                   "site": table["tcga_barcode"].str[13:15].map({"01": "tumor", "11": "normal"})}))
    table = pd.concat(parts).dropna()
    both = table.groupby(["dataset", "person"])["site"].transform("nunique").eq(2)
    return table[both].sort_values(["dataset", "person", "site", "sample"]).reset_index(drop=True)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    folder = Path(sys.argv[1])
    download(folder)
    genes(folder).to_csv(HERE / "genes.csv")
    samples(folder).to_csv(HERE / "samples.csv", index=False)
    anchors(folder).to_csv(HERE / "anchors.csv", index=False)
