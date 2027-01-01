"""Protocol v2: read the expression files and run the fixed analyses. Locked until the protocol is frozen.

Usage: python experiments/protocol_v2/run.py CACHE_DIR
Real data need results/protocol_v2/FREEZE.json with matching hashes. The dry run uses synthetic files only.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

import h1
import numpy as np
import pandas as pd
import secondary
import yaml
from h1 import core

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUTPUT = ROOT / "results/protocol_v2"
LENGTHS = "human.gene_sums.G026.gtf.gz"


def bound_files() -> list[str]:
    """Everything that the freeze must cover besides the data: the protocol, its programs and settings, and the code they use."""
    own = [f"experiments/protocol_v2/{path.name}" for path in sorted(HERE.iterdir()) if path.is_file()]
    used = [f"experiments/phase_iv/{name}" for name in ("config.yaml", "core.py", "posthoc.py", "run_analysis.py")]
    return ["docs/PROTOCOL_V2.md", *own, *used, "scripts/expected_precision.py"]


def check_freeze(cache: Path, freeze: Path = OUTPUT / "FREEZE.json") -> None:
    """Stop unless the freeze covers every bound file and every data file in `cache`, and none of them has changed."""
    if not freeze.exists():
        raise SystemExit("Protocol v2 is not frozen. Real expression data stay closed until the owner approves it.")
    stored = json.loads(freeze.read_text(encoding="utf-8"))
    present = {"files": {name: ROOT / name for name in bound_files()}, "data": {p.name: p for p in cache.iterdir() if p.is_file()}}
    for kind, paths in present.items():
        missing = sorted(set(paths) ^ set(stored[kind]))
        if missing:
            raise SystemExit(f"The freeze and the {kind} do not list the same files: {missing}")
        for name, path in paths.items():
            with path.open("rb") as handle:
                if hashlib.file_digest(handle, "sha256").hexdigest() != stored[kind][name]:
                    raise SystemExit(f"{name} changed after the freeze. Record a deviation first.")


def design() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    genes = pd.read_csv(HERE / "genes.csv", dtype={"entrez_id": str}).set_index("entrez_id")
    samples = pd.read_csv(HERE / "samples.csv", dtype=str, keep_default_na=False)
    return genes, samples, yaml.safe_load((HERE / "config.yaml").read_text(encoding="utf-8"))


# ---- Readers: log2 values, Entrez x sample. `offset` is what was added before the logarithm ----
def gene_lengths(cache: Path) -> pd.Series:
    with gzip.open(cache / LENGTHS, "rt") as handle:
        found = [(re.search(r'gene_id "(ENSG\d+)', line)[1], float(line.split("\t")[5])) for line in handle if "\tgene\t" in line]
    table = pd.DataFrame(found, columns=["gene", "length"])
    return table[~table["gene"].duplicated()].set_index("gene")["length"]


def per_kilobase_million(counts: pd.DataFrame, lengths: pd.Series) -> pd.DataFrame:
    """Length-scaled counts per million, so that ranks compare genes by abundance as arrays do."""
    counts = counts[~counts.index.duplicated()]
    shared = counts.index.intersection(lengths.index)
    rate = counts.loc[shared].div(lengths[shared], axis=0)
    return rate / rate.sum() * 1e6


def recount_gene_sums(path: Path, read_length: int = 50) -> pd.DataFrame:
    """recount3 stores covered bases per gene. Divided by the read length they approximate reads."""
    table = pd.read_csv(path, sep="\t", comment="#", index_col=0)
    table.index = table.index.str.extract(r"^(ENSG\d+)", expand=False)
    return table / read_length


def count_table(path: Path, symbols: pd.Series) -> pd.DataFrame:
    """Raw counts of GSE319878; rows are Ensembl IDs or gene symbols."""
    table = pd.read_csv(path, index_col=0)
    table = table.select_dtypes("number")
    index = table.index.astype(str)
    table.index = index.str.extract(r"^(ENSG\d+)", expand=False) if index.str.startswith("ENSG").mean() > 0.5 else index.map(symbols)
    return table[table.index.notna()]


def load(dataset: str, cache: Path, samples: list[str], universe: pd.Index) -> tuple[pd.DataFrame, float, pd.DataFrame | None]:
    """Return log2 expression, offset and, for sequencing, the reads per gene."""
    info = cache / "Homo_sapiens.gene_info.gz"
    if dataset == "GSE90627":
        values = core.series_matrix(cache / "GSE90627_series_matrix.txt.gz")[samples]
        return core.collapse(values, core.platform_table_entrez(cache / "GPL17077.txt"), universe), 0.0, None
    entrez = core.ensembl_entrez(info)
    if dataset == "GSE66407":
        values = core.series_matrix(cache / "GSE66407_series_matrix.txt.gz")[samples]
        values.index = values.index.str.removesuffix("_at")
        return core.collapse(values, entrez, universe), 0.0, None
    if dataset == "GSE44076":
        probes = pd.read_csv(ROOT / "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv", dtype=str)
        probes = probes[probes["mapping_status"].eq("mapped_unique")].set_index("probe_id")["entrez_id"]
        return core.collapse(core.series_matrix(cache / "GSE44076_series_matrix.txt.gz")[samples], probes, universe), 0.0, None
    if dataset.startswith("TCGA-"):
        counts = recount_gene_sums(cache / f"tcga.gene_sums.{dataset[5:]}.G026.gz")[samples]
    elif dataset == "SRP068609":
        counts = recount_gene_sums(cache / "sra.gene_sums.SRP068609.G026.gz")[samples]
    else:
        names = pd.read_csv(info, sep="\t", dtype=str, usecols=["Symbol", "dbXrefs"])
        names["ensembl"] = names["dbXrefs"].str.extract(r"Ensembl:(ENSG\d+)", expand=False)
        names = names.dropna(subset=["ensembl"]).drop_duplicates("Symbol").set_index("Symbol")["ensembl"]
        counts = count_table(cache / "GSE319878_countsNDI.csv.gz", names)[samples]
    values = np.log2(per_kilobase_million(counts, gene_lengths(cache)) + 1)
    expression = core.collapse(values, entrez, universe)
    reads = core.collapse(counts[~counts.index.duplicated()], entrez, universe)
    return expression, 1.0, reads


# ---- Analyses ----
class Study:
    """One dataset and tissue layer: planned samples, expression on the common genes, score."""

    def __init__(self, dataset: str, layer: str, cache: Path, genes: pd.DataFrame, samples: pd.DataFrame, config: dict):
        self.samples = samples[samples["dataset"].eq(dataset) & samples["layer"].eq(layer)]
        universe = core.reference_genes()
        self.all, self.offset, self.reads = load(dataset, cache, self.samples["sample"].tolist(), universe.index)
        self.symbols = universe["gene_symbol"]
        if self.reads is not None:
            low = self.reads.sum()[lambda total: total < config["minimum_reads"]].index
            self.samples = self.samples[~self.samples["sample"].isin(low)]
        self.expression = self.all.loc[self.all.index.intersection(genes.index), self.samples["sample"]]
        score_genes = genes.index[genes["direction"].ne(0)]
        self.coverage = float(score_genes.isin(self.expression.index).mean())
        if self.coverage < config["minimum_score_gene_coverage"]:
            raise ValueError(f"{dataset}: only {self.coverage:.0%} of the score genes are measured")


def anchor_differences(cache: Path, genes: pd.DataFrame, config: dict) -> dict[str, pd.Series]:
    """Tumor minus normal mucosa in the same score, one value per person, for the platform of every dataset."""
    table, universe = pd.read_csv(HERE / "anchors.csv", dtype=str), core.reference_genes().index
    differences = {}
    for dataset, part in table.groupby("dataset"):
        values = h1.score(load(dataset, cache, part["sample"].tolist(), universe)[0], genes)
        sites = values[part["sample"]].groupby([part["person"].to_numpy(), part["site"].to_numpy()]).mean().unstack()
        differences[dataset] = sites["tumor"] - sites["normal"]
    return {role: pd.concat([differences[d] for d in names]) for role, names in config["scale"]["anchors"].items()}


def h1_tables(studies: dict[str, Study], genes: pd.DataFrame, config: dict, cache: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    shared = genes.index
    for study in studies.values():
        shared = shared[shared.isin(study.expression.index)]
    genes = genes.loc[shared]
    scores = {name: h1.score(study.expression.loc[shared], genes) for name, study in studies.items()}
    responses = {name: h1.response(s.expression.loc[shared], genes, config["scale"]["log2_change"], s.offset) for name, s in studies.items()}
    anchors = {role: float(values.mean()) for role, values in anchor_differences(cache, genes, config).items()}
    scale = h1.scale_table(responses, anchors, config["scale"]["acceptable"], config["scale"]["anchor_acceptable"])
    near_far = studies["near_far"]
    shift = h1.person_differences(scores["near_far"], near_far.samples, "far")
    healthy = {name: h1.person_differences(scores[name], studies[name].samples, config["healthy"][name]["far"]) for name in config["healthy"]}
    distance = near_far.samples[near_far.samples["site"].eq("far")].set_index("person")["distance_cm"].astype(float)
    factor = h1.linear_factor(distance, config["distances"]["healthy_gap_cm"])
    margin, rows = config["margin"], []

    def add(role: str, scenario: str, names: list[str], k: float = 1.0, part: dict | None = None, patients: pd.Series | None = None) -> None:
        rows.append({"role": role, "far_sample_in": scenario, "healthy_data": "+".join(names) or "none",
                     **h1.compare(shift if patients is None else patients, [(part or healthy)[n] for n in names], margin, k)})

    add("scenario", "rectum (difference zero by assumption)", [])
    add("PRIMARY", "sigmoid", ["primary"])
    add("replication", "sigmoid", ["replication"])
    add("average of two studies", "sigmoid", ["primary", "replication"])
    add("scenario", "left colon", ["left_colon"])
    add("sensitivity: change in proportion to distance", "sigmoid", ["primary"], factor)
    for name in healthy:
        scaled = float(scale.loc[name, "factor_to_near_far_scale"])
        add("sensitivity: healthy difference on the scale of GSE90627", config["healthy"][name]["far"], [name], scaled)
    for k in config["scale"]["factors"]:
        add("tipping point", "sigmoid", ["primary"], k)
    trial = studies["replication"].samples
    for label, keep in (("placebo visits only", trial["treatment"].eq("placebo")), ("first visit only", trial["visit"].eq("1"))):
        part = {"replication": h1.person_differences(scores["replication"], trial[keep], "sigmoid")}
        add(f"sensitivity: {label}", "sigmoid", ["replication"], part=part)
    add("described: stroma", "sigmoid", ["stroma"])
    stage = near_far.samples.drop_duplicates("person").set_index("person")["note"]
    add("sensitivity: stage I patients only", "sigmoid", ["primary"], patients=shift[stage[shift.index].eq("stage I")])
    surely_above = distance[shift.index].gt(config["distances"]["rectum_top_cm"])
    add("sensitivity: far sample above the rectum at any tumor height", "sigmoid", ["primary"], patients=shift[surely_above])
    mixed = {name: h1.mixed_sex_people(study.all[study.samples["sample"]], study.symbols, study.samples) for name, study in studies.items()}
    part = {"primary": healthy["primary"].drop(mixed["primary"], errors="ignore")}
    add("sensitivity: without people whose samples disagree in sex", "sigmoid", ["primary"], part=part,
        patients=shift.drop(mixed["near_far"], errors="ignore"))
    flagged = studies["primary"].samples
    part = {"primary": h1.person_differences(scores["primary"], flagged[flagged["note"].eq("")], "sigmoid")}
    add("sensitivity: without the person with biopsy numbers out of order", "sigmoid", ["primary"], part=part)
    table = pd.DataFrame(rows)
    rescaled = table[table["role"].str.startswith("sensitivity: healthy difference on")].set_index("healthy_data")
    comparable = scale["comparable"].to_dict()
    main = table["healthy_data"].isin(healthy) & table["role"].isin(["PRIMARY", "replication", "scenario"])
    table.loc[main, "units_comparable"] = table.loc[main, "healthy_data"].map(comparable)
    table.loc[main, "final_outcome"] = [h1.final_outcome(row.outcome, rescaled.loc[row.healthy_data, "outcome"], comparable[row.healthy_data])
                                        for row in table[main].itertuples()]
    final = table.set_index("role")["final_outcome"]
    table.loc[table["role"].eq("PRIMARY"), "overall_outcome"] = h1.overall_outcome(final["PRIMARY"], final["replication"])
    between = h1.interval([h1.mean_and_error(healthy["primary"]), h1.mean_and_error(healthy["replication"])], [1.0, -1.0])
    table.loc[table["role"].eq("average of two studies"), ["between_studies", "between_low", "between_high"]] = [
        between["estimate"], between["ci_low"], between["ci_high"]]
    unclear = main & ~table["units_comparable"].eq(True)
    table.loc[unclear, ["percent_explained", "percent_low", "percent_high"]] = np.nan
    people = pd.concat([shift.rename("difference").to_frame().assign(dataset="GSE90627"),
                        *(d.rename("difference").to_frame().assign(dataset=config["healthy"][n]["label"]) for n, d in healthy.items())])
    return table, scale.reset_index(), people.reset_index()


def distance_table(people: pd.DataFrame, samples: pd.DataFrame, config: dict) -> pd.DataFrame:
    """Does the shift grow with the distance between the two samples? Both position and a field effect would predict that."""
    shift = people[people["dataset"].eq("GSE90627")].set_index("person")["difference"]
    far = samples[samples["dataset"].eq("GSE90627") & samples["site"].eq("far")].set_index("person")["distance_cm"].astype(float)
    fit = core.least_squares(shift.to_numpy(), np.column_stack([np.ones(len(shift)), (far[shift.index] - 12) / 10]))
    heights = h1.above_rectum(far, config["distances"]["tumor_heights_cm"], config["distances"]["rectum_top_cm"])
    return pd.concat([fit.assign(term=["shift at 12 cm", "change per 10 cm"]).drop(columns="p"), heights], ignore_index=True)


def detectable_table(people: pd.DataFrame) -> pd.DataFrame:
    """Observed spread and the smallest healthy difference that each dataset can find with 80% power."""
    sys.path.insert(0, str(ROOT / "scripts"))
    from expected_precision import detectable

    table = people.groupby("dataset")["difference"].agg(people="size", mean="mean", spread="std").reset_index()
    table["detectable_80_percent"] = [detectable(s / np.sqrt(n), n - 1) for s, n in zip(table["spread"], table["people"], strict=True)]
    return table


def marker_tables(studies: dict[str, Study], config: dict) -> pd.DataFrame:
    rule, parts = config["markers"], []
    for name in config["healthy"]:
        study, far = studies[name], config["healthy"][name]["far"]
        columns = study.samples["sample"]
        values = study.all[columns].rename(index=study.symbols)
        if study.reads is None:
            floor = secondary.array_floor(study.all[columns], study.symbols, rule["silent_control"], rule["floor_quantile"])
            detected, raised = values.gt(floor), values.clip(lower=floor, axis=1)
        else:
            reads = study.reads[columns].rename(index=study.symbols)
            detected = reads.ge(rule["minimum_reads"])
            raised = np.log2((reads.clip(lower=rule["minimum_reads"]) / study.reads[columns].sum() * 1e6))
        table = secondary.marker_table(raised, detected, study.samples, far, rule["tested"] + rule["described"], rule["detected_in_share_of_people"])
        parts.append(table.assign(dataset=config["healthy"][name]["label"], contrast=f"rectum minus {far}"))
    return pd.concat(parts, ignore_index=True)


def analyze(cache: Path) -> dict[str, pd.DataFrame]:
    genes, samples, config = design()
    studies = {"near_far": Study(config["near_far"], "mucosa", cache, genes, samples, config)}
    for name, spec in config["healthy"].items():
        studies[name] = Study(spec["dataset"], spec["layer"], cache, genes, samples, config)
    residual, scale, people = h1_tables(studies, genes, config, cache)
    markers = marker_tables(studies, config)
    # P values of the secondary family that come from H1. run_other.py adds the others and applies Holm's correction to all.
    tests = [(f"healthy difference, {config['healthy'][row.healthy_data]['label']}", row.healthy_p) for row in residual.itertuples()
             if row.role in ("PRIMARY", "replication") or row.far_sample_in == "left colon"]
    chosen = markers[markers["dataset"].eq("GSE66407") & markers["gene"].isin(config["markers"]["tested"]) & markers.get("p", pd.Series(dtype=float)).notna()]
    tests += [(f"marker {row.gene}, GSE66407", row.p) for row in chosen.itertuples()]
    return {"h1_residual": residual, "h1_scale": scale, "h1_people": people, "h1_distance": distance_table(people, samples, config),
            "h1_detectable": detectable_table(people), "marker_direction": markers,
            "h1_secondary_tests": pd.DataFrame(tests, columns=["test", "p"]).drop_duplicates("test")}


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    check_freeze(Path(sys.argv[1]))
    for table_name, result in analyze(Path(sys.argv[1])).items():
        result.to_csv(OUTPUT / f"{table_name}.csv", index=False)
