"""Protocol v2: read the expression files and run the fixed analyses. Locked until the protocol is frozen.

Usage: python experiments/protocol_v2/run.py CACHE_DIR
Real data need results/protocol_v2/FREEZE.json with matching hashes. The dry run uses synthetic files only.
They also need results/protocol_v2/REGISTRATION.txt with the link to the public registration.
The first run on real data writes OPENED.json. From then on nothing may change, also not the reply of the GSE90627 authors.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import re
import sys
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import arrays
import h1
import numpy as np
import pandas as pd
import secondary
import yaml
from h1 import core

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUTPUT = ROOT / "results/protocol_v2"
PHASE_IV = ROOT / "results/phase_iv/FREEZE.json"
REPLY = "experiments/protocol_v2/gse90627_reply.csv"          # empty until the authors of GSE90627 answer
PROBES = "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv"
LENGTHS = "human.gene_sums.G026.gtf.gz"
OLDER_PROGRAMS = ["experiments/phase_iv/config.yaml", "experiments/phase_iv/core.py", "experiments/phase_iv/posthoc.py",
                  "experiments/phase_iv/run_analysis.py", "scripts/expected_precision.py", "requirements-lock.txt", "pyproject.toml"]
# Every other repository file that a program of protocol v2 reads. tests/test_protocol_v2.py fails if one is missing here.
INPUTS = [
    PROBES, "data/metadata/gse44076_samples.csv", "data/metadata/phase_iv_sample_manifest.csv",
    "config/immediate_early_stress_genes.tsv", "config/sampling_depth_genes.tsv", "config/msigdb_hallmark_v7.5.1.csv",
    "results/tables/supplementary_full_raw_cel_de_results.csv", "results/tables/supplementary_sample_metadata.csv",
    "results/tables/final_high_confidence_field_signature.csv", "results/phase_iv/FREEZE.json", "results/phase_iv/comparison_results.csv",
    "results/phase_iv/gene_contrasts.csv.gz", "results/phase_iv/signature_genes.csv", "results/phase_iv/posthoc/bowel_position.csv",
    "results/phase_iv/posthoc/distance_steps.csv", "results/audit_2027/gse90627_distances.csv",
    "experiments/phase_iv/build_manifest.py", "reports/phase_iv/03_ANALYSIS_PROTOCOL.md", "reports/phase_iv/dataset_registry.csv",
]
PLANNING = [f"results/protocol_v2/{name}.csv" for name in ("anchor_inflation", "decision_probabilities", "interval_coverage", "raw_array_check",
                                                            "required_healthy_difference", "synthetic_dry_run")]


def bound_files() -> list[str]:
    """Everything that the freeze must cover besides the data: the protocol, its programs and settings, and every file they read."""
    own = [f"experiments/protocol_v2/{path.name}" for path in sorted(HERE.iterdir()) if path.is_file()]
    return ["docs/PROTOCOL_V2.md", *own, *OLDER_PROGRAMS, *INPUTS, *PLANNING]


def sha256(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def content_sha256(path: Path) -> str:
    """Hash of the uncompressed content: GEO packs its series files again from time to time, with the same content."""
    if path.suffix != ".gz":
        return sha256(path)
    with gzip.open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def check_older_freeze(cache: Path | None = None, freeze: Path = PHASE_IV) -> None:
    """The frozen files of Phase IV must still be the same, and with `cache` also those of its data files that are used again."""
    stored = json.loads(freeze.read_text(encoding="utf-8"))
    pairs = [(ROOT / name, digest) for name, digest in stored["repository_files"].items()]
    pairs += [(cache / name, digest) for name, digest in stored["input_files"].items() if cache and (cache / name).exists()]
    for path, digest in pairs:
        if sha256(path) != digest:
            raise SystemExit(f"{path.name} differs from the Phase IV freeze.")


def check_environment(also: tuple[str, ...] = ()) -> None:
    """The packages that calculate must have the versions of requirements-lock.txt, or of pyproject.toml for optional ones."""
    text = "\n".join((ROOT / name).read_text(encoding="utf-8") for name in ("pyproject.toml", "requirements-lock.txt"))
    lock = dict(re.findall(r"([\w.-]+)==([\w.]+)", text))
    wrong = [name for name in ("numpy", "pandas", "scipy", "scikit-learn", "joblib", "pyyaml", *also) if lock.get(name) != version(name)]
    if wrong:
        raise SystemExit(f"Not the locked versions: {wrong}")


def check_freeze(cache: Path, freeze: Path = OUTPUT / "FREEZE.json") -> None:
    """Stop unless the freeze covers every bound file and every data file in `cache`, and none of them has changed.

    One exception, fixed in the protocol: FREEZE_REPLY.json next to the freeze may give a new hash for the authors' reply."""
    if not freeze.exists():
        raise SystemExit("Protocol v2 is not frozen. Real expression data stay closed until the owner approves it.")
    check_older_freeze()                     # its data files were compared when FREEZE.json was written
    stored = json.loads(freeze.read_text(encoding="utf-8"))
    amendment = freeze.with_name("FREEZE_REPLY.json")
    if amendment.exists():
        stored["files"][REPLY] = json.loads(amendment.read_text(encoding="utf-8"))["sha256"]
    present = {"files": {name: ROOT / name for name in bound_files()}, "data": {p.name: p for p in cache.iterdir() if p.is_file()}}
    for kind, paths in present.items():
        missing = sorted(set(paths) ^ set(stored[kind]))
        if missing:
            raise SystemExit(f"The freeze and the {kind} do not list the same files: {missing}")
        for name, path in paths.items():
            same = sha256(path) == stored[kind][name] if kind == "files" else content_sha256(path) == stored[kind][name]["content_sha256"]
            if not same:
                raise SystemExit(f"{name} changed after the freeze. Record a deviation first.")


def is_registration_link(text: str) -> bool:
    """One complete line with the DOI of a Zenodo record. Numbers that people write as an example (1234567, 9999999, 0000000) are refused."""
    found = re.fullmatch(r"https://doi\.org/10\.5281/zenodo\.([1-9][0-9]*)\n?", text)
    return bool(found) and len(set(found[1])) > 1 and found[1] not in "1234567890"


def record_opening(freeze: Path = OUTPUT / "FREEZE.json") -> Path:
    """Write down the first opening of the data. Later runs must use the same freeze and the same reply."""
    log, link = freeze.with_name("OPENED.json"), freeze.with_name("REGISTRATION.txt")
    if not link.exists() or not is_registration_link(link.read_text(encoding="utf-8")):
        raise SystemExit("No DOI of the Zenodo registration. REGISTRATION.txt must hold one line, https://doi.org/10.5281/zenodo.NUMBER, "
                         "and nothing else. The data stay closed until the owner sends it.")
    now = {"freeze_sha256": sha256(freeze), "reply_sha256": sha256(ROOT / REPLY)}
    if not log.exists():
        log.write_text(json.dumps({"opened_at_utc": datetime.now(UTC).isoformat(timespec="seconds"),
                                   "registration": link.read_text(encoding="utf-8").strip(), **now}, indent=1) + "\n", encoding="utf-8")
    stored = json.loads(log.read_text(encoding="utf-8"))
    if any(stored[name] != value for name, value in now.items()):
        raise SystemExit("The freeze or the authors' reply changed after the data were opened. Record a deviation first.")
    return log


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


def probe_genes() -> pd.Series:
    table = pd.read_csv(ROOT / PROBES, dtype=str)
    return table[table["mapping_status"].eq("mapped_unique")].set_index("probe_id")["entrez_id"]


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
        return core.collapse(core.series_matrix(cache / "GSE44076_series_matrix.txt.gz")[samples], probe_genes(), universe), 0.0, None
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


def tumor_minus_normal(values: pd.Series, part: pd.DataFrame) -> pd.Series:
    sites = values[part["sample"]].groupby([part["person"].to_numpy(), part["site"].to_numpy()]).mean().unstack()
    return sites["tumor"] - sites["normal"]


def raw_scores(cache: Path, genes: pd.DataFrame, samples: pd.DataFrame, config: dict) -> tuple[pd.Series, pd.Series, float]:
    """GSE66407 and GSE44076 from their raw arrays with one pipeline, and the same probe set for a gene in both.

    Returns the healthy difference and the tumor anchor, one value per person, and the response to the known change."""
    rule, tumor = config["raw"], pd.read_csv(HERE / "anchors.csv", dtype=str)
    healthy, pairs = samples[samples["dataset"].eq(rule["dataset"])], tumor[tumor["dataset"].eq(rule["anchor"])]
    parts = [arrays.from_raw(cache / f"{name}_RAW.tar", part["sample"].tolist(), cache / arrays.DESIGN)
             for name, part in ((rule["dataset"], healthy), (rule["anchor"], pairs))]
    values = core.collapse(pd.concat(parts, axis=1), probe_genes(), genes.index)
    if len(values) != len(genes):
        raise ValueError("The raw arrays do not measure every common gene")
    scores = h1.score(values, genes)
    change = h1.response(values[healthy["sample"]], genes, config["scale"]["log2_change"])
    return h1.person_differences(scores, healthy, rule["far"]), tumor_minus_normal(scores, pairs), change


def anchor_differences(cache: Path, genes: pd.DataFrame, config: dict) -> dict[str, pd.Series]:
    """Tumor minus normal mucosa in the same score, one value per person, for the platform of every dataset."""
    table, universe = pd.read_csv(HERE / "anchors.csv", dtype=str), core.reference_genes().index
    differences = {}
    for dataset, part in table.groupby("dataset"):
        values = h1.score(load(dataset, cache, part["sample"].tolist(), universe)[0], genes)
        differences[dataset] = tumor_minus_normal(values, part)
    return {role: pd.concat([differences[d] for d in names]) for role, names in config["scale"]["anchors"].items()}


def h1_tables(studies: dict[str, Study], genes: pd.DataFrame, config: dict, cache: Path,
              reply: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    shared = genes.index
    for study in studies.values():
        shared = shared[shared.isin(study.expression.index)]
    genes = genes.loc[shared]
    scores = {name: h1.score(study.expression.loc[shared], genes) for name, study in studies.items()}
    responses = {name: h1.response(s.expression.loc[shared], genes, config["scale"]["log2_change"], s.offset) for name, s in studies.items()}
    anchors = {role: float(values.mean()) for role, values in anchor_differences(cache, genes, config).items()}
    raw_difference, raw_anchor, responses["primary_raw"] = raw_scores(cache, genes, design()[1], config)
    anchors["primary_raw"] = float(raw_anchor.mean())
    rule = config["scale"]
    scale = h1.scale_table(responses, anchors, rule["acceptable"], rule["anchor_acceptable"], rule["anchor_inflation"])
    near_far = studies["near_far"]
    shift = h1.person_differences(scores["near_far"], near_far.samples, "far")
    healthy = {name: h1.person_differences(scores[name], studies[name].samples, config["healthy"][name]["far"]) for name in config["healthy"]}
    distance = near_far.samples[near_far.samples["site"].eq("far")].set_index("person")["distance_cm"].astype(float)
    factor = h1.linear_factor(distance, config["distances"]["near_sample_cm"], config["distances"]["healthy_gap_cm"])
    named = config["healthy"] | {"primary_raw": config["raw"]}
    healthy["primary_raw"] = raw_difference
    margin, rows = config["margin"], []

    def add(role: str, scenario: str, names: list[str], k: float = 1.0, part: dict | None = None, patients: pd.Series | None = None) -> None:
        rows.append({"role": role, "far_sample_in": scenario, "healthy_data": "+".join(names) or "none",
                     **h1.compare(shift if patients is None else patients, [(part or healthy)[n] for n in names], margin, k)})

    add("scenario", "rectum (difference zero by assumption)", [])
    add("PRIMARY", "sigmoid", ["primary"])
    add("replication", "sigmoid", ["replication"])
    add("average of two studies", "sigmoid", ["primary", "replication"])
    add("scenario", "left colon", ["left_colon"])
    add("sensitivity: raw arrays, one pipeline", "sigmoid", ["primary_raw"])
    add("sensitivity: change in proportion to distance", "sigmoid", ["primary"], factor)
    for name in healthy:
        scaled = float(scale.loc[name, "factor_to_near_far_scale"])
        add("sensitivity: healthy difference on the scale of GSE90627", named[name]["far"], [name], scaled)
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
    allowed = h1.reply_patients(reply, distance, config["distances"]["rectum_top_cm"], config["authors_reply"]["minimum_patients"])
    if allowed:
        add(f"sensitivity from the authors' reply: {allowed[0]}", "sigmoid", ["primary"], patients=shift[shift.index.isin(allowed[1])])
    flagged = studies["primary"].samples
    part = {"primary": h1.person_differences(scores["primary"], flagged[flagged["note"].eq("")], "sigmoid")}
    add("sensitivity: without the person with biopsy numbers out of order", "sigmoid", ["primary"], part=part)
    table = pd.DataFrame(rows)
    rescaled = table[table["role"].str.startswith("sensitivity: healthy difference on")].set_index("healthy_data")
    comparable = scale["comparable"].to_dict()
    main = table["healthy_data"].isin(healthy) & table["role"].isin(["PRIMARY", "replication", "scenario", "sensitivity: raw arrays, one pipeline"])
    table.loc[main, "units_comparable"] = table.loc[main, "healthy_data"].map(comparable)
    table.loc[main, "final_outcome"] = [h1.final_outcome(row.outcome, rescaled.loc[row.healthy_data, "outcome"], comparable[row.healthy_data])
                                        for row in table[main].itertuples()]
    final = table.set_index("role")["final_outcome"]
    table.loc[table["role"].eq("PRIMARY"), "overall_outcome"] = h1.overall_outcome(
        final["PRIMARY"], final["replication"], final["sensitivity: raw arrays, one pipeline"])
    table.loc[table["role"].eq("PRIMARY"), "outcome_with_raw_arrays"] = final["sensitivity: raw arrays, one pipeline"]
    if min(len(healthy["primary"]), len(healthy["replication"])) >= h1.FEWEST:
        between = h1.interval([h1.mean_and_error(healthy["primary"]), h1.mean_and_error(healthy["replication"])], [1.0, -1.0])
        table.loc[table["role"].eq("average of two studies"), ["between_studies", "between_low", "between_high"]] = [
            between["estimate"], between["ci_low"], between["ci_high"]]
    unclear = main & ~table["units_comparable"].eq(True)
    table.loc[unclear, ["percent_explained", "percent_low", "percent_high"]] = np.nan
    people = pd.concat([shift.rename("difference").to_frame().assign(dataset="GSE90627"),
                        *(d.rename("difference").to_frame().assign(dataset=named[n]["label"]) for n, d in healthy.items())])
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


def analyze(cache: Path, reply: pd.DataFrame | None = None) -> dict[str, pd.DataFrame]:
    genes, samples, config = design()
    reply = pd.read_csv(ROOT / REPLY, dtype=str, keep_default_na=False) if reply is None else reply
    studies = {"near_far": Study(config["near_far"], "mucosa", cache, genes, samples, config)}
    for name, spec in config["healthy"].items():
        studies[name] = Study(spec["dataset"], spec["layer"], cache, genes, samples, config)
    residual, scale, people = h1_tables(studies, genes, config, cache, reply)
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
    check_environment()
    check_freeze(Path(sys.argv[1]))
    opened = record_opening()
    written = {}
    for table_name, result in analyze(Path(sys.argv[1])).items():
        result.to_csv(OUTPUT / f"{table_name}.csv", index=False)
        written[table_name] = sha256(OUTPUT / f"{table_name}.csv")
    opened.write_text(json.dumps(json.loads(opened.read_text(encoding="utf-8")) | {"h1_tables": written}, indent=1) + "\n", encoding="utf-8")
