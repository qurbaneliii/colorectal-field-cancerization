"""Second calculation of the main numbers from the deposited data, written apart from the analysis code.

Usage: python scripts/audit_recompute_claims.py --cache DIR [--agilent GSE90627_RAW.tar]

DIR is the folder filled by experiments/phase_iv/download.py. A check is only worth something if it does
not share code with what it checks, so nothing is imported from experiments/phase_iv. The signature gene
lists and the sample manifest are inputs, not results, and are read as committed.

With --agilent the GSE90627 shift is repeated on every probe of the raw files. The deposited table leaves
out weak probes, among them four of the eight bowel-position genes.
"""
from __future__ import annotations

import argparse
import gzip
import io
import re
import tarfile
from concurrent.futures import ProcessPoolExecutor
from functools import cache as remember
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results/phase_iv"
OUTPUT = ROOT / "results/audit_2027/recomputed_claims.csv"
POSITION = {"HOXB13": "10481", "HOXD8": "3234", "HOXD9": "3235", "HOXD10": "3236", "HOXD11": "3237",
            "HOXD12": "3238", "HOXD13": "3239", "PRAC1": "84366"}
TOLERANCE = 0.0055  # half a unit in the second decimal place, plus rounding
P_TOLERANCE = 0.02  # random draws differ between the two calculations
DRAWS = 20000
MANIFEST = pd.read_csv(ROOT / "data/metadata/phase_iv_sample_manifest.csv", dtype=str, keep_default_na=False)
SIGNATURES = pd.read_csv(RESULTS / "signature_genes.csv", dtype={"entrez_id": str})


@remember
def universe() -> frozenset[str]:
    """Genes with one Entrez identifier that were tested in both GSE44076 contrasts."""
    table = pd.read_csv(ROOT / "results/tables/supplementary_full_raw_cel_de_results.csv", dtype=str,
                        usecols=["entrez_id", "mapping_status", "contrast", "model"])
    table = table[table["mapping_status"].eq("mapped_unique") & table["entrez_id"].notna()]
    table["entrez_id"] = table["entrez_id"].str.replace(r"\.0$", "", regex=True)
    field = table[table["contrast"].eq("adjacent_vs_healthy") & table["model"].eq("U0_unadjusted")]
    return frozenset(field["entrez_id"]) & frozenset(table[table["contrast"].eq("tumor_vs_adjacent")]["entrez_id"])


def series_matrix(path: Path) -> pd.DataFrame:
    text = gzip.open(path, "rt", errors="replace").read()
    text = text.split("!series_matrix_table_begin\n")[1].split("\n!series")[0]
    table = pd.read_csv(io.StringIO(text), sep="\t", index_col=0, low_memory=False)
    table = table.apply(pd.to_numeric, errors="coerce")
    table.index = table.index.astype(str)
    return table if table.max().max() < 100 else np.log2(table.clip(lower=0) + 1)


def annotation(path: Path) -> dict[str, str]:
    """Probe to Entrez identifier, for probes with exactly one."""
    if path.suffix == ".txt":
        rows = [x.rstrip("\n").split("\t") for x in path.open(errors="replace") if x[:1] not in "#!^"]
        column = "LOCUSLINK_ID"
    else:
        text = gzip.open(path, "rt", errors="replace").read().split("!platform_table_begin\n")[1]
        rows, column = [x.split("\t") for x in text.split("\n")], "Gene ID"
    place = rows[0].index(column)
    return {r[0]: r[place] for r in rows[1:] if len(r) > place and r[place].isdigit()}


def ensembl(path: Path) -> dict[str, str]:
    found: dict[str, set] = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            fields = line.split("\t")
            for gene in re.findall(r"Ensembl:(ENSG\d+)", fields[5]):
                found.setdefault(gene, set()).add(fields[1])
    return {gene: min(ids) for gene, ids in found.items() if len(ids) == 1}


def ranks(table: pd.DataFrame, lookup: dict[str, str]) -> pd.DataFrame:
    """Brightest probe per gene, then the percentile of every gene within its sample."""
    keep = [probe in lookup and lookup[probe] in universe() for probe in table.index]
    table = table[keep].dropna()
    order = np.argsort(-table.mean(axis=1).to_numpy(), kind="stable")
    table = table.iloc[order]
    table.index = [lookup[probe] for probe in table.index]
    return table[~table.index.duplicated()].rank(pct=True)


def score(percentile: pd.DataFrame, name: str) -> pd.Series:
    signs = SIGNATURES[SIGNATURES["signature"].eq(name)].set_index("entrez_id")["direction"].astype(float)
    signs = signs[signs.index.isin(percentile.index)]
    values = percentile.loc[signs.index].to_numpy()
    up = signs.to_numpy()[:, None] > 0
    return pd.Series(np.where(up, values, 1 - values).mean(axis=0), percentile.columns)


def samples(accession: str, site: str = "") -> pd.DataFrame:
    table = MANIFEST[MANIFEST["accession"].eq(accession)]
    return (table[table["site"].eq(site)] if site else table).set_index("geo_accession")


def per_donor(values: pd.Series, table: pd.DataFrame) -> pd.Series:
    values = values[values.index.isin(table.index)]
    return values.groupby([table["group"].reindex(values.index), table["donor"].reindex(values.index)]).mean()


def auc(case: pd.Series, control: pd.Series) -> float:
    return stats.mannwhitneyu(case, control).statistic / (len(case) * len(control))


def shifts(percentile: pd.DataFrame, accession: str, near: str, far: str) -> tuple[dict, int]:
    """Near minus far per patient, before and after regression on the position genes."""
    table, found = samples(accession), {}

    def difference(values: pd.Series) -> pd.Series:
        donors = per_donor(values, table).unstack(0)
        return donors[near] - donors[far]

    markers = [gene for gene in POSITION.values() if gene in percentile.index]
    position = difference(percentile.loc[markers].mean())
    for name in ("tumor_direction", "tier1_field"):
        shift = difference(score(percentile, name))
        fit = stats.linregress(position, shift)
        margin = stats.t.ppf(0.975, len(shift) - 2) * fit.intercept_stderr
        found[name] = {"shift": shift.mean(), "share_up": (shift > 0).mean(), "adjusted": fit.intercept,
                       "adjusted_ci_low": fit.intercept - margin, "adjusted_ci_high": fit.intercept + margin,
                       "p": p_flip(shift)}
    return found, len(markers)


def p_flip(change: pd.Series) -> float:
    """Two-sided sign-flip test of a mean change."""
    signs = np.random.default_rng(2027).choice([-1.0, 1.0], (DRAWS, len(change)))
    return float((np.abs(signs @ change.to_numpy()) >= abs(change.sum()) - 1e-12).mean())


def p_labels(studies: list[pd.Series], case: str, control: str) -> float:
    """Two-sided permutation test of ROC-AUC, labels exchanged within each study and weighted by pairs."""
    rng, observed, chance, total = np.random.default_rng(2027), 0.0, np.zeros(DRAWS), 0
    for donors in studies:
        values = donors.loc[[case, control]]  # a cohort can hold a third group that is not compared
        is_case = values.index.get_level_values(0) == case
        n, m = is_case.sum(), (~is_case).sum()
        order = values.rank().to_numpy()
        observed += order[is_case].sum() - n * (n + 1) / 2
        chance += rng.permuted(np.tile(order, (DRAWS, 1)), axis=1)[:, :n].sum(axis=1) - n * (n + 1) / 2
        total += n * m
    return float((np.abs(chance / total - 0.5) >= abs(observed / total - 0.5) - 1e-12).mean())


def row(cohort: str, quantity: str, committed: float | None, recomputed: float, source: str, note: str = "",
        tolerance: float = TOLERANCE) -> dict:
    agrees = "" if committed is None else str(abs(committed - recomputed) <= tolerance)
    return {"cohort": cohort, "quantity": quantity, "committed": committed, "recomputed": recomputed,
            "agrees": agrees, "source": source, "note": note}


def paired_rows(accession: str, percentile: pd.DataFrame) -> list[dict]:
    comparison, near, far = {"GSE97689": ("near_vs_far_crypts", "near", "far"),
                             "GSE90627": ("near_vs_far_rectum", "n1", "proximal")}[accession]
    committed = pd.read_csv(RESULTS / "comparison_results.csv").set_index(["comparison", "signature"])
    held = pd.read_csv(RESULTS / "posthoc/position_adjusted.csv").set_index(["comparison", "signature"])
    found, markers = shifts(percentile, accession, near, far)
    rows = []
    for name, values in found.items():
        main, after = committed.loc[(comparison, name)], held.loc[(comparison, name)]
        for key, reference, source in (
            ("shift", main["mean_difference"], "comparison_results.csv"),
            ("share_up", main["fraction_positive"], "comparison_results.csv"),
            ("p", main["p_two_sided"], "comparison_results.csv"),
            ("adjusted", after["adjusted"], "posthoc/position_adjusted.csv"),
            ("adjusted_ci_low", after["adjusted_ci_low"], "posthoc/position_adjusted.csv"),
            ("adjusted_ci_high", after["adjusted_ci_high"], "posthoc/position_adjusted.csv"),
        ):
            rows.append(row(accession, f"{name}: {key}", reference, values[key], source,
                            f"{markers} of 8 position genes measured" if key == "adjusted" else "",
                            P_TOLERANCE if key == "p" else TOLERANCE))
    return rows


def unpaired_rows(comparison: str, accession: str, percentile: pd.DataFrame, case: str, control: str = "healthy",
                  site: str = "") -> list[dict]:
    table = pd.read_csv(RESULTS / "comparison_results.csv").set_index(["comparison", "signature"])
    committed, rows = table["auc"], []
    for name in ("tumor_direction", "tier1_field", "stress_genes", "historical_five_gene"):
        if (comparison, name) in committed.index:
            donors = per_donor(score(percentile, name), samples(accession, site))
            rows.append(row(accession, f"{comparison}: {name} ROC-AUC", committed[(comparison, name)],
                            auc(donors[case], donors[control]), "comparison_results.csv"))
            if table.loc[(comparison, name), "primary_family"]:
                rows.append(row(accession, f"{comparison}: {name} p", table.loc[(comparison, name), "p_two_sided"],
                                p_labels([donors], case, control), "comparison_results.csv", tolerance=P_TOLERANCE))
    return rows


def part_near_far(folder: Path) -> list[dict]:
    """Both paired cohorts, and their agreement gene by gene."""
    tables = {a: ranks(series_matrix(folder / f"{a}_series_matrix.txt.gz"), annotation(folder / p))
              for a, p in (("GSE97689", "GPL6244.annot.gz"), ("GSE90627", "GPL17077.txt"))}
    rows = [r for accession, table in tables.items() for r in paired_rows(accession, table)]
    statistics = {}
    for accession, near, far, platform in (("GSE97689", "near", "far", "GPL6244.annot.gz"),
                                           ("GSE90627", "n1", "proximal", "GPL17077.txt")):
        values, lookup = series_matrix(folder / f"{accession}_series_matrix.txt.gz"), annotation(folder / platform)
        values = values[[lookup.get(p) in universe() for p in values.index]].dropna()
        values = values.iloc[np.argsort(-values.mean(axis=1).to_numpy(), kind="stable")]
        values.index = [lookup[p] for p in values.index]
        values, table = values[~values.index.duplicated()], samples(accession)
        donors = values.T.groupby([table["group"].reindex(values.columns), table["donor"].reindex(values.columns)]).mean()
        change = donors.loc[near] - donors.loc[far]
        statistics[accession] = change.mean() / change.sem()
    both = pd.DataFrame(statistics).dropna()
    committed = pd.read_csv(RESULTS / "genome_wide_concordance.csv")
    committed = committed[committed["contrast"].eq("near_vs_far_rectum")
                          & committed["compared_with"].eq("near_vs_far_crypts")].iloc[0]
    return [
        *rows,
        row("GSE97689 and GSE90627", "shared genes", committed["genes"], len(both), "genome_wide_concordance.csv"),
        {**row("GSE97689 and GSE90627", "rank correlation of near-far changes", committed["spearman"],
               both.corr(method="spearman").iloc[0, 1], "genome_wide_concordance.csv",
               "ordinary t here, moderated t in the analysis; 0.02 allowed"),
         "agrees": str(abs(committed["spearman"] - both.corr(method="spearman").iloc[0, 1]) <= 0.02)},
    ]


def part_rnaseq(folder: Path) -> list[dict]:
    lookup = ensembl(folder / "Homo_sapiens.gene_info.gz")
    table = samples("GSE315715", "colon")
    table = table[table["group"].isin(["healthy", "crc_adjacent", "adenoma_adjacent"])]
    values = {}
    with tarfile.open(folder / "GSE315715_RAW.tar") as archive:
        for gsm, name in table["column"].items():
            counts = pd.read_csv(gzip.open(archive.extractfile(f"{name}.genes.results.gz")), sep="\t",
                                 usecols=["gene_id", "TPM"])
            values[gsm] = counts.groupby(counts["gene_id"].str.split(r"[._]").str[0])["TPM"].sum()
    percentile = ranks(np.log2(pd.DataFrame(values) + 1), lookup)
    rows = unpaired_rows("adenoma_adjacent_vs_healthy", "GSE315715", percentile, "adenoma_adjacent", site="colon")
    return rows + unpaired_rows("crc_adjacent_vs_healthy_gse315715", "GSE315715", percentile, "crc_adjacent",
                                site="colon")


def part_polyps(folder: Path) -> list[dict]:
    right, left = (pd.read_excel(folder / f"GSE76987_{side}ColonProcessed.xlsx", index_col=0)
                   for side in ("Right", "Left"))
    table = samples("GSE76987", "right")
    columns = {c: g for g, name in table["column"].items() for c in (name, f"FPKM {name}") if c in right}
    values = np.log2(right.loc[right.index.isin(left.index), list(columns)].astype(float) + 1)
    percentile = ranks(values.rename(columns=columns), ensembl(folder / "Homo_sapiens.gene_info.gz"))
    return unpaired_rows("polyp_uninvolved_vs_healthy", "GSE76987", percentile, "polyp_uninvolved", site="right")


def part_arrays(folder: Path) -> list[dict]:
    rows, prior = [], {}
    for comparison, accession, platform, case in (
        ("crc_adjacent_vs_healthy_gse20916", "GSE20916", "GPL570", "crc_adjacent"),
        ("prior_crc_vs_healthy_affymetrix", "GSE23194", "GPL570", "prior_crc"),
        ("prior_crc_vs_healthy_illumina", "GSE23011", "GPL6883", "prior_crc"),
    ):
        values = series_matrix(folder / f"{accession}_series_matrix.txt.gz")
        values = values[samples(accession).index]
        percentile = ranks(values, annotation(folder / f"{platform}.annot.gz"))
        rows += unpaired_rows(comparison, accession, percentile, case)
        if case == "prior_crc":
            for name in ("tumor_direction", "tier1_field"):
                prior.setdefault(name, []).append(per_donor(score(percentile, name), samples(accession)))
    committed = pd.read_csv(RESULTS / "comparison_results.csv")
    committed = committed[committed["comparison"].str.startswith("prior_crc") & committed["primary_family"]]
    committed = committed.set_index("signature")
    for name, studies in prior.items():
        pairs = [len(s["prior_crc"]) * len(s["healthy"]) for s in studies]
        pooled = np.average([auc(s["prior_crc"], s["healthy"]) for s in studies], weights=pairs)
        rows += [
            row("GSE23194 and GSE23011", f"pooled: {name} ROC-AUC", committed.loc[name, "auc"], pooled,
                "comparison_results.csv"),
            row("GSE23194 and GSE23011", f"pooled: {name} p", committed.loc[name, "p_two_sided"],
                p_labels(studies, "prior_crc", "healthy"), "comparison_results.csv", tolerance=P_TOLERANCE),
        ]
    return rows


def part_tumor(folder: Path) -> list[dict]:
    values = series_matrix(folder / "GSE106582_series_matrix.txt.gz")
    found = score(ranks(values, annotation(folder / "GPL6883.annot.gz")), "tumor_direction")
    groups = samples("GSE106582")["group"].reindex(found.index)
    tumor, mucosa = found[groups.eq("tumor")], found[groups.eq("crc_normal")]
    committed = pd.read_csv(RESULTS / "task_c_portable_metrics.csv").set_index("score").loc["tumor_direction"]
    cutoff = committed["locked_threshold"]
    source = "task_c_portable_metrics.csv"
    return [
        row("GSE106582", "tumor-direction score, tumor versus mucosa: ROC-AUC", committed["auc"], auc(tumor, mucosa), source),
        row("GSE106582", "sensitivity at the locked cutoff", committed["sensitivity"], (tumor >= cutoff).mean(), source),
        row("GSE106582", "specificity at the locked cutoff", committed["specificity"], (mucosa < cutoff).mean(), source),
    ]


def part_first_stage(folder: Path) -> list[dict]:
    """Collection-related genes in GSE44076, from the deposited matrix instead of the raw files."""
    values = series_matrix(folder / "GSE44076_series_matrix.txt.gz")
    probes = pd.read_csv(ROOT / "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv", dtype=str)
    probes = probes[probes["mapping_status"].eq("mapped_unique")].drop_duplicates("probe_id")
    symbols = probes.set_index("probe_id")["gene_symbol"]
    values = values[values.index.isin(symbols.index)]
    genes = values.groupby(symbols[values.index].to_numpy()).median()
    tissue = pd.read_csv(ROOT / "data/metadata/gse44076_samples.csv").set_index("geo_accession")["tissue_class"]
    tissue = tissue[genes.columns]
    stress = pd.read_csv(ROOT / "config/immediate_early_stress_genes.tsv", sep="\t")["gene_symbol"]
    part = genes.loc[genes.index.isin(stress)]
    z_score = part.sub(part.mean(axis=1), axis=0).div(part.std(axis=1), axis=0).mean()
    source = "acquisition_proxy_scores_by_tissue.csv"
    committed = pd.read_csv(ROOT / f"results/tables/{source}").set_index("marker_set").loc["handling_stress"]
    return [
        row("GSE44076", f"stress-gene score, {label} versus healthy: ROC-AUC", committed[f"auc_{group}_vs_healthy"],
            auc(z_score[tissue.eq(group)], z_score[tissue.eq("healthy")]), source, "deposited matrix here, raw files in the analysis")
        for group, label in (("adjacent_normal", "adjacent"), ("tumor", "tumor"))
    ]


def part_stored_predictions(_: Path) -> list[dict]:
    """GSE41258: metrics from the stored tumor probabilities. The probabilities are not calculated again."""
    stored = ROOT / "results/HOSTED-METRICS-03/external_validation_predictions.csv.gz"
    metrics = pd.read_csv(ROOT / "results/metrics/external_validation_metrics.csv")
    used = metrics[metrics["is_primary"]].iloc[0]
    keys = ["representation", "evaluation_set", "threshold_policy"]
    table = pd.read_csv(stored).merge(used[keys].to_frame().T, on=keys)
    tumor, called = table["y_true"].eq("primary_tumor"), table["y_pred"].eq("primary_tumor")
    chance, note = table["probability_primary_tumor"], "from the stored predictions"
    source = "external_validation_metrics.csv"
    return [
        row("GSE41258", "tumor versus normal: ROC-AUC", used["roc_auc"], auc(chance[tumor], chance[~tumor]), source, note),
        row("GSE41258", "sensitivity", used["sensitivity"], called[tumor].mean(), source, note),
        row("GSE41258", "specificity", used["specificity"], (~called[~tumor]).mean(), source, note),
    ]


def read_feature_file(place: tuple[Path, int, int]) -> pd.Series:
    with place[0].open("rb") as handle:
        handle.seek(place[1])
        text = re.sub(r"\r\n?", "\n", gzip.decompress(handle.read(place[2])).decode("latin1"))
    table = pd.read_csv(io.StringIO(text[text.index("\nFEATURES") + 1:]), sep="\t",
                        usecols=["ControlType", "ProbeName", "gProcessedSignal"])
    return table[table["ControlType"].eq(0)].groupby("ProbeName")["gProcessedSignal"].median()


def part_unfiltered(folder: Path, archive: Path, pool: ProcessPoolExecutor) -> list[dict]:
    with tarfile.open(archive) as members:
        places = {m.name.split("_")[0]: (archive, m.offset_data, m.size) for m in members}
    values = pd.DataFrame(dict(zip(places, pool.map(read_feature_file, places.values(), chunksize=4), strict=True)))
    percentile = ranks(np.log2(values.clip(lower=1)), annotation(folder / "GPL17077.txt"))
    found, markers = shifts(percentile, "GSE90627", "n1", "proximal")
    note = f"audit check, not in the manuscript: every probe kept, {markers} of 8 position genes, {len(percentile)} genes"
    return [row("GSE90627 raw, unfiltered", f"tumor_direction: {key}", None, value, "GSE90627_RAW.tar", note)
            for key, value in found["tumor_direction"].items()]


PARTS = (part_near_far, part_rnaseq, part_polyps, part_arrays, part_tumor, part_first_stage,
         part_stored_predictions)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--agilent", type=Path)
    args = parser.parse_args()
    with ProcessPoolExecutor() as pool:
        waiting = [pool.submit(part, args.cache) for part in PARTS]
        rows = part_unfiltered(args.cache, args.agilent, pool) if args.agilent else []
        rows = [r for item in waiting for r in item.result()] + rows
    table = pd.DataFrame(rows)
    table.to_csv(OUTPUT, index=False, float_format="%.6g", lineterminator="\n")
    print(table.drop(columns=["source", "note"]).to_string(index=False))
    if table["agrees"].eq("False").any():
        raise SystemExit("A recomputed number differs from the committed one")


if __name__ == "__main__":
    main()
