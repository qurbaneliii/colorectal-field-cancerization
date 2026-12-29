"""Test the locked Task B panel in GSE161023 right-colon mucosa.

Readable version of results/gse161023/frozen/run.py, which was hashed before any CRC
comparison was computed. The rules come from the frozen plan and execution notes. Nothing
is fitted, tuned or selected here.

Usage: python experiments/gse161023/run_analysis.py CACHE_DIR
CACHE_DIR receives the two GEO files if they are not there yet.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "results/gse161023"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
INPUTS = {
    "GSE161023_matrix_non_normalised.csv.gz": (
        f"{GEO}/series/GSE161nnn/GSE161023/suppl/GSE161023_matrix_non_normalised.csv.gz",
        "896c108eae230a04c24b08902ad79d199f2c2e0fd28a680e22367183ebe41806",
    ),
    "GPL10558.annot.gz": (
        f"{GEO}/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz",
        "c914fdbe1130906ce3b9c97f5a75280591c89c617c168fb687c641f683e76b45",
    ),
}
PANEL = ["CLC", "DYNC1H1", "FOS", "VIP", "SNORA12"]
YOUNG_CONTROL = "GSM4888361"
SEED = 42
BOOTSTRAPS = 2000
RANDOM_PANELS = 1000
PERMUTATIONS = 1000


def auc(score: np.ndarray, label: np.ndarray) -> float:
    positives = label.sum()
    rank_sum = rankdata(score)[label == 1].sum()
    return (rank_sum - positives * (positives + 1) / 2) / (positives * (len(label) - positives))


def bootstrap_interval(score: np.ndarray, label: np.ndarray) -> tuple[float, float]:
    """Percentile interval from resampling each class separately."""
    rng = np.random.default_rng(SEED)
    cases, controls = np.where(label == 1)[0], np.where(label == 0)[0]
    draws = []
    for _ in range(BOOTSTRAPS):
        index = np.r_[rng.choice(cases, len(cases)), rng.choice(controls, len(controls))]
        draws.append(auc(score[index], label[index]))
    low, high = np.quantile(draws, [0.025, 0.975])
    return float(low), float(high)


def verdict(result: dict) -> str:
    """Decision rule from the frozen plan."""
    if result["ci_low"] > 0.5 and result["auc"] > result["random_p95"]:
        return "Signal seen under matched collection (preliminary)"
    return "not shown"


def fetch(cache: Path) -> None:
    cache.mkdir(parents=True, exist_ok=True)
    for name, (url, digest) in INPUTS.items():
        if not (cache / name).exists():
            urllib.request.urlretrieve(url, cache / name)
        if hashlib.sha256((cache / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"{name} differs from the analysed GEO file")


def normalised_signal(path: Path, arrays: list[str]) -> pd.DataFrame:
    """log2 then quantile normalisation over the included arrays, without labels."""
    signal = pd.read_csv(path, usecols=["ID_REF", *arrays]).set_index("ID_REF")[arrays]
    values = np.log2(signal.clip(lower=1).to_numpy())
    reference = np.sort(values, axis=0).mean(axis=1)
    positions = np.arange(1, len(values) + 1)
    columns = [np.interp(rankdata(column), positions, reference) for column in values.T]
    return pd.DataFrame(np.column_stack(columns), index=signal.index, columns=arrays)


def probe_annotation(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        header = next(i for i, line in enumerate(handle) if line.startswith("ID\t"))
    table = pd.read_csv(
        path, sep="\t", skiprows=header, dtype=str, keep_default_na=False, quoting=3,
        usecols=["ID", "Gene symbol", "Gene ID"],
    ).rename(columns={"Gene symbol": "symbol", "Gene ID": "entrez"})
    ambiguous = table["symbol"].str.contains("///") | table["entrez"].str.contains("///")
    return table[~ambiguous & table["symbol"].ne("")].set_index("ID")


def matched_probes(signal: pd.DataFrame, annotation: pd.DataFrame, genes: pd.Series) -> dict:
    """Brightest probe per gene, matched by Entrez ID and by symbol only without an ID."""
    probes = annotation.join(signal.mean(axis=1).rename("mean"), how="inner")
    probes = probes.rename_axis("probe").reset_index().sort_values("mean", ascending=False)
    by_id = probes[probes["entrez"].ne("")].drop_duplicates("entrez").set_index("entrez")["probe"]
    by_symbol = probes.drop_duplicates("symbol").set_index("symbol")["probe"]
    mapping = pd.read_csv(
        ROOT / "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv", dtype=str
    ).dropna(subset=["gene_symbol", "entrez_id"])
    entrez = mapping.drop_duplicates("gene_symbol").set_index("gene_symbol")["entrez_id"]
    entrez = entrez.str.replace(r"\.0$", "", regex=True)
    chosen = {}
    for gene in genes:
        source, key = (by_id, entrez[gene]) if gene in entrez.index else (by_symbol, gene)
        if key in source.index:
            chosen[gene] = source[key]
    return chosen


def panel_result(
    genes: list[str], signed: pd.DataFrame, label: np.ndarray, keep: np.ndarray
) -> tuple[dict, np.ndarray]:
    measurable = [gene for gene in genes if gene in signed.index]
    score, kept = signed.loc[measurable].mean().to_numpy()[keep], label[keep]
    values, rng = signed.to_numpy()[:, keep], np.random.default_rng(SEED)
    random = np.array([
        auc(values[rng.choice(len(values), len(measurable), replace=False)].mean(axis=0), kept)
        for _ in range(RANDOM_PANELS)
    ])
    low, high = bootstrap_interval(score, kept)
    observed = auc(score, kept)
    return {
        "measurable": measurable,
        "absent": [gene for gene in genes if gene not in signed.index],
        "n_crc": int(kept.sum()),
        "n_control": int((1 - kept).sum()),
        "auc": float(observed),
        "ci_low": low,
        "ci_high": high,
        "random_median": float(np.median(random)),
        "random_p95": float(np.quantile(random, 0.95)),
        "fraction_random_at_or_above": float((random >= observed).mean()),
    }, score


def direction_test(
    expression: pd.DataFrame, sign: pd.Series, samples: pd.DataFrame, label: np.ndarray
) -> tuple[dict, pd.DataFrame]:
    """Share of Tier 1 genes with the GSE44076 direction, adjusted for age, sex and batch."""
    tier1 = pd.read_csv(ROOT / "results/tables/final_high_confidence_field_signature.csv")
    genes = [gene for gene in tier1["gene_symbol"] if gene in expression.index]
    outcome, expected = expression.loc[genes].to_numpy().T, sign[genes].to_numpy()
    batch = samples["batch"].to_numpy()
    covariates = np.column_stack([
        np.ones(len(samples)), samples["age"].astype(float), samples["sex_code"].eq(1),
        pd.get_dummies(samples["batch"], drop_first=True).to_numpy(float),
    ]).astype(float)

    def effects(labels: np.ndarray) -> np.ndarray:
        design = np.column_stack([covariates, labels])
        return np.linalg.lstsq(design, outcome, rcond=None)[0][-1]

    observed = effects(label)
    same = np.sign(observed) == expected
    rng, null = np.random.default_rng(SEED), []
    for _ in range(PERMUTATIONS):
        shuffled = label.copy()
        for name in np.unique(batch):
            index = np.where(batch == name)[0]
            shuffled[index] = rng.permutation(shuffled[index])
        null.append((np.sign(effects(shuffled)) == expected).mean())
    null = np.array(null)
    summary = {
        "measurable": len(genes),
        "absent": [gene for gene in tier1["gene_symbol"] if gene not in expression.index],
        "same_direction": int(same.sum()),
        "fraction": float(same.mean()),
        "null_median": float(np.median(null)),
        "null_p95": float(np.quantile(null, 0.95)),
        "p_one_sided": float((1 + (null >= same.mean()).sum()) / (PERMUTATIONS + 1)),
    }
    table = pd.DataFrame(
        {"gene": genes, "gse44076_sign": expected, "gse161023_adjusted_log2fc": observed}
    )
    return summary, table


def main(cache: Path) -> None:
    fetch(cache)
    samples = pd.read_csv(OUTPUT / "samples.csv", dtype={"crc_status": "Int64"})
    samples = samples[samples["site"].eq("RIGHT") & samples["crc_status"].notna()]
    samples = samples.reset_index(drop=True)
    label = samples["crc_status"].to_numpy(int)
    if (label.sum(), (1 - label).sum()) != (106, 7):
        raise ValueError("Sample counts differ from the frozen plan")

    signal = normalised_signal(
        cache / "GSE161023_matrix_non_normalised.csv.gz", samples["array_id"].tolist()
    )
    annotation = probe_annotation(cache / "GPL10558.annot.gz")
    tiers = pd.read_csv(ROOT / "results/tables/field_gene_evidence_tiers.csv")
    probes = matched_probes(signal, annotation, tiers["gene_symbol"])
    expression = signal.loc[list(probes.values())].set_axis(list(probes), axis=0)

    # Wrong sample mapping would break the sex-linked genes before any CRC result is used.
    female = samples["sex_code"].eq(1).to_numpy(int)
    gate = {}
    for symbol in ("XIST", "RPS4Y1"):
        candidates = annotation.index[annotation["symbol"].eq(symbol)].intersection(signal.index)
        brightest = signal.loc[candidates].mean(axis=1).idxmax()
        gate[symbol] = float(auc(signal.loc[brightest].to_numpy(), female))
    if min(gate.values()) > 0.05 or max(gate.values()) < 0.95:
        raise ValueError(f"Sex-linked genes disagree with the sample metadata: {gate}")

    sign = np.sign(tiers.set_index("gene_symbol")["u0_log2fc"]).reindex(expression.index)
    percentile = expression.rank(pct=True)
    signed = percentile.where(sign > 0, 1 - percentile)

    everyone = np.arange(len(samples))
    adults = np.where(samples["geo_accession"].ne(YOUNG_CONTROL))[0]
    stress = pd.read_csv(ROOT / "config/immediate_early_stress_genes.tsv", sep="\t")
    primary, panel_score = panel_result(PANEL, signed, label, everyone)
    stress_result, stress_score = panel_result(
        stress["gene_symbol"].tolist(), signed, label, everyone
    )
    tier1, directions = direction_test(expression, sign, samples, label)
    results = {
        "primary": {**primary, "verdict": verdict(primary)},
        "stress": stress_result,
        "primary_without_17_year_old": panel_result(PANEL, signed, label, adults)[0],
        "panel_genes": [
            {
                "gene": gene,
                "probe": probes[gene],
                "direction_gse44076": float(sign[gene]),
                "auc_in_expected_direction": float(auc(signed.loc[gene].to_numpy(), label)),
                "mean_percentile": float(percentile.loc[gene].mean()),
            }
            for gene in primary["measurable"]
        ],
        "tier1_direction": tier1,
        "checks": {"matched_genes": len(expression), "sex_gate_auc": gate},
    }
    (OUTPUT / "results.json").write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    samples[["geo_accession", "crc_status"]].assign(
        panel_score=panel_score, stress_score=stress_score
    ).to_csv(OUTPUT / "scores.csv", index=False)
    directions.to_csv(OUTPUT / "tier1_directions.csv", index=False)
    print(f"Panel ROC AUC {primary['auc']:.3f} ({primary['ci_low']:.3f}-{primary['ci_high']:.3f}): "
          f"{verdict(primary)}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]))
