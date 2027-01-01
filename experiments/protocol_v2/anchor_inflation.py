"""Protocol v2: is the GSE44076 anchor inflated, because the score genes were selected on the same patients?

Usage: python experiments/protocol_v2/anchor_inflation.py CACHE_DIR
GSE44076 is open already. The 200 genes are selected again in a random half of its 98 patients, by the original rule (median over
the probe sets of a gene, paired limma statistic), and scored in both halves as in the protocol. Inflation = tumor-minus-adjacent difference in the selecting half / difference in the other half.
Writes results/protocol_v2/anchor_inflation.csv.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from h1 import core
from scipy.optimize import brentq
from scipy.special import digamma, polygamma

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SPLITS = 500


def limma_t(change: np.ndarray) -> np.ndarray:
    """Paired moderated t of limma (Smyth 2004): variances shrunk toward a common value."""
    count, freedom = change.shape[1], change.shape[1] - 1
    variance = change.var(axis=1, ddof=1)
    shifted = np.log(variance) - digamma(freedom / 2) + np.log(freedom / 2)
    extra = shifted.var(ddof=1) - polygamma(1, freedom / 2)
    if extra > 0:
        prior = 2 * brentq(lambda x: polygamma(1, x) - extra, 1e-3, 1e6)
        common = np.exp(shifted.mean() + digamma(prior / 2) - np.log(prior / 2))
        variance = (prior * common + freedom * variance) / (prior + freedom)
    else:
        variance = np.full(len(variance), np.exp(shifted.mean()))
    return change.mean(axis=1) / np.sqrt(variance / count)


def select(change: np.ndarray, per_side: int, minimum: float) -> np.ndarray:
    """Direction of every gene: 1 or -1 for the `per_side` strongest genes on each side, else 0."""
    statistic = np.where(np.abs(change.mean(axis=1)) >= minimum, limma_t(change), 0.0)
    order, direction = np.argsort(statistic, kind="stable"), np.zeros(len(statistic))
    direction[order[-per_side:]], direction[order[:per_side]] = 1, -1
    return np.where(np.sign(statistic) == direction, direction, 0)


def score_change(direction: np.ndarray, ranks: np.ndarray) -> np.ndarray:
    """Tumor-minus-adjacent change of the score for each patient. `ranks` is not a number outside the common background."""
    used = (direction != 0) & np.isfinite(ranks[:, 0])
    return (direction[used, None] * ranks[used]).mean(axis=0)


def inflation(change: np.ndarray, ranks: np.ndarray, per_side: int, minimum: float, splits: int, seed: int) -> pd.DataFrame:
    rng, patients, rows = np.random.default_rng(seed), change.shape[1], []
    for _ in range(splits):
        order = rng.permutation(patients)
        chosen, other = order[:patients // 2], order[patients // 2:]
        values = score_change(select(change[:, chosen], per_side, minimum), ranks)
        rows.append({"same_half": values[chosen].mean(), "other_half": values[other].mean()})
    return pd.DataFrame(rows)


def main(cache: Path) -> None:
    config = yaml.safe_load((HERE / "config.yaml").read_text(encoding="utf-8"))
    rule = yaml.safe_load((ROOT / "experiments/phase_iv/config.yaml").read_text(encoding="utf-8"))["signatures"]["tumor_direction"]
    genes = pd.read_csv(HERE / "genes.csv", dtype={"entrez_id": str}).set_index("entrez_id")
    pairs = pd.read_csv(HERE / "anchors.csv", dtype=str).query("dataset == 'GSE44076'").pivot(index="person", columns="site", values="sample")
    probes = pd.read_csv(ROOT / "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv", dtype=str)
    probes = probes[probes["mapping_status"].eq("mapped_unique")].set_index("probe_id")["entrez_id"]
    matrix, reference = core.series_matrix(cache / "GSE44076_series_matrix.txt.gz"), core.reference_genes()
    values = core.collapse(matrix, probes, reference.index)
    medians = matrix.groupby(probes.reindex(matrix.index)).median().reindex(values.index)
    ranks = core.percentile(values.loc[values.index.intersection(genes.index)]).reindex(values.index)
    change = medians[pairs["tumor"]].to_numpy() - medians[pairs["normal"]].to_numpy()
    ranks = ranks[pairs["tumor"]].to_numpy() - ranks[pairs["normal"]].to_numpy()
    table = inflation(change, ranks, rule["per_side"], rule["min_abs_log2fc"], SPLITS, config["seed"])
    stored = score_change(genes["direction"].reindex(values.index).fillna(0).to_numpy(float), ranks)
    again = pd.Series(select(change, rule["per_side"], rule["min_abs_log2fc"]), values.index)
    original = genes["direction"][genes["direction"].ne(0)]
    shared = int((again.reindex(original.index).fillna(0) == original).sum())
    ratio = table["same_half"] / table["other_half"]
    result = pd.DataFrame([{"patients": len(pairs), "splits": SPLITS, "original_genes_found_again_with_all_patients": shared,
                            "original_genes": len(original), "stored_signature_all_patients": stored.mean(),
                            "same_half": table["same_half"].mean(), "other_half": table["other_half"].mean(),
                            "inflation": table["same_half"].mean() / table["other_half"].mean(),
                            "ratio_low": ratio.quantile(0.025), "ratio_high": ratio.quantile(0.975)}]).round(5)
    result.to_csv(ROOT / "results/protocol_v2/anchor_inflation.csv", index=False)
    print(result.T.to_string(header=False))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]))
