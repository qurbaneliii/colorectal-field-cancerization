"""Recalculate the numbers behind findings F1-F4 and F6 of docs/FINDINGS.md.

Usage: python scripts/reproduce_findings.py [--cache DIR]

This checks what an audit stated. It adds no analysis, and the cohorts were already scored.
Without --cache only committed results are used. With --cache (the folder filled by
experiments/phase_iv/download.py) the change in each bowel-position marker is measured too.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments/phase_iv"))

import core

OUTPUT = ROOT / "results/audit_2027"
MARKERS = ["HOXB13", "HOXD8", "HOXD9", "HOXD10", "HOXD11", "HOXD12", "HOXD13", "PRAC1"]
PAIRS = {"GSE97689": ("near", "far"), "GSE90627": ("n1", "proximal")}


def row(finding: str, quantity: str, cohort: str, value: float, source: str, stated: float | None,
        digits: int = 3, low: float | None = None, high: float | None = None) -> dict:
    """One recalculated number beside the number that the audit stated, if it stated one."""
    return {
        "finding": finding, "quantity": quantity, "cohort": cohort, "value": value,
        "ci_low": low, "ci_high": high, "stated": stated,
        "agrees": "" if stated is None else str(bool(np.isclose(round(value, digits), stated))),
        "source": source,
    }


def leverage(x: np.ndarray) -> np.ndarray:
    design = np.column_stack([np.ones(len(x)), x])
    return np.einsum("ij,jk,ik->i", design, np.linalg.inv(design.T @ design), design)


def position_fit(table: pd.DataFrame) -> pd.DataFrame:
    """The published model: tumor-direction shift on the shift of the position markers."""
    design = np.column_stack([np.ones(len(table)), table["position_genes"]])
    return core.least_squares(table["tumor_direction"].to_numpy(), design)


def committed(root: Path = ROOT) -> pd.DataFrame:
    rows = []

    source = "results/phase_iv/posthoc/bowel_position.csv"
    table = pd.read_csv(root / source)
    left = table[table["accession"].eq("GSE76987") & table["signature"].eq("tumor_direction")].iloc[0]
    rows.append(row("F1", "tumor-direction score, left minus right colon", "GSE76987",
                    left["mean_difference"], source, -0.019, low=left["ci_low"], high=left["ci_high"]))
    rows.append(row("F1", "people with a higher score on the left, of 10", "GSE76987",
                    left["fraction_positive"] * left["n_pairs"], source, 0))

    source = "results/tables/supplementary_full_raw_cel_de_results.csv"
    table = pd.read_csv(root / source, usecols=["gene_symbol", "model", "log2_fold_change"])
    table = table[table["model"].eq("P_patient_fixed_effect")].set_index("gene_symbol")
    for gene in ("HOXB13", "HOXD8", "PRAC1"):
        rows.append(row("F2", f"{gene}, tumor minus adjacent (log2)", "GSE44076",
                        table.loc[gene, "log2_fold_change"], source, None))

    source = "results/phase_iv/posthoc/paired_shifts.csv"
    shifts = pd.read_csv(root / source)
    crypts = shifts[shifts["comparison"].eq("near_vs_far_crypts")].reset_index(drop=True)
    rectum = shifts[shifts["comparison"].eq("near_vs_far_rectum")]
    weight = leverage(crypts["position_genes"].to_numpy())
    full, reduced = position_fit(crypts), position_fit(crypts.drop(index=int(weight.argmax())))
    label = f"without patient {crypts.loc[int(weight.argmax()), 'patient']}"
    for name, fit, shift, slope in (("all patients", full, 0.023, 0.078), (label, reduced, 0.014, 0.018)):
        rows.append(row("F3", f"position-adjusted shift, {name}", "GSE97689", fit["estimate"][0], source,
                        shift, low=fit["ci_low"][0], high=fit["ci_high"][0]))
        rows.append(row("F3", f"P of the position slope, {name}", "GSE97689", fit["p"][1], source, slope))
    weight = np.sort(leverage(rectum["position_genes"].to_numpy()))[::-1]
    rows.append(row("F3", "share of leverage held by three patients", "GSE90627",
                    weight[:3].sum() / weight.sum(), source, 0.38, digits=2))

    source = "results/HANDLE-B-02/handling_association.csv"
    rows.append(row("F4", "ROC-AUC of the independent delay signature in Task B", "GSE37175 to GSE44076",
                    pd.read_csv(root / source)["score_auc"].iloc[0], source, 0.630))
    source = "results/phase_iv/comparison_results.csv"
    table = pd.read_csv(root / source).set_index(["comparison", "signature"])
    for name, cohort, method, auc in (
        ("crc_adjacent_vs_healthy_gse315715", "GSE315715", "unmatched collection", 0.817),
        ("crc_adjacent_vs_healthy_gse20916", "GSE20916", "unmatched collection", 0.804),
        ("adenoma_adjacent_vs_healthy", "GSE315715", "matched collection", 0.825),
    ):
        found = table.loc[(name, "tier1_field")]
        rows.append(row("F4", f"Tier 1 ROC-AUC, {method}", cohort, found["auc"], source, auc,
                        low=found["ci_low"], high=found["ci_high"]))

    source = "results/phase_iv/classifier_metrics.csv"
    chosen = pd.read_csv(root / source).query("selected").iloc[0]
    rows.append(row("F6", "cross-validated ROC-AUC, mean of 20 repeats", "training cohorts",
                    chosen["cv_auc_mean"], source, 0.860, low=chosen["cv_ci_low"], high=chosen["cv_ci_high"]))
    rows.append(row("F6", "permutation P, one repeat, selected model only", "training cohorts",
                    chosen["cv_permutation_p"], source, 0.010))
    return pd.DataFrame(rows)


def marker_shifts(cache: Path) -> pd.DataFrame:
    """Near minus far for every position marker, per patient, as deposited (log2)."""
    from run_analysis import Data

    data = Data(cache, dry_run=False)
    lookup = data.reference.reset_index().drop_duplicates("gene_symbol").set_index("gene_symbol")["entrez_id"]
    rows = []
    for accession, (near, far) in PAIRS.items():
        values, ranks = data.expression(accession), core.percentile(data.expression(accession))
        samples = data.manifest[data.manifest["accession"].eq(accession)].set_index("geo_accession")
        for gene in MARKERS:
            entry = {"accession": accession, "gene": gene, "measured": lookup.get(gene) in values.index}
            if entry["measured"]:
                keys = [samples["donor"], samples["group"]]
                level = values.loc[lookup[gene]].groupby(keys).mean().unstack()
                place = ranks.loc[lookup[gene]].groupby(keys).mean().unstack()
                shift = level[near] - level[far]
                entry |= {
                    "patients": len(shift), "near_minus_far": shift.mean(), "sd": shift.std(),
                    "patients_higher_near": int((shift > 0).sum()),
                    "near_minus_far_rank": (place[near] - place[far]).mean(),
                }
                if "tumor" in level:
                    entry["tumor_minus_near"] = (level["tumor"] - level[near]).mean()
            rows.append(entry)
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="folder with the Phase IV downloads")
    args = parser.parse_args()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    table = committed()
    table.to_csv(OUTPUT / "findings_reproduction.csv", index=False, float_format="%.6g")
    print(table.drop(columns="source").to_string(index=False))
    if args.cache:
        markers = marker_shifts(args.cache)
        markers.to_csv(OUTPUT / "marker_shifts.csv", index=False, float_format="%.6g")
        print(markers.to_string(index=False))
    if table["agrees"].eq("False").any():
        raise SystemExit("A recalculated number differs from the stated one")


if __name__ == "__main__":
    main()
