"""Checks chosen AFTER the frozen results were seen. They explain; they confirm nothing.

Usage: python experiments/phase_iv/posthoc.py CACHE_DIR
1. Sample identity: sex-linked genes against recorded sex, and within patients.
2. Position: do the scores differ between bowel segments in people without cancer?
3. Distance steps in GSE90627: is there still a change beyond 1 cm?
4. Tumour admixture: what is left after removing the tumour profile gene by gene?
5. Position within patients: near samples lie further down the bowel (posterior HOX genes rise).
   What is left when that difference is zero?
6. Handling: what is left when the near-far difference in stress genes is zero, alone and with
   position? Added while the manuscript was written.
"""
from __future__ import annotations

import sys
from pathlib import Path

import core
import numpy as np
import pandas as pd
import yaml
from run_analysis import HERE, OUTPUT, Data, build_signatures, donor_table, paired_differences

TARGET = OUTPUT / "posthoc"
Y_GENES = ["RPS4Y1", "DDX3Y", "KDM5D", "EIF1AY", "UTY", "USP9Y"]
DISTAL_GENES = ["HOXB13", "HOXD8", "HOXD9", "HOXD10", "HOXD11", "HOXD12", "HOXD13", "PRAC1"]


def identity(data: Data) -> pd.DataFrame:
    rows = []
    lookup = data.reference.reset_index().drop_duplicates("gene_symbol")
    lookup = lookup.set_index("gene_symbol")["entrez_id"]
    for accession in data.manifest["accession"].unique():
        table = data.manifest[data.manifest["accession"].eq(accession)].set_index("geo_accession")
        ranks = core.percentile(data.expression(accession))
        measured = [lookup[g] for g in Y_GENES if g in lookup.index and lookup[g] in ranks.index]
        if not measured:
            rows.append({"accession": accession, "y_genes": 0})
            continue
        value = -ranks.loc[measured, table.index].mean()
        if lookup.get("XIST") in ranks.index:
            value += ranks.loc[lookup["XIST"], table.index]
        row = {"accession": accession, "y_genes": len(measured)}
        female = table["sex"].str.lower().str[0].map({"f": 1, "m": 0})
        if female.notna().all() and female.nunique() == 2:
            row["auc_recorded_sex"] = core.auc(value.to_numpy(), female.to_numpy(int))
        # Male and female arrays form two groups; cut in the middle of the widest gap.
        ordered = np.sort(value.to_numpy())
        widest = int(np.argmax(np.diff(ordered)))
        called = value.gt(ordered[widest : widest + 2].mean())
        row["called_female_samples"] = int(called.sum())
        per_donor = called.groupby(table["donor"].to_numpy()).nunique()
        sizes = table.groupby("donor").size()
        row["patients_with_several_samples"] = int((sizes > 1).sum())
        row["of_which_inconsistent"] = int((per_donor[sizes[sizes > 1].index] > 1).sum())
        rows.append(row)
    return pd.DataFrame(rows)


def scores(data: Data, accession: str, signatures: dict) -> dict[str, pd.Series]:
    ranks = core.percentile(data.expression(accession))
    return {name: core.signed_score(ranks, signature)[0] for name, signature in signatures.items()}


def position(data: Data, signatures: dict, config: dict) -> pd.DataFrame:
    rows, seed, draws = [], config["seed"], config["draws"]
    healthy = data.manifest[
        data.manifest["accession"].eq("GSE76987") & data.manifest["group"].eq("healthy")
    ].set_index("geo_accession")
    healthy["label"] = healthy["site"].eq("left").astype(int)
    adjacent = data.manifest[data.manifest["group"].eq("adenoma_adjacent")]
    adjacent = adjacent.set_index("geo_accession")
    for name, score in scores(data, "GSE76987", signatures).items():
        test = core.paired_test(paired_differences(score, healthy).to_numpy(), seed, draws)
        rows.append({"question": "left minus right colon, same polyp-free person",
                     "accession": "GSE76987", "signature": name, **test})
    for name, score in scores(data, "GSE315715", signatures).items():
        label = adjacent["site"].eq("rectum").to_numpy(int)
        test = core.auc_test(score[adjacent.index].to_numpy(), label, seed, draws)
        rows.append({"question": "rectum versus colon, adenoma-adjacent mucosa",
                     "accession": "GSE315715", "signature": name, **test})
    return pd.DataFrame(rows)


def distance_steps(data: Data, signatures: dict, config: dict) -> pd.DataFrame:
    rows = []
    table = data.manifest[data.manifest["accession"].eq("GSE90627")].set_index("geo_accession")
    for name, score in scores(data, "GSE90627", signatures).items():
        for case, control in (("tumor", "n1"), ("n1", "n5"), ("n5", "proximal")):
            part = table[table["group"].isin([case, control])].copy()
            part["label"] = part["group"].eq(case).astype(int)
            test = core.paired_test(
                paired_differences(score, part).to_numpy(), config["seed"], config["draws"])
            rows.append({"signature": name, "step": f"{case} minus {control}", **test})
    return pd.DataFrame(rows)


def position_adjusted(data: Data, signatures: dict, config: dict) -> pd.DataFrame:
    """Regress each patient's near-far score difference on the near-far difference of genes that
    mark the lower bowel. The intercept is the expected shift without a position difference."""
    lookup = data.reference.reset_index().drop_duplicates("gene_symbol")
    lookup = lookup.set_index("gene_symbol")["entrez_id"]
    rows = []
    for name in ("near_vs_far_crypts", "near_vs_far_rectum"):
        spec = config["comparisons"][name]
        table = donor_table(*data.groups(spec))
        ranks = core.percentile(data.expression(spec["accession"]))
        markers = [g for g in DISTAL_GENES if g in lookup.index and lookup[g] in ranks.index]
        shift = paired_differences(ranks.loc[lookup[markers]].mean(), table)
        position_test = core.paired_test(shift.to_numpy(), config["seed"], config["draws"])
        for label, score in scores(data, spec["accession"], signatures).items():
            difference = paired_differences(score, table)
            design = np.column_stack([np.ones(len(shift)), shift[difference.index]])
            fit = core.least_squares(difference.to_numpy(), design)
            rows.append({
                "comparison": name, "position_genes": ";".join(markers),
                "position_shift": position_test["mean_difference"],
                "position_shift_p": position_test["p_two_sided"], "signature": label,
                "unadjusted": float(difference.mean()), "adjusted": fit["estimate"][0],
                "adjusted_ci_low": fit["ci_low"][0], "adjusted_ci_high": fit["ci_high"][0],
                "adjusted_p": fit["p"][0], "slope_p": fit["p"][1],
                "spearman_with_position": core.spearman(difference, shift[difference.index]),
            })
    return pd.DataFrame(rows)


def paired_shifts(data: Data, signatures: dict, config: dict) -> pd.DataFrame:
    """Each patient's near-minus-far difference in every score and in the lower-bowel genes."""
    lookup = data.reference.reset_index().drop_duplicates("gene_symbol")
    lookup = lookup.set_index("gene_symbol")["entrez_id"]
    parts = []
    for name in ("near_vs_far_crypts", "near_vs_far_rectum"):
        spec = config["comparisons"][name]
        table = donor_table(*data.groups(spec))
        ranks = core.percentile(data.expression(spec["accession"]))
        markers = [g for g in DISTAL_GENES if g in lookup.index and lookup[g] in ranks.index]
        values = {"position_genes": paired_differences(ranks.loc[lookup[markers]].mean(), table)}
        for label, score in scores(data, spec["accession"], signatures).items():
            values[label] = paired_differences(score, table)
        frame = pd.DataFrame(values).rename_axis("patient").reset_index()
        parts.append(frame.assign(comparison=name))
    return pd.concat(parts, ignore_index=True)


def handling_adjusted(shifts: pd.DataFrame) -> pd.DataFrame:
    """Expected tumour-direction shift with no difference in stress genes, then also in position."""
    rows = []
    for name, table in shifts.groupby("comparison"):
        for covariates in (["stress_genes"], ["stress_genes", "position_genes"]):
            design = np.column_stack([np.ones(len(table)), table[covariates]])
            fit = core.least_squares(table["tumor_direction"].to_numpy(), design)
            rows.append({
                "comparison": name, "adjusted_for": " + ".join(covariates),
                "n_pairs": len(table), "unadjusted": float(table["tumor_direction"].mean()),
                "adjusted": fit["estimate"][0], "adjusted_ci_low": fit["ci_low"][0],
                "adjusted_ci_high": fit["ci_high"][0], "adjusted_p": fit["p"][0],
            })
    return pd.DataFrame(rows)


def admixture(data: Data, config: dict) -> pd.DataFrame:
    """If 1 cm mucosa were far mucosa plus a few tumour cells, its shift would point along the
    tumour profile. The part of the shift that does not is compared with GSE97689."""
    table = data.manifest[data.manifest["accession"].eq("GSE90627")]
    expression = data.expression("GSE90627")
    by_group = {
        name: expression[part["geo_accession"]].set_axis(part["donor"].to_numpy(), axis=1)
        for name, part in table.groupby("group")
    }
    far = by_group["proximal"]
    near = by_group["n1"][far.columns] - far
    tumor = (by_group["tumor"][far.columns] - far).mean(axis=1)
    crypts = pd.read_csv(OUTPUT / "gene_contrasts.csv.gz", dtype={"entrez_id": str})
    crypts = crypts.set_index("entrez_id")["near_vs_far_crypts"].dropna()
    genes = near.index.intersection(crypts.index)
    near, tumor, crypts = near.loc[genes], tumor[genes], crypts[genes].to_numpy()
    direction = (tumor - tumor.mean()).to_numpy()
    slope = (direction @ near.to_numpy()) / (direction @ direction)
    residual = near.to_numpy() - np.outer(direction, slope)
    rng = np.random.default_rng(config["seed"])
    rows = []
    for name, matrix in (("whole shift", near.to_numpy()), ("tumour profile removed", residual)):
        rho = core.spearman(core.moderated_t(matrix), crypts)
        null = np.abs([
            core.spearman(
                core.moderated_t(matrix * rng.choice([-1.0, 1.0], matrix.shape[1])), crypts)
            for _ in range(config["concordance_draws"])
        ])
        rows.append({
            "part": name, "genes": len(genes), "spearman_with_gse97689": rho,
            "null_abs_p95": np.quantile(null, 0.95),
            "p_two_sided": (1 + (null >= abs(rho)).sum()) / (len(null) + 1),
            "median_tumour_fraction": float(np.median(slope)),
            "patients_with_positive_fraction": int((slope > 0).sum()),
        })
    return pd.DataFrame(rows)


def main(cache: Path) -> None:
    config = yaml.safe_load((HERE / "config.yaml").read_text(encoding="utf-8"))
    data = Data(cache, dry_run=False)
    frozen = build_signatures(data.reference, config)
    signatures = {name: frozen[name][0] for name in ("tier1_field", "tumor_direction")}
    learnt = pd.read_csv(OUTPUT / "signature_genes.csv", dtype={"entrez_id": str})
    learnt = learnt[learnt["signature"].eq("distance_from_gse97689")]
    signatures["distance_from_gse97689"] = learnt.set_index("entrez_id")["direction"].astype(float)
    TARGET.mkdir(parents=True, exist_ok=True)
    shifts = paired_shifts(
        data, {**signatures, "stress_genes": frozen["stress_genes"][0]}, config)
    for name, table in (
        ("sample_identity", identity(data)), ("bowel_position", position(data, signatures, config)),
        ("distance_steps", distance_steps(data, signatures, config)),
        ("tumour_admixture", admixture(data, config)),
        ("position_adjusted", position_adjusted(data, signatures, config)),
        ("paired_shifts", shifts), ("handling_adjusted", handling_adjusted(shifts)),
    ):
        table.to_csv(TARGET / f"{name}.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]))
