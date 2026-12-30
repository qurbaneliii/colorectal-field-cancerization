"""Measure acquisition overlap, missingness and exact aliasing in GSE44076."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
META = ROOT / "data/metadata/gse44076_samples.csv"


def audit(out):
    frame = pd.read_csv(META, dtype={"donor_or_patient_group": str})
    context = frame.groupby("tissue_class").size().to_dict()
    pairs = frame.loc[frame.tissue_class.isin(["tumor", "adjacent_normal"])].pivot(
        index="donor_or_patient_group", columns="tissue_class", values="geo_accession"
    )
    select = frame.loc[frame.tissue_class.isin(["healthy", "adjacent_normal"])].copy()
    if not select.donor_or_patient_group.is_unique or not select.geo_accession.is_unique:
        raise ValueError("Expected one specimen per donor for Task B")
    select["acquisition"] = select.tissue_class.map(
        {"adjacent_normal": "resection", "healthy": "colonoscopy"}
    )
    y = select.tissue_class.eq("adjacent_normal").to_numpy()
    a = select.acquisition.eq("resection").to_numpy()
    x = np.column_stack([np.ones(len(y)), y, a])
    _, singular, _ = np.linalg.svd(x, full_matrices=False)
    rank = int(np.linalg.matrix_rank(x))
    null = np.array([0, 1, -1])
    sex = select.sex.eq("Male").to_numpy()
    site = select.location.eq("Left").to_numpy()
    age = select.age.to_numpy(float)
    z = np.column_stack([x, sex, site, age - np.nanmean(age)])
    combined_rank = int(np.linalg.matrix_rank(z[np.isfinite(z).all(axis=1)]))
    observed = select.assign(age_band=pd.cut(select.age, [0, 49, 59, 69, 79, 120]))
    cells = pd.crosstab([observed.location, observed.sex, observed.age_band], observed.tissue_class)
    compare = pd.crosstab(select.tissue_class, select.acquisition, dropna=False)
    missing = []
    for label, part in select.groupby("tissue_class"):
        for name in [
            "age",
            "sex",
            "location",
            "batch",
            "processing_date",
            "scan_date",
            "center",
            "stage",
        ]:
            missing.append(
                dict(
                    tissue_class=label,
                    variable=name,
                    n=len(part),
                    observed=int((part[name].notna() & part[name].ne("--")).sum()),
                )
            )
    out.mkdir(parents=True, exist_ok=False)
    compare.to_csv(out / "acquisition_counts.csv")
    cells.to_csv(out / "covariate_overlap.csv")
    pd.DataFrame(missing).to_csv(out / "metadata_missingness.csv", index=False)
    select[
        [
            "geo_accession",
            "donor_or_patient_group",
            "tissue_class",
            "acquisition",
            "age",
            "sex",
            "location",
            "platform",
        ]
    ].to_csv(out / "task_b_metadata.csv", index=False)
    diag = dict(
        tissue_counts=context,
        complete_pairs=int(pairs.notna().all(axis=1).sum()),
        task_b_donors=len(select),
        columns=["intercept", "crc_status", "resection"],
        rank=rank,
        singular_values=singular.tolist(),
        condition_number="infinite (exact alias)"
        if rank < x.shape[1]
        else float(np.linalg.cond(x)),
        null_vector=null.tolist(),
        max_abs_null_projection=float(np.abs(x @ null).max()),
        covariate_adjusted_columns=z.shape[1],
        covariate_adjusted_rank=combined_rank,
        demographic_strata_with_both_labels=int(cells.gt(0).all(axis=1).sum()),
        acquisition_strata_with_both_labels=int(compare.gt(0).all(axis=0).sum()),
    )
    (out / "design.json").write_text(json.dumps(diag, indent=2) + "\n")
    print(json.dumps(diag))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    audit(parser.parse_args().out)
