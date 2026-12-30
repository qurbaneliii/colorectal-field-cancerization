"""Measure scope-restricted Task B held-out scores with conditional uncertainty."""

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.study_release.verify_study import bootstrap  # noqa: E402


def main(output):
    pred = pd.read_csv(ROOT / "results/VERIFY-PM-01/repeat_mean.csv").query(
        "task == 'task_b_field_effect' and method == 'frozen'"
    )
    meta = pd.read_csv(ROOT / "data/metadata/gse44076_samples.csv", dtype={"patient_id": str})
    qc = pd.read_csv(ROOT / "results/tables/GSE44076_raw_cel_qc_diagnostics.csv")
    data = pred.merge(meta, left_on="sample_id", right_on="geo_accession", validate="one_to_one")
    data = data.merge(
        qc[["geo_accession", "independent_failure_metrics"]],
        on="geo_accession",
        validate="one_to_one",
    ).rename(columns={"patient_id": "donor"})
    assert len(data) == 148 and data.donor.is_unique
    valid = data.dropna(subset=["age", "sex", "location"])
    case = valid.loc[valid.observed].sort_values("sample_id").reset_index(drop=True)
    ctrl = valid.loc[~valid.observed].sort_values("sample_id").reset_index(drop=True)
    delta = np.abs(case.age.to_numpy()[:, None] - ctrl.age.to_numpy())
    allowed = (
        (case.sex.to_numpy()[:, None] == ctrl.sex.to_numpy())
        & (case.location.to_numpy()[:, None] == ctrl.location.to_numpy())
        & (delta <= 10)
    )
    i, j = linear_sum_assignment(np.where(allowed, delta, 10_000))
    allowed_pairs = allowed[i, j]
    i, j = i[allowed_pairs], j[allowed_pairs]
    matched = pd.concat(
        [
            case.iloc[i].assign(donor=np.arange(len(i))),
            ctrl.iloc[j].assign(donor=np.arange(len(i))),
        ],
        ignore_index=True,
    )
    strict = data.loc[data.independent_failure_metrics.eq(0)].copy()
    results = []
    for name, part, kind in [
        ("matched_demographics", matched, "donor cluster"),
        ("exclude_borderline_qc", strict, "stratified donor"),
    ]:
        rows = bootstrap({"subset": name}, part, 1000, kind, False)
        # For matching, the resampling unit is the matched pair, not one donor.
        for row in rows:
            row["resampling_units"] = row["donors"]
            row["donors"] = len(part)
            if name == "matched_demographics":
                row["resampling"] = "matched pair"
            row["acquisition_overlap_strata"] = 0
        results.extend(rows)
    pd.DataFrame(results).to_csv(output, index=False, mode="x")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    main(ap.parse_args().output)
