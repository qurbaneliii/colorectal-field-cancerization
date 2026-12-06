"""Join sealed public scores for retrospective metric replay and figure generation."""

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src.data.provenance import file_sha256  # noqa: E402
from experiments.development_pm.transport import read_verified, ENDPOINT  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path)
    parser.add_argument("labels", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--score-manifest-sha256", required=True)
    args = parser.parse_args()
    manifest = read_verified(args.scores / "scores.json", args.score_manifest_sha256)
    score_path = args.scores / "scores.csv"
    if file_sha256(score_path) != manifest["scores_sha256"]:
        raise ValueError("Changed scores")
    fresh = pd.read_csv(score_path, dtype={"donor_id": str})
    labels = pd.read_csv(args.labels, dtype=str)
    if set(labels.endpoint) != {ENDPOINT} or set(labels.tissue) != set(manifest["classes"]):
        raise ValueError("Invalid endpoint label manifest")
    fresh = fresh.merge(labels, on=["sample_id", "donor_id"], validate="one_to_one")
    if len(fresh) != len(labels) or len(fresh) != manifest["count"]:
        raise ValueError("Unsealed or unmatched sample identities")
    fresh["observed"] = fresh.tissue.eq("primary_tumor")
    fresh["method"] = "fresh_frozen_L2"
    fresh = fresh.rename(columns={"donor_id": "donor", "score": "probability"})
    archive = pd.read_csv(
        ROOT / "results/phase_iii/frozen_preprocessing/external_predictions.csv",
        dtype={"patient_id": str},
    ).rename(columns={"patient_id": "donor", "score": "probability"})
    archive["decision"] = archive.probability >= 0.41
    historical = archive.loc[archive.method.eq("frozen")]
    checked = fresh.merge(historical, on=["sample_id", "donor", "observed"], validate="one_to_one")
    if len(checked) != len(historical) or len(checked) != len(fresh):
        raise ValueError("Archived and fresh endpoint rosters differ")
    np.testing.assert_allclose(checked.probability_x, checked.probability_y, rtol=1e-12, atol=1e-12)
    np.testing.assert_array_equal(checked.decision_x, checked.decision_y)
    joint = archive.loc[archive.method.eq("joint_rma")].assign(method="archived_joint_L2")
    elastic = (
        pd.read_csv(
            ROOT / "results/tables/supplementary_external_predictions.csv",
            dtype={"patient_id": str},
        )
        .query(
            "representation=='within_sample_percentile_rank' and "
            "evaluation_set=='canonical_patient_tissue' and threshold_policy=='primary_gse44076_locked'"
        )
        .rename(columns={"patient_id": "donor", "probability_primary_tumor": "probability"})
    )
    elastic["decision"] = elastic.probability >= 0.41
    elastic["observed"] = elastic.y_true.eq("primary_tumor")
    elastic["method"] = "archived_joint_ElasticNet"
    columns = ["sample_id", "donor", "method", "observed", "probability", "decision"]
    pd.concat([fresh, joint, elastic], ignore_index=True)[columns].to_csv(
        args.output, index=False, mode="x"
    )


if __name__ == "__main__":
    main()
