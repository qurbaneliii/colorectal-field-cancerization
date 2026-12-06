import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

from experiments.development_pm.transport import ENDPOINT, evaluate, linear
from src.data.provenance import file_sha256


def test_legacy_cli_and_eligibility_contract(tmp_path):
    root = Path(__file__).resolve().parents[1]
    eligible = tmp_path / "eligible"
    metadata = root / "results/phase_iii/independent_validation/synthetic_metadata.csv"
    subprocess.run(
        [
            sys.executable,
            str(root / "scripts/prepare_independent_validation.py"),
            str(metadata),
            str(eligible),
            "--mode",
            "synthetic",
        ],
        cwd=tmp_path,
        check=True,
    )
    model, mapping, matrix, lock, out = (
        tmp_path / name
        for name in ("weights.json", "mapping.csv", "inputs.csv", "lock.json", "result.json")
    )
    model.write_text(
        json.dumps(dict(features=["A"], coefficients=[2], mean=[2], scale=[2], intercept=0))
    )
    mapping.write_text("feature,column,annotation\nA,A.1,synthetic\n")
    matrix.write_text("sample_id,A.1\nSYNTHETIC_0,0\nSYNTHETIC_1,1\nSYNTHETIC_2,2\nSYNTHETIC_3,4\n")
    config = dict(
        mode="synthetic",
        platform="synthetic",
        training_accession="dev",
        evaluation_accession="test",
        training_donors=["other"],
        normalization="frozen_single_sample",
        threshold=0.5,
        model_sha256=file_sha256(model),
        mapping_sha256=file_sha256(mapping),
        negative_tissue="healthy",
        positive_tissue="cancer_associated_normal",
        site="sigmoid",
        acquisition="endoscopic_biopsy",
        bootstrap_seed=44076,
        bootstrap_iterations=20,
    )
    lock.write_text(json.dumps(config))
    command = [
        sys.executable,
        str(root / "scripts/evaluate_frozen_cohort.py"),
        *map(str, (lock, model, mapping, matrix, eligible / "eligible_metadata.csv", out)),
        "--synthetic",
    ]
    subprocess.run(command, cwd=tmp_path, check=True)
    measured = json.loads(out.read_text())
    assert measured["metrics"]["tp"] == measured["metrics"]["tn"] == 2
    lock.write_text(json.dumps(dict(config, training_donors=["donor0"])))
    response = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True)
    assert response.returncode and "donor overlap" in response.stderr


def test_numeric_model_round_trip(tmp_path):
    x = pd.DataFrame({"A": [-2.0, 0.0, 4.0, 6.0], "B": [4.0, 1.0, -2.0, 3.0]})
    scale = StandardScaler().fit(x)
    model = LogisticRegression().fit(scale.transform(x), [False, False, True, True])
    assert model.classes_.tolist() == [False, True]
    weights = dict(
        features=list(x),
        mean=scale.mean_.tolist(),
        scale=scale.scale_.tolist(),
        coefficients=model.coef_[0].tolist(),
        intercept=float(model.intercept_[0]),
    )
    p = tmp_path / "portable.json"
    p.write_text(json.dumps(weights))
    np.testing.assert_allclose(
        linear(x, json.loads(p.read_text())),
        model.predict_proba(scale.transform(x))[:, 1],
        atol=1e-12,
        rtol=1e-12,
    )
    with pytest.raises(ValueError, match="ordered"):
        linear(x[["B", "A"]], weights)


def test_locked_evaluation_rejects_changed_endpoint_and_preserves_scores(tmp_path):
    path = tmp_path / "locked"
    path.mkdir()
    scores = path / "scores.csv"
    scores.write_text("sample_id,donor_id,score,decision\n001,a,0.1,False\n002,b,0.41,True\n")
    manifest = path / "scores.json"
    manifest.write_text(
        json.dumps(
            dict(
                schema=1,
                endpoint=ENDPOINT,
                classes=["normal_colon", "primary_tumor"],
                count=2,
                cutoff=0.41,
                scores_sha256=file_sha256(scores),
            )
        )
    )
    digest = file_sha256(manifest)
    labels = tmp_path / "labels.csv"
    header = "sample_id,donor_id,endpoint,tissue\n"
    labels.write_text(header + f"001,a,{ENDPOINT},normal_colon\n002,b,{ENDPOINT},primary_tumor\n")
    evaluate(path, digest, labels, tmp_path / "first")
    assert json.loads((tmp_path / "first/evaluation.json").read_text())["metrics"]["tp"] == 1
    labels.write_text(header + f"001,a,{ENDPOINT},primary_tumor\n002,b,{ENDPOINT},normal_colon\n")
    evaluate(path, digest, labels, tmp_path / "second")
    assert json.loads((tmp_path / "second/evaluation.json").read_text())["metrics"]["tp"] == 0
    assert file_sha256(manifest) == digest
    assert file_sha256(scores) == json.loads(manifest.read_text())["scores_sha256"]
    labels.write_text(labels.read_text().replace(ENDPOINT, "incompatible_outcome"))
    with pytest.raises(ValueError, match="endpoint mismatch"):
        evaluate(path, digest, labels, tmp_path / "third")
