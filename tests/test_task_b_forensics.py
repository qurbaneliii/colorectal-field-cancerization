"""Scientific invariants for the new forensic and fully nested Task B routines."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from experiments.task_b_forensics.crossfit import ranking, score, training_reference
from experiments.task_b_forensics.figures import checked
from experiments.task_b_forensics.replay import metrics
from src.data.provenance import file_sha256

ROOT = Path(__file__).resolve().parents[1]


def test_perfect_ranking_and_imperfect_probability_calibration_are_distinct():
    observed = np.array([False, False, True, True])
    probability = np.array([0.12, 0.22, 0.31, 0.38])
    result = metrics(observed, probability, probability >= 0.5)
    assert result["roc_auc"] == result["average_precision"] == result["trapezoidal_pr_auc"] == 1.0
    assert result["balanced_accuracy"] == 0.5
    assert result["calibration_status"] == "separated"
    assert result["calibration_slope"] is None
    assert result["brier"] > 0
    assert result["calibration_in_large"] > 0


def test_reference_and_feature_fit_are_invariant_to_heldout_changes():
    samples = np.array(["a", "b", "c", "d", "v", "w"])
    donor = samples.copy()
    y = np.array([False, False, True, True, False, True])
    grids = {sample: np.arange(1, 11) * i for i, sample in enumerate(samples, 1)}
    train, test = np.arange(4), np.arange(4, 6)
    ref = training_reference(grids, samples, y, donor, train, test)
    x = np.array([[-2.0, 1.0], [-1.0, 0.0], [1.0, 1.0], [2.0, 0.0]])
    test_x = np.array([[1.0, 0.0], [2.0, 1.0]])
    scores, genes = score(x, test_x, y[train], ranking(x, y[train]), (1, 1.0, 0.0))
    grids["w"] *= 100
    y[test] = True
    test_x[1] *= 100
    changed = training_reference(grids, samples, y, donor, train, test)
    alternative, alt_genes = score(x, test_x, y[train], ranking(x, y[train]), (1, 1.0, 0.0))
    assert ref == changed
    np.testing.assert_array_equal(genes, alt_genes)
    assert scores[0] == alternative[0]
    donor[5] = donor[1]
    with pytest.raises(ValueError, match="grouped training boundary"):
        training_reference(grids, samples, y, donor, train, test)


def test_report_rejects_mutated_score_file(tmp_path):
    input_file = tmp_path / "predictions.csv"
    input_file.write_text("sample,p\na,0.5\n")
    (tmp_path / "run.json").write_text(
        json.dumps(
            {
                "output_sha256": {input_file.name: file_sha256(input_file)},
            }
        )
    )
    assert checked(tmp_path, input_file.name) == input_file
    input_file.write_text("sample,p\na,0.9\n")
    with pytest.raises(ValueError, match="Stale report input"):
        checked(tmp_path, input_file.name)


def test_all_calibration_tunings_exclude_calibration_and_outer_holdouts():
    root = ROOT / "results/NEST-CAL-B-02"
    ledger = pd.read_csv(root / "fit_boundaries.csv")
    donors = (
        pd.read_csv(ROOT / "data/metadata/gse44076_samples.csv")
        .set_index("geo_accession")["donor_or_patient_group"]
        .to_dict()
    )
    for _, group in ledger.groupby(["repeat", "fold"]):
        sets = [
            (
                r.stage,
                set(map(donors.__getitem__, r.training.split("|"))),
                set(map(donors.__getitem__, r.heldout.split("|"))),
            )
            for r in group.itertuples()
        ]
        assert all(not left & right for _, left, right in sets)
        outer = [(left, right) for stage, left, right in sets if stage == "outer/fit"]
        assert len(outer) == 1
        training, holdout = outer[0]
        for j in range(3):
            fit = next(
                (left, right) for stage, left, right in sets if stage == f"calibration-{j}/fit"
            )
            fitting, calibration = fit
            assert fitting | calibration == training
            inner = [
                (left, right) for stage, left, right in sets if stage == f"calibration-{j}/tuning"
            ]
            assert len(inner) == 3
            assert all(
                (left | right) == fitting and not (left | right) & (calibration | holdout)
                for left, right in inner
            )
