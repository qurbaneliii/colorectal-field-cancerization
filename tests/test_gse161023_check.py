"""The exploratory GSE161023 result must follow its frozen plan and saved scores."""
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


@pytest.fixture(scope="module")
def analysis():
    path = Path(__file__).resolve().parents[1] / "experiments/gse161023/run_analysis.py"
    spec = importlib.util.spec_from_file_location("gse161023_analysis", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def results(analysis):
    return json.loads((analysis.OUTPUT / "results.json").read_text(encoding="utf-8"))


def test_frozen_plan_notes_and_code_are_unchanged(analysis):
    frozen = analysis.OUTPUT / "frozen"
    recorded = {
        Path(line.split()[1]).name: line.split()[0]
        for line in (frozen / "FROZEN.txt").read_text(encoding="utf-8").splitlines()[1:]
    }
    for name in ("PLAN.md", "EXECUTION_NOTES.md", "run.py"):
        assert hashlib.sha256((frozen / name).read_bytes()).hexdigest() == recorded[name]


def test_readable_script_reproduces_the_frozen_result(analysis, results):
    frozen = json.loads((analysis.OUTPUT / "frozen/results.json").read_text(encoding="utf-8"))
    for section in ("primary", "stress", "primary_without_17_year_old", "tier1_direction"):
        assert results[section].keys() == frozen[section].keys()
        for key, value in frozen[section].items():
            expected = pytest.approx(value, abs=1e-9) if isinstance(value, float) else value
            assert results[section][key] == expected, (section, key)


def test_saved_scores_give_the_reported_auc_interval_and_verdict(analysis, results):
    scores = pd.read_csv(analysis.OUTPUT / "scores.csv")
    label = scores["crc_status"].to_numpy(int)
    assert (label.sum(), (1 - label).sum()) == (106, 7)
    for column, section in (("panel_score", "primary"), ("stress_score", "stress")):
        score = scores[column].to_numpy()
        assert analysis.auc(score, label) == pytest.approx(results[section]["auc"])
        low, high = analysis.bootstrap_interval(score, label)
        assert (low, high) == pytest.approx(
            (results[section]["ci_low"], results[section]["ci_high"])
        )
    assert results["primary"]["verdict"] == analysis.verdict(results["primary"]) == "not shown"


def test_verdict_needs_both_conditions(analysis):
    signal = {"auc": 0.9, "ci_low": 0.7, "random_p95": 0.75}
    assert analysis.verdict(signal).startswith("Signal seen")
    assert analysis.verdict({**signal, "ci_low": 0.5}) == "not shown"
    assert analysis.verdict({**signal, "random_p95": 0.95}) == "not shown"


def test_auc_orientation_and_ties(analysis):
    label = np.array([0, 0, 1, 1])
    assert analysis.auc(np.array([1.0, 2.0, 3.0, 4.0]), label) == 1.0
    assert analysis.auc(np.array([4.0, 3.0, 2.0, 1.0]), label) == 0.0
    assert analysis.auc(np.ones(4), label) == 0.5


def test_documents_report_the_result_as_inconclusive(analysis, results):
    root, primary = analysis.ROOT, results["primary"]
    estimate = f"{primary['auc']:.3f}"
    interval = f"{primary['ci_low']:.3f}-{primary['ci_high']:.3f}"
    for name in ("README.md", "manuscript/manuscript.md", "results/gse161023/README.md"):
        text = " ".join((root / name).read_text(encoding="utf-8").split())
        assert estimate in text and interval in text, name
    manuscript = " ".join((root / "manuscript/manuscript.md").read_text(encoding="utf-8").split())
    assert "neither validation nor evidence that a field effect is absent" in manuscript
    assert "signal was not shown" in manuscript
