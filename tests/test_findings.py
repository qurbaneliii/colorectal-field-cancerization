"""The findings register, the recalculated numbers and the readiness verdict must agree."""
import re
import sys
from io import StringIO
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
CRITICAL = ("F1", "F2", "F3", "F4", "F5")


@pytest.fixture(scope="module")
def findings():
    """Import by path only for this module: the script adds the Phase IV folder to sys.path."""
    before = list(sys.path)
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import reproduce_findings
    finally:
        sys.path[:] = before
    return reproduce_findings


def statuses() -> dict[str, str]:
    text = (ROOT / "docs/FINDINGS.md").read_text(encoding="utf-8")
    rows = [line.strip("|\n ").split(" | ") for line in text.splitlines() if re.match(r"\| [FC]\d", line)]
    return {cells[0]: next(c for c in cells if c in {"OPEN", "FIXED", "DISCLOSED", "REJECTED"}) for cells in rows}


def test_committed_reproduction_is_current_and_agrees_with_the_stated_numbers(findings):
    fresh = pd.read_csv(StringIO(findings.committed().to_csv(index=False, float_format="%.6g")))
    stored = pd.read_csv(ROOT / "results/audit_2027/findings_reproduction.csv")
    pd.testing.assert_frame_equal(fresh, stored, rtol=1e-5)
    stated = fresh[fresh["stated"].notna()]
    assert len(stated) == 13 and stated["agrees"].astype(str).eq("True").all()


def test_reproduction_flags_a_number_that_differs(findings):
    assert findings.row("F1", "q", "c", -0.0194, "s", -0.019)["agrees"] == "True"
    assert findings.row("F1", "q", "c", 0.0194, "s", -0.019)["agrees"] == "False"


def test_every_finding_has_one_status():
    found = statuses()
    assert set(CRITICAL) <= set(found)
    assert [name for name in found if name.startswith("F")] == [f"F{n}" for n in range(1, 31)]


def test_no_readiness_claim_while_a_critical_finding_is_open():
    open_ones = [name for name in CRITICAL if statuses()[name] == "OPEN"]
    report = (ROOT / "reports/publication_readiness_final.md").read_text(encoding="utf-8")
    verdict = re.search(r"Overall decision: \*\*(.+?)\*\*", report)[1]
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    if open_ones:
        assert verdict.startswith("not ready")
        assert "not ready for submission" in readme
    else:
        assert "open" not in verdict

