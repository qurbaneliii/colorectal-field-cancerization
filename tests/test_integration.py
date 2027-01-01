"""Guards for the integration of the two study lines into one result set and one manuscript."""
import os
import subprocess
from pathlib import Path

import pandas as pd
import pytest
import yaml

import scripts.build_manuscript_outputs as builder


def test_manuscript_is_exactly_what_the_stored_tables_produce(root: Path, tmp_path, monkeypatch):
    """Runs from committed files only, so a typed or stale number cannot stay in the text."""
    monkeypatch.chdir(root)
    monkeypatch.setattr(builder, "MANUSCRIPT", tmp_path / "manuscript")
    monkeypatch.setattr(builder, "REPORTS", tmp_path / "reports")
    monkeypatch.setattr(builder, "MANIFEST", str(tmp_path / "manifest.csv"))
    monkeypatch.setattr(builder, "RUN_INVENTORY", str(tmp_path / "inventory.csv"))
    builder.main()
    built = [p for folder in ("manuscript", "reports") for p in (tmp_path / folder).iterdir()]
    assert len(built) > 15
    for path in built:
        committed = root / path.relative_to(tmp_path)
        assert path.read_bytes() == committed.read_bytes(), committed.name


def test_only_one_document_is_presented_as_the_manuscript(root: Path):
    index = (root / "manuscript/README.md").read_text(encoding="utf-8")
    assert "manuscript.md](manuscript.md) is the only current manuscript" in index
    for record in ("study-2026-12/manuscript.md", "task-b-forensics.md"):
        assert (root / "manuscript" / record).is_file()
        assert record in index
    readme = (root / "README.md").read_text(encoding="utf-8")
    assert "English manuscript and supplement" not in readme


def test_stage_list_covers_both_lines_and_replays_skip_unknown_stages(root: Path, tmp_path):
    stages = (root / "config/raw_stages.txt").read_text().split()
    assert stages.index("compact-panel") < stages.index("acquisition") < stages.index("tables")
    # A full run rebuilds the metrics table from its own predictions before the inventory and the tests read it.
    assert stages.index("validate") < stages.index("evaluation-figures") < stages.index("manuscript")
    # Run the real loop against an older Makefile that has no acquisition stage.
    script = (root / "scripts/execute_pinned_run.sh").read_text()
    loop = script[script.index("blocked=0"):]
    (tmp_path / "config").mkdir()
    (tmp_path / "config/raw_stages.txt").write_text("audit\nacquisition\ntables\n")
    (tmp_path / "Makefile").write_text("audit:\n\t@true\ntables:\n\t@true\n")
    environment = {**os.environ, "GITHUB_WORKSPACE": str(tmp_path), "logs": str(tmp_path)}
    subprocess.run(["bash", "-euo", "pipefail", "-c", loop], cwd=tmp_path, env=environment, check=True)
    assert (tmp_path / "stages.csv").read_text().split() == ["audit,PASS,0", "tables,PASS,0"]


def test_confounding_report_states_one_positive_class(root: Path):
    """A clean text merge once put a warning about the old class above the corrected table."""
    text = (root / "reports/task_b_confounding_sensitivity.md").read_text(encoding="utf-8")
    assert "treat *healthy*" not in text
    table = pd.read_csv(root / "results/tables/task_b_confounding_sensitivity.csv")
    assert table.positive_class.eq("adjacent_normal").all()
    assert table.sensitivity.equals(table.recall_adjacent_normal.rename("sensitivity"))
    for row in table.itertuples():
        line = next(x for x in text.splitlines() if x.startswith(f"| {row.scenario} "))
        assert f"{row.sensitivity:.6g}" in line and f"{row.specificity:.6g}" in line


@pytest.mark.parametrize(("failures", "code", "calls"), [(0, 0, 1), (2, 0, 3), (3, 1, 3)])
def test_hosted_r_restore_tries_other_mirrors_then_fails(
        root: Path, tmp_path, failures, code, calls):
    """One mirror kept failing for the same ten packages and ended the full raw-data run."""
    workflow = yaml.safe_load((root / ".github/workflows/full-data.yml").read_text(encoding="utf-8"))
    script = next(step["run"] for step in workflow["jobs"]["hosted-reproduction"]["steps"]
                  if step.get("name") == "Restore locked scientific dependencies")
    end = script.index("exit 1; fi", script.index("restored=no")) + len("exit 1; fi")
    block = script[script.index("restored=no"):end]
    assert "renv::restore" in block and script.count("renv::restore") == 1
    assert "transactional = FALSE" in block
    log = tmp_path / "calls"
    stub = tmp_path / "Rscript"
    stub.write_text(
        f'#!/bin/bash\necho "$CRAN_MIRROR" >> "{log}"\n[[ $(wc -l < "{log}") -gt {failures} ]]\n')
    stub.chmod(0o755)
    result = subprocess.run(["bash", "-e", "-c", block], capture_output=True, env={
        **os.environ, "PATH": f"{tmp_path}:{os.environ['PATH']}"})
    mirrors = log.read_text().splitlines()
    assert result.returncode == code
    assert len(mirrors) == len(set(mirrors)) == calls
    assert all(mirror.startswith("https://") for mirror in mirrors)


@pytest.mark.parametrize(
    ("table", "source"),
    [
        ("table_4_high_confidence_field_signature", "final_high_confidence_field_signature"),
        ("table_5_enrichment_summary", "enrichment_top_terms_by_analysis_set"),
    ],
)
def test_publication_tables_are_current_copies_of_their_source(root: Path, table, source):
    """Table 5 once kept the terms of an earlier enrichment run."""
    folder = root / "results/tables"
    pd.testing.assert_frame_equal(
        pd.read_csv(folder / f"{table}.csv"), pd.read_csv(folder / f"{source}.csv")
    )
