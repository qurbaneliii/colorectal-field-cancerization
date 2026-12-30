import gzip
import hashlib
import subprocess
from pathlib import Path

import pandas as pd

from scripts.build_artifact_manifest import MANIFEST, artifact_manifest, run_inventory


def test_a11_manifest_matches_every_committed_artifact(root: Path):
    recorded = pd.read_csv(root / MANIFEST).set_index("path")
    observed = artifact_manifest(root).set_index("path")
    assert recorded.index.is_unique
    recorded = recorded.loc[recorded["distribution"].eq("repository"), "sha256"]
    observed = observed.loc[observed["distribution"].eq("repository"), "sha256"]
    assert sorted(set(observed.index) - set(recorded.index)) == [], "not recorded"
    assert sorted(set(recorded.index) - set(observed.index)) == [], "recorded but absent"
    assert observed.index[observed.ne(recorded.loc[observed.index])].tolist() == [], "hash differs"


def test_every_manifest_entry_exists_or_is_marked_as_not_distributed(root: Path):
    recorded = pd.read_csv(root / MANIFEST)
    assert set(recorded["distribution"]) == {"repository", "not_distributed"}
    tracked = set(subprocess.run(
        ["git", "ls-files", "-z"], cwd=root, check=True, capture_output=True, text=True
    ).stdout.split("\0"))
    for row in recorded.itertuples():
        if row.distribution == "repository":
            content = (root / row.path).read_bytes()
        else:
            assert row.path not in tracked and isinstance(row.reason, str), row.path
            if not isinstance(row.archived_copy, str):
                assert row.path.endswith((".parquet", ".joblib")), row.path
                continue
            content = gzip.decompress((root / row.archived_copy).read_bytes())
        assert hashlib.sha256(content).hexdigest() == row.sha256, row.path


def test_a11_manifest_skips_ignored_files_and_run_inventory_keeps_them(tmp_path):
    subprocess.run(["git", "init", "-q", tmp_path], check=True)
    (tmp_path / "results").mkdir()
    (tmp_path / ".gitignore").write_text("results/local.csv\n")
    (tmp_path / "results/kept.csv").write_text("a\n")
    (tmp_path / "results/local.csv").write_text("b\n")
    identity = ["-c", "user.name=t", "-c", "user.email=t@example.org", "-c", "commit.gpgsign=false"]
    subprocess.run(["git", *identity, "add", "."], cwd=tmp_path, check=True)
    subprocess.run(["git", *identity, "commit", "-qm", "x"], cwd=tmp_path, check=True)
    assert artifact_manifest(tmp_path)["path"].tolist() == ["results/kept.csv"]
    assert run_inventory(tmp_path)["path"].tolist() == ["results/kept.csv", "results/local.csv"]
