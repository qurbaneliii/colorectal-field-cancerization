"""Record size and SHA-256 of result, report, manuscript, model-card and metadata files.

Two inventories serve different readers. The committed manifest covers exactly the files in
Git; rebuild it after the last edit, because tests/test_artifact_manifest.py fails when it
and the repository disagree. The run inventory also covers ignored local outputs and names
the analysis commit; the hosted workflow uses it to collect fresh outputs.
"""
from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = "reports/result_artifact_manifest.csv"
RUN_INVENTORY = "reports/run_artifact_inventory.csv"
SCOPE = ("results", "reports", "manuscript", "data/metadata", "models")


def committed_files(root: Path) -> list[str]:
    """Files Git tracks or would add; ignored local outputs are left out."""
    listed = subprocess.run(
        ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard", "--", *SCOPE],
        cwd=root, check=True, capture_output=True, text=True,
    ).stdout.split("\0")
    return sorted(
        {name for name in listed if name and name != MANIFEST and (root / name).is_file()}
    )


def describe(root: Path, names: list[str]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "path": name,
            "size_bytes": (root / name).stat().st_size,
            "sha256": hashlib.sha256((root / name).read_bytes()).hexdigest(),
        }
        for name in names
    )


def artifact_manifest(root: Path) -> pd.DataFrame:
    return describe(root, committed_files(root))


def run_inventory(root: Path) -> pd.DataFrame:
    names = sorted(
        path.relative_to(root).as_posix()
        for base in SCOPE
        for path in (root / base).rglob("*")
        if path.is_file()
    )
    inventory = describe(root, [name for name in names if name not in (MANIFEST, RUN_INVENTORY)])
    commit = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=root, check=True, capture_output=True, text=True
    ).stdout.strip()
    return inventory.assign(inventory_head_commit=commit)


def main() -> None:
    manifest = artifact_manifest(ROOT)
    manifest.to_csv(ROOT / MANIFEST, index=False)
    print(f"Recorded {len(manifest)} files in {MANIFEST}")


if __name__ == "__main__":
    main()
