"""Record size and SHA-256 of result, report, manuscript, model-card and metadata files.

Two inventories serve different readers. The committed manifest covers every file in Git
(`repository`) and names the published run outputs that are not in Git (`not_distributed`),
with the reason and any byte-exact archived copy. Rebuild it after the last edit, because
tests/test_artifact_manifest.py fails when it and the repository disagree. The run inventory also covers ignored local outputs and names
the analysis commit; the hosted workflow uses it to collect fresh outputs.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = "reports/result_artifact_manifest.csv"
RUN_INVENTORY = "reports/run_artifact_inventory.csv"
ARCHIVE = "results/HOSTED-METRICS-03"
PUBLISHED_RUN = f"{ARCHIVE}/generated-output-manifest-16000094749.json.gz"
EXTERNAL_EVIDENCE = "reports/external_validation_report.json"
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


def not_distributed(root: Path, committed: set[str]) -> pd.DataFrame:
    """Published run outputs that Git does not hold, with the hash recorded by the run."""
    rows = []
    if (root / PUBLISHED_RUN).is_file():
        published = json.loads(gzip.decompress((root / PUBLISHED_RUN).read_bytes()))
        for item in published["artifacts"]:
            archived = f"{ARCHIVE}/{Path(item['path']).name}.gz"
            if item["path"] in committed or item["path"] == MANIFEST:
                continue
            if archived not in committed:
                raise ValueError(f"No archived copy of {item['path']}")
            rows.append({
                "path": item["path"], "size_bytes": item["bytes"], "sha256": item["sha256"],
                "archived_copy": archived, "reason": "compressed copy is committed instead",
            })
    if (root / EXTERNAL_EVIDENCE).is_file():
        evidence = json.loads((root / EXTERNAL_EVIDENCE).read_text(encoding="utf-8"))["evidence"]
        rows += [
            {"path": name, "sha256": digest,
             "reason": "expression matrix or fitted model; rebuild with the full pipeline"}
            for name, digest in sorted(evidence["sha256"].items())
            if name.endswith((".parquet", ".joblib"))
        ]
    return pd.DataFrame(rows).assign(distribution="not_distributed")


def artifact_manifest(root: Path) -> pd.DataFrame:
    names = committed_files(root)
    manifest = pd.concat(
        [describe(root, names).assign(distribution="repository"), not_distributed(root, set(names))],
        ignore_index=True,
    )
    columns = ["path", "size_bytes", "sha256", "distribution", "archived_copy", "reason"]
    return manifest.reindex(columns=columns).astype({"size_bytes": "Int64"})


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
    counts = manifest["distribution"].value_counts().to_dict()
    print(f"Recorded {len(manifest)} files in {MANIFEST}: {counts}")


if __name__ == "__main__":
    main()
