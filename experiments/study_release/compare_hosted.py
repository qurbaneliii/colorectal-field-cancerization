"""Compare archived and exact-revision hosted exports after verifying every listed byte digest."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(path, revision):
    exported = json.loads((path / "generated-output-manifest.json").read_text())
    if (
        exported["analysis_commit"] != revision
        or exported["archive_identity"] != "current-geo"
        or exported["missing_or_stale_required_outputs"]
    ):
        raise ValueError("Wrong, incomplete or stale hosted analysis")
    for record in exported["artifacts"]:
        p = path / record["path"]
        if digest(p) != record["sha256"] or p.stat().st_size != record["bytes"]:
            raise ValueError(f"Invalid exported artifact {p.name}")
    for key, name in [
        ("inputs_sha256", "inputs.json"),
        ("stages_sha256", "stages.csv"),
        ("test_log_sha256", "full-data-test.log"),
    ]:
        if exported[key] != digest(path / name):
            raise ValueError(f"Invalid {name} evidence")
    stages = pd.read_csv(path / "stages.csv")
    assert len(stages) == 20 and stages.status.eq("PASS").all() and stages.exit_code.eq(0).all()
    return exported


def tabular(left, right):
    if left.read_bytes().replace(b"\r\n", b"\n") == right.read_bytes().replace(b"\r\n", b"\n"):
        return "line endings"
    a, b = pd.read_csv(left), pd.read_csv(right)
    if not a.columns.equals(b.columns) or a.shape != b.shape:
        return "shape"
    for name in a.columns:
        x, y = a[name], b[name]
        if pd.api.types.is_float_dtype(x) or pd.api.types.is_float_dtype(y):
            try:
                if not np.allclose(
                    x.to_numpy(float), y.to_numpy(float), equal_nan=True, rtol=1e-7, atol=1e-10
                ):
                    return "value or order"
            except (ValueError, TypeError):
                return "value or dtype"
        elif not x.equals(y):
            return "value or order"
    return "numeric or CSV format tolerance"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("fresh", type=Path)
    parser.add_argument("original_revision")
    parser.add_argument("fresh_revision")
    a = parser.parse_args()
    prior = verify(a.original, a.original_revision)
    fresh = verify(a.fresh, a.fresh_revision)
    if json.loads((a.original / "inputs.json").read_text()) != json.loads(
        (a.fresh / "inputs.json").read_text()
    ):
        raise ValueError("Reproduction used different input pins")
    old = {x["path"]: x["sha256"] for x in prior["artifacts"]}
    new = {x["path"]: x["sha256"] for x in fresh["artifacts"]}
    rows = []
    for name in sorted(old.keys() | new.keys()):
        if name not in old or name not in new:
            change = "one export only"
        elif old[name] == new[name]:
            change = "exact"
        elif name.startswith(("results/tables/table_", "results/metrics/")) and name.endswith(
            ".csv"
        ):
            change = tabular(a.original / name, a.fresh / name)
        elif (a.original / name).read_bytes().replace(b"\r\n", b"\n") == (
            a.fresh / name
        ).read_bytes().replace(b"\r\n", b"\n"):
            change = "line endings"
        elif name.startswith("results/figures/") and name.endswith((".pdf", ".svg")):
            png = str(Path(name).with_suffix(".png"))
            if png in old and old[png] == new.get(png):
                change = "vector bytes changed, companion raster exact"
            else:
                change = "vector bytes changed, raster requires review"
        elif name.startswith("manuscript/"):
            change = "manuscript wording or metadata"
        elif name.startswith("models/") and name.endswith(".json"):
            left, right = [json.loads((root / name).read_text()) for root in (a.original, a.fresh)]
            env = {"repository_commit", "software_versions"}
            fields = {key for key in left.keys() | right.keys() if left.get(key) != right.get(key)}
            change = (
                "model card provenance only"
                if fields <= env
                else "model card fields: " + "|".join(sorted(fields))
            )
        elif name == "reports/external_validation_report.json":
            left, right = [json.loads((root / name).read_text()) for root in (a.original, a.fresh)]
            left.pop("evidence", None)
            right.pop("evidence", None)
            change = (
                "external report provenance only"
                if left == right
                else "external report scientific content differs"
            )
        else:
            change = "render, provenance or content difference pending interpretation"
        rows.append(
            {
                "path": name,
                "comparison": change,
                "original_sha256": old.get(name, ""),
                "fresh_sha256": new.get(name, ""),
            }
        )
    data = pd.DataFrame(rows)
    print(
        f"Verified {len(old)} original and {len(new)} fresh exports and all 20 stage records each"
    )
    print(data.groupby("comparison").size().to_string())
    print(
        data.loc[
            data.path.str.startswith(("results/tables/table_", "results/metrics/"))
            & data.comparison.isin(["shape", "value or order", "value or dtype"]),
            ["path", "comparison"],
        ].to_string(index=False)
    )
    pending = data.loc[
        data.comparison.isin(
            [
                "render, provenance or content difference pending interpretation",
                "manuscript wording or metadata",
            ]
        ),
        "path",
    ]
    print("Other changed paths: " + ", ".join(pending))
    data.to_csv("hosted-export-comparison.csv", index=False)


if __name__ == "__main__":
    main()
