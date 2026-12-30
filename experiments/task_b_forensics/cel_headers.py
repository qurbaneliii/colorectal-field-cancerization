"""Read array-processing fields from GSE44076 CEL headers and test their alias with class.

The archive is read in place and never extracted. No expression value is used.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re
import struct
import subprocess
import sys
import tarfile

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.task_b_forensics.recheck import recompute  # noqa: E402
from src.data.provenance import file_sha256  # noqa: E402

META = ROOT / "data/metadata/gse44076_samples.csv"
MEMBERS = ROOT / "results/ai_audit/gse44076_raw_integrity_members.csv"
PINS = ROOT / "results/ai_audit/current_geo_archive_pins.json"
SCORES = ROOT / "results/NEST-CAL-B-02/donor_means.csv"
PLAN = ROOT / "reports/task_b_forensics/HEADER_AND_DIRECTION_PLAN.md"
FIELDS = {
    "affymetrix-scan-date": "scan_utc",
    "affymetrix-scanner-id": "scanner",
    "affymetrix-plate-barcode": "plate_barcode",
    "affymetrix-array-barcode": "array_barcode",
    "affymetrix-plate-peg-wellposition": "well",
    "affymetrix-Hyb-Start-Time": "hyb_start",
    "affymetrix-Hyb-Stop-Time": "hyb_stop",
    "affymetrix-Fluidics-Date": "fluidics_start",
    "affymetrix-FullPath": "array_file",
}


def header_value(data, name):
    """Return one Command Console parameter: UTF-16BE name, sized value, UTF-16BE MIME type."""
    key = name.encode("utf-16-be")
    at = data.find(struct.pack(">i", len(name)) + key)
    if at < 0:
        return None
    start = at + 4 + len(key)
    size = struct.unpack(">i", data[start:start + 4])[0]
    raw = data[start + 4:start + 4 + size]
    width = struct.unpack(">i", data[start + 4 + size:start + 8 + size])[0]
    mime = data[start + 8 + size:start + 8 + size + 2 * width].decode("utf-16-be")
    if mime == "text/plain":
        return raw.decode("utf-16-be").rstrip("\0")
    if mime == "text/ascii":
        return raw.decode("ascii").rstrip("\0")
    return str(struct.unpack(">i", raw[:4])[0]) if mime.startswith("text/x-calvin-int") else None


def parse(item):
    name, payload = item
    data = gzip.decompress(payload)
    if data[:2] != b"\x3b\x01":
        raise ValueError(f"Not a Command Console file: {name}")
    row = {"geo_accession": name.split("_")[0], "cel_sha256": hashlib.sha256(data).hexdigest()}
    row.update({column: header_value(data[:262144], field) for field, column in FIELDS.items()})
    return row


def alias(frame, group):
    """Describe how a processing variable overlaps the two Task B classes."""
    table = pd.crosstab(frame[group], frame.tissue_class)
    mixed = table.index[(table > 0).all(axis=1)]
    case = frame.tissue_class.eq("adjacent_normal").to_numpy()
    dummies = pd.get_dummies(frame[group], dtype=float).to_numpy()[:, 1:]
    x = np.column_stack([np.ones(len(frame)), case, dummies])
    without = np.linalg.matrix_rank(np.delete(x, 1, axis=1))
    inside = frame[frame[group].isin(mixed)]
    return dict(
        variable=group, groups=len(table), groups_with_both_classes=len(mixed),
        columns=x.shape[1], rank=int(np.linalg.matrix_rank(x)),
        class_estimable_given_group=bool(np.linalg.matrix_rank(x) > without),
        controls_in_mixed_groups=int(inside.tissue_class.eq("healthy").sum()),
        cases_in_mixed_groups=int(inside.tissue_class.eq("adjacent_normal").sum()),
    ), table, mixed


def run(archive, out):
    expected = json.loads(PINS.read_text())["archives"]["GSE44076_RAW.tar"]
    if file_sha256(archive) != expected:
        raise ValueError("Archive differs from the pinned current GEO file")
    with tarfile.open(archive) as tar:
        items = [(m.name, tar.extractfile(m).read()) for m in tar if m.name.endswith(".CEL.gz")]
    with ProcessPoolExecutor() as pool:
        frame = pd.DataFrame(pool.map(parse, items, chunksize=8))
    known = pd.read_csv(MEMBERS).set_index("geo_accession").cel_sha256
    meta = pd.read_csv(META).set_index("geo_accession")
    if set(frame.geo_accession) != set(meta.index) or not frame.geo_accession.is_unique:
        raise ValueError("CEL roster differs from the study metadata")
    if not (known.loc[frame.geo_accession].to_numpy() == frame.cel_sha256).all():
        raise ValueError("A CEL file differs from the verified integrity record")
    if frame[["scan_utc", "plate_barcode", "hyb_start"]].isna().any().any():
        raise ValueError("Missing processing fields")
    frame.insert(1, "tissue_class", meta.loc[frame.geo_accession, "tissue_class"].to_numpy())
    frame.insert(2, "donor", meta.loc[frame.geo_accession, "donor_or_patient_group"].to_numpy())
    frame["scan_date"] = frame.scan_utc.str[:10]
    frame["hyb_date"] = pd.to_datetime(
        frame.hyb_start, format="%m/%d/%Y %I:%M:%S %p").dt.strftime("%Y-%m-%d")
    # The stored path can hold operator directories. Keep the file name only.
    frame["array_file"] = frame.array_file.str.split(re.compile(r"[\\/]")).str[-1]
    frame["lab_sequence"] = frame.array_file.str.extract(r"_10SE(\d+)\.ARR$")[0].astype(int)
    frame = frame.sort_values(["scan_utc", "geo_accession"])

    task_b = frame[frame.tissue_class.ne("tumor")]
    results, within = [], []
    scores = pd.read_csv(SCORES).query("method == 'native_0.5'").set_index("sample_id")
    for variable in ("plate_barcode", "hyb_date", "scan_date"):
        summary, _, mixed = alias(task_b, variable)
        results.append(summary)
        if min(summary["controls_in_mixed_groups"], summary["cases_in_mixed_groups"]) < 10:
            continue
        for scope, groups in [("all mixed groups", mixed)] + [(g, [g]) for g in mixed]:
            ids = task_b.loc[task_b[variable].isin(groups), "geo_accession"]
            part = scores.loc[ids]
            if part.observed.nunique() == 2:
                value = recompute(part.observed, part.score, part.decision)
                within.append(dict(variable=variable, scope=scope, controls=int((~part.observed).sum()),
                                   cases=int(part.observed.sum()), roc_auc=value["roc_auc"],
                                   balanced_accuracy=value["balanced_accuracy"]))
    case = task_b.tissue_class.eq("adjacent_normal").to_numpy()
    order = rankdata(task_b.lab_sequence) / len(task_b)
    pairs = frame[frame.tissue_class.ne("healthy")].pivot(
        index="donor", columns="tissue_class", values="plate_barcode")
    out.mkdir(parents=True, exist_ok=False)
    frame.to_csv(out / "array_processing.csv", index=False)
    frame.groupby(["plate_barcode", "hyb_date", "scan_date", "tissue_class"]).size().unstack(
        fill_value=0).to_csv(out / "processing_by_class.csv")
    pd.DataFrame(results).to_csv(out / "alias_diagnostics.csv", index=False)
    pd.DataFrame(within, columns=["variable", "scope", "controls", "cases", "roc_auc",
                                  "balanced_accuracy"]).to_csv(
        out / "existing_score_within_groups.csv", index=False)
    manifest = dict(
        experiment="CEL-HEADER-03",
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, cwd=ROOT).strip(),
        script_sha256=file_sha256(Path(__file__)), arrays=len(frame),
        distinct_scanners=int(frame.scanner.nunique()),
        tumor_normal_pairs_on_one_plate=int((pairs.tumor == pairs.adjacent_normal).sum()),
        tumor_normal_pairs=len(pairs),
        # Added after the planned output was seen: does laboratory order follow class?
        post_hoc_lab_sequence_auc=float(recompute(case, order, order >= 0.5)["roc_auc"]),
        post_hoc_plate_rows_with_both_classes=int(
            task_b.groupby(task_b.well.str[0]).tissue_class.nunique().eq(2).sum()),
        input_sha256={"GSE44076_RAW.tar": expected, **{
            str(p.relative_to(ROOT)): file_sha256(p) for p in (META, MEMBERS, SCORES, PLAN)}},
        output_sha256={p.name: file_sha256(p) for p in sorted(out.glob("*.csv"))})
    (out / "run.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print((out / "processing_by_class.csv").read_text())
    print((out / "alias_diagnostics.csv").read_text())
    print((out / "existing_score_within_groups.csv").read_text())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.archive, args.out)
