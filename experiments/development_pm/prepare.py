"""Verify a public development archive and cache label-free single-array PM statistics."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src.data.provenance import file_sha256  # noqa: E402


DESIGN_SHA = "509ad38eba47a07fe4ffea9593fc533551d63ea6c5ac07054721493417010662"


def prepare(archive, design, cache, r_command, sample=None):
    accession = "GSE44076"
    extractor = Path(__file__).with_name("extract_pm.R")
    mapping = ROOT / "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv"
    pin = json.loads((ROOT / "results/ai_audit/current_geo_archive_pins.json").read_text())
    if file_sha256(archive) != pin["archives"][archive.name]:
        raise ValueError("Development TAR digest mismatch")
    common = {key: file_sha256(path) for key, path in {
        "design": design, "r_code": extractor, "loader": Path(__file__), "mapping": mapping,
        "native_lock": ROOT / "renv.lock", "python_lock": ROOT / "requirements-lock.txt"}.items()}
    if common["design"] != DESIGN_SHA:
        raise ValueError("Wrong pd.hg.u219 SQLite design")
    cache.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(design.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        rows = conn.execute("SELECT fid, man_fsetid FROM pmfeature JOIN featureSet "
                            "USING(fsetid) ORDER BY fid").fetchall()
    ids, groups = np.unique([str(r[1]) for r in rows], return_inverse=True)
    feature_indices = np.column_stack(([r[0] for r in rows], groups + 1)).astype("<i4")
    with (ROOT / "results/ai_audit/gse44076_raw_integrity_members.csv").open() as stream:
        expected = list(csv.DictReader(stream))
    entries = []
    with tarfile.open(archive) as tar, TemporaryDirectory(dir=cache) as tmp:
        temp = Path(tmp)
        design_bin = temp / "probe_indices.bin"
        feature_indices.tofile(design_bin)
        for row in expected:
            gsm = row["geo_accession"]
            if sample and sample != gsm:
                continue
            cel_hash = row["gzip_sha256"]
            identity = dict(common, accession=accession, sample_id=gsm, gzip_sha256=cel_hash)
            key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
            target = cache / (key + ".bin")
            marker = cache / (key + ".json")
            if marker.exists():
                saved = json.loads(marker.read_text())
                if saved["identity"] != identity or file_sha256(target) != saved["output_sha256"]:
                    raise ValueError("Invalid PM cache entry")
            else:
                cel = temp / (gsm + ".CEL.gz")
                cel.write_bytes(tar.extractfile(row["member"]).read())
                if file_sha256(cel) != cel_hash:
                    raise ValueError("Development CEL failed its member pin")
                output = temp / "pm.bin"
                subprocess.run([*r_command, str(extractor), str(cel), str(design_bin),
                                str(output)], check=True, stdout=subprocess.DEVNULL)
                if output.stat().st_size != (len(ids) + 4097) * 8:
                    raise ValueError("Incomplete PM cache output")
                data = np.fromfile(output, dtype="<f8")
                if not np.isfinite(data).all() or np.any(np.diff(data[-4097:]) < 0):
                    raise ValueError("Invalid single-array statistics")
                saved = {"identity": identity, "output_sha256": file_sha256(output)}
                output.replace(target)
                (temp / "record.json").write_text(json.dumps(saved, sort_keys=True))
                (temp / "record.json").replace(marker)
            entries.append(dict(sample_id=gsm, file=target.name, sha256=saved["output_sha256"],
                                cel_sha256=cel_hash))
            if len(entries) % 25 == 0:
                print(f"{len(entries)} arrays verified", flush=True)
        if not entries:
            raise ValueError("No sample matched the pinned archive")
        manifest = dict(probes=ids.tolist(), inputs=entries, contract=common,
                        archive_sha256=pin["archives"][archive.name])
        (temp / "index.json").write_text(json.dumps(manifest, sort_keys=True))
        (temp / "index.json").replace(cache / ("index.json" if sample is None else sample + ".json"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "design", "cache"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--sample")
    parser.add_argument("--r-command", nargs="+", default=["Rscript", "--vanilla"])
    args = parser.parse_args()
    prepare(args.archive, args.design, args.cache, args.r_command, args.sample)
