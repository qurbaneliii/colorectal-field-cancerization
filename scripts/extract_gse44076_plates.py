"""Read array-plate and scan information from the GSE44076 CEL headers.

GEO metadata has no batch field, but every HG-U219 CEL file stores its plate barcode.
"""
from __future__ import annotations

import gzip
import struct
import sys
import tarfile
from pathlib import Path

import pandas as pd
from scipy.stats import chi2_contingency

ROOT = Path(__file__).resolve().parents[1]
FIELDS = {
    "affymetrix-plate-barcode": "plate_barcode",
    "affymetrix-plate-peg-wellposition": "plate_well",
    "affymetrix-scan-date": "scan_time_utc",
    "affymetrix-scanner-id": "scanner_id",
}


def plate_fields(payload: bytes) -> dict[str, str]:
    """Return the first value of each plate field in a Command Console CEL header."""
    if payload[:1] != b"\x3b":
        raise ValueError("Not an Affymetrix Command Console CEL file")
    found = {}
    for name, column in FIELDS.items():
        encoded = name.encode("utf-16-be")
        # Parameters are stored as length-prefixed name, value and MIME type.
        start = payload.find(struct.pack(">i", len(name)) + encoded)
        if start < 0:
            raise ValueError(f"CEL header has no {name}")
        cursor = start + 4 + len(encoded)
        size, = struct.unpack(">i", payload[cursor : cursor + 4])
        value = payload[cursor + 4 : cursor + 4 + size]
        found[column] = value.decode("utf-16-be").rstrip("\0")
    return found


def main() -> None:
    archive = ROOT / "data/raw/GSE44076/GSE44076_RAW.tar"
    rows = []
    with tarfile.open(archive) as source:
        for member in source:
            with gzip.open(source.extractfile(member)) as cel:
                rows.append(
                    {"geo_accession": member.name.split("_")[0], **plate_fields(cel.read(400_000))}
                )
    metadata = pd.read_csv(ROOT / "data/metadata/gse44076_samples.csv", dtype=str)
    plates = metadata[["geo_accession", "patient_id", "tissue_class"]].merge(
        pd.DataFrame(rows), on="geo_accession", validate="one_to_one"
    )
    if len(plates) != len(metadata):
        raise ValueError("CEL headers and sample metadata do not match")
    plates.to_csv(ROOT / "data/metadata/gse44076_array_plates.csv", index=False)
    counts = pd.crosstab(plates["plate_barcode"], plates["tissue_class"])
    print(counts.to_string())
    print(f"chi-square p={chi2_contingency(counts).pvalue:.3f}")


if __name__ == "__main__":
    sys.exit(main())
