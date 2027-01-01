"""Protocol v2: one pipeline from raw HG-U219 arrays to expression values, for GSE66407 and GSE44076 alike.

Steps of RMA as in Bioconductor: background correction, quantile normalization, median polish per Affymetrix probe set.
Each dataset is processed by itself, with its planned arrays only.

Usage: python experiments/protocol_v2/arrays.py CACHE_DIR
Checks the pipeline on GSE44076, which is open already: all 246 raw arrays against the deposited RMA values of its authors.
Writes results/protocol_v2/raw_array_check.csv.
"""
from __future__ import annotations

import gzip
import re
import sqlite3
import struct
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtr

DESIGN = "pd.hg.u219.sqlite"
CHUNK = 4000                                         # probe sets summarized at a time


# ---- Files ----
def _text(data: bytes, at: int) -> int:
    """Position after a UTF-16 string with its length in front."""
    return at + 4 + 2 * struct.unpack_from(">i", data, at)[0]


def _blob(data: bytes, at: int) -> int:
    return at + 4 + struct.unpack_from(">i", data, at)[0]


def header_number(data: bytes, name: str) -> int:
    key = struct.pack(">i", len(name)) + name.encode("utf-16-be")
    at = data.find(key, 0, 300_000)
    if at < 0:
        raise ValueError(f"No {name} in the array header")
    return struct.unpack_from(">i", data, at + len(key) + 4)[0]


def intensities(data: bytes) -> np.ndarray:
    """First data set ("Intensity") of an Affymetrix Command Console file, one value per cell."""
    if data[:2] != b"\x3b\x01":
        raise ValueError("Not a Command Console file")
    group = struct.unpack_from(">I", data, 6)[0]
    at = struct.unpack_from(">I", data, group + 4)[0]                 # first data set of the first group
    first = struct.unpack_from(">I", data, at)[0]
    at = _text(data, at + 8)
    parameters = struct.unpack_from(">i", data, at)[0]
    at += 4
    for _ in range(parameters):
        at = _text(data, _blob(data, _text(data, at)))
    columns = struct.unpack_from(">I", data, at)[0]
    at = _text(data, at + 4)
    kind, size = struct.unpack_from(">bi", data, at)
    rows = struct.unpack_from(">I", data, at + 5)[0]
    if (columns, kind, size) != (1, 6, 4) or rows != header_number(data, "affymetrix-cel-rows") * header_number(data, "affymetrix-cel-cols"):
        raise ValueError("Unexpected layout of the intensity table")
    return np.frombuffer(data, dtype=">f4", count=rows, offset=first).astype(np.float64)


def read_probes(archive: Path, samples: list[str], design: Path) -> tuple[np.ndarray, pd.Series]:
    """Perfect-match probes x planned samples, and the probe set of every probe."""
    with sqlite3.connect(f"file:{design}?mode=ro", uri=True) as connection:
        table = pd.read_sql("SELECT fid, man_fsetid FROM pmfeature JOIN featureSet USING(fsetid) ORDER BY man_fsetid, fid", connection)
    cells, planned, columns = table["fid"].to_numpy() - 1, set(samples), {}
    with tarfile.open(archive) as tar:
        for member in tar:
            name = re.match(r"(GSM\d+)", member.name)
            if name and name[1] in planned and member.name.upper().endswith(".CEL.GZ"):
                columns[name[1]] = intensities(gzip.decompress(tar.extractfile(member).read()))[cells]
    missing = planned - set(columns)
    if missing:
        raise ValueError(f"No raw array for {sorted(missing)}")
    return np.column_stack([columns[s] for s in samples]), table["man_fsetid"].astype(str)


# ---- RMA ----
def _mode(values: np.ndarray, points: int = 2**14) -> float:
    """Place of the highest density (Epanechnikov kernel, bandwidth of R's nrd0)."""
    spread = min(values.std(ddof=1), np.subtract(*np.percentile(values, [75, 25])) / 1.34) or values.std(ddof=1)
    width = 0.9 * spread * len(values) ** -0.2
    low, high = values.min() - 3 * width, values.max() + 3 * width
    step = (high - low) / (points - 1)
    counts = np.bincount(np.rint((values - low) / step).astype(int), minlength=points).astype(float)
    half = width * np.sqrt(5)
    offsets = np.arange(-int(half / step), int(half / step) + 1) * step
    size = 2 * points
    density = np.fft.irfft(np.fft.rfft(counts, size) * np.fft.rfft(1 - (offsets / half) ** 2, size), size)
    return low + (int(density.argmax()) - len(offsets) // 2) * step


def background(values: np.ndarray) -> np.ndarray:
    """RMA background of one array: normal noise plus exponential signal."""
    center = _mode(values)
    center = _mode(values[values < center])
    below, above = values[values < center] - center, values[values > center] - center
    sigma = np.sqrt((below**2).sum() / (len(below) - 1)) * np.sqrt(2)
    rate = 1 / _mode(above)
    shifted = values - center - rate * sigma**2
    return shifted + sigma * np.exp(-0.5 * (shifted / sigma) ** 2) / np.sqrt(2 * np.pi) / ndtr(shifted / sigma)


def quantile_normalize(matrix: np.ndarray) -> np.ndarray:
    order = np.argsort(matrix, axis=0, kind="stable")
    target = np.take_along_axis(matrix, order, axis=0).mean(axis=1)
    result = np.empty_like(matrix)
    np.put_along_axis(result, order, target[:, None], axis=0)
    return result


def median_polish(block: np.ndarray, rounds: int = 10, tolerance: float = 0.01) -> np.ndarray:
    """Sets x probes x arrays -> sets x arrays."""
    rest, overall = block.copy(), np.zeros(len(block))
    rows, columns = np.zeros(block.shape[:2]), np.zeros((len(block), block.shape[2]))
    before, active = np.zeros(len(block)), np.arange(len(block))
    for _ in range(rounds):
        part = rest[active]
        step = np.median(part, axis=2)
        part -= step[:, :, None]
        rows[active] += step
        center = np.median(columns[active], axis=1)
        columns[active] -= center[:, None]
        overall[active] += center
        step = np.median(part, axis=1)
        part -= step[:, None, :]
        columns[active] += step
        center = np.median(rows[active], axis=1)
        rows[active] -= center[:, None]
        overall[active] += center
        rest[active] = part
        now = np.abs(part).sum(axis=(1, 2))
        done = (now == 0) | (np.abs(now - before[active]) < tolerance * now)
        before[active] = now
        active = active[~done]
        if not len(active):
            break
    return overall[:, None] + columns


def rma(probes: np.ndarray, sets: pd.Series) -> pd.DataFrame:
    """log2 expression, probe set x array."""
    corrected = np.column_stack([background(probes[:, i]) for i in range(probes.shape[1])])
    log2 = np.log2(quantile_normalize(corrected)).astype(np.float32)
    names, start, size = np.unique(sets.to_numpy(str), return_index=True, return_counts=True)
    result = np.empty((len(names), probes.shape[1]))
    for count in np.unique(size):
        chosen = np.flatnonzero(size == count)
        for first in range(0, len(chosen), CHUNK):
            now = chosen[first:first + CHUNK]
            result[now] = median_polish(log2[start[now][:, None] + np.arange(count)].astype(np.float64))
    return pd.DataFrame(result, index=names)


def from_raw(archive: Path, samples: list[str], design: Path) -> pd.DataFrame:
    probes, sets = read_probes(archive, samples, design)
    return rma(probes, sets).set_axis(samples, axis=1)


def check(cache: Path) -> pd.DataFrame:
    from h1 import core

    deposited = core.series_matrix(cache / "GSE44076_series_matrix.txt.gz")
    own = from_raw(cache / "GSE44076_RAW.tar", deposited.columns.tolist(), cache / DESIGN).reindex(deposited.index)
    difference = (own - deposited).to_numpy()
    return pd.DataFrame([{"arrays": own.shape[1], "probe_sets": len(own), "missing_probe_sets": int(own.isna().any(axis=1).sum()),
                          "median_absolute_difference": np.median(np.abs(difference)), "percentile_99": np.percentile(np.abs(difference), 99),
                          "correlation": np.corrcoef(own.to_numpy().ravel(), deposited.to_numpy().ravel())[0, 1]}]).round(5)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    found = check(Path(sys.argv[1]))
    found.to_csv(Path(__file__).resolve().parents[2] / "results/protocol_v2/raw_array_check.csv", index=False)
    print(found.T.to_string(header=False))
