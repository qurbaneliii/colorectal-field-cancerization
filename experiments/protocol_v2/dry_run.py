"""Protocol v2: run the complete program on synthetic files with a known answer. No real expression value is used.

Usage: python experiments/protocol_v2/dry_run.py
Every file has the format of the real one: GEO series matrices, raw HG-U219 arrays, recount3 gene sums, a count table and the
annotation files.
Writes results/protocol_v2/synthetic_dry_run.csv.
"""
from __future__ import annotations

import gzip
import io
import shutil
import sqlite3
import struct
import tarfile
import tempfile
from pathlib import Path

import arrays
import h1
import numpy as np
import pandas as pd
import run
from h1 import core
from joblib import Parallel, delayed

SILENT = -6.0                       # log2 abundance of genes that mucosa does not express
ARRAY = {"GSE90627", "GSE44076", "GSE66407"}
STEP = 0.35                         # log2 change of every score gene from far to near in the synthetic patients
MARKERS = {"HOXD10": -1.0, "HOXD13": 1.0, "HOXB13": 0.0}   # rectum minus sigmoid or left colon; PRAC1 is silent
PROBES = 5                          # probes of each gene on the synthetic raw arrays
CASES = [
    # name, share explained by position, spread between people in log2 units, compression of HG-U219 arrays, expected final outcome,
    # and compression that comes only from the processing of the deposited GSE66407 values
    ("position explains nothing", 0.0, 0.05, 1.0, "not explained"),
    ("position explains half", 0.5, 0.05, 1.0, "partly explained"),
    ("position explains all", 1.0, 0.05, 1.0, "explained"),
    ("score falls toward the rectum", -0.5, 0.05, 1.0, "not explained"),
    ("position explains all, HG-U219 halves every change", 1.0, 0.05, 0.5, "inconclusive"),
    ("all, with the middle published spread", 1.0, 0.30, 1.0, ""),
    ("position predicts more than the shift", 1.6, 0.05, 1.0, "over-explained"),
    ("position explains all, deposited GSE66407 values are compressed", 1.0, 0.05, 1.0, "not explained", 0.4),
]


def wide(text: str) -> bytes:
    return struct.pack(">i", len(text)) + text.encode("utf-16-be")


def array_file(values: np.ndarray, side: int) -> bytes:
    """A minimal Affymetrix Command Console file with a square grid of intensities."""
    number = b"".join(wide(f"affymetrix-cel-{name}") + struct.pack(">i", 16) + struct.pack(">i", side) + bytes(12) + wide("text/x-calvin-integer-32")
                      for name in ("rows", "cols"))
    head = b"\x3b\x01" + struct.pack(">i", 1)
    group = len(head) + 4 + len(number)
    named = struct.pack(">i", 1) + wide("Default Group")
    table = group + 8 + len(named)
    columns = wide("Intensity") + struct.pack(">i", 0) + struct.pack(">I", 1) + wide("Intensity") + struct.pack(">bi", 6, 4) + struct.pack(">I", side**2)
    first = table + 8 + len(columns)
    body = np.zeros(side**2, dtype=">f4")
    body[:len(values)] = values
    return b"".join([head, struct.pack(">I", group), number, struct.pack(">II", 0, table), named,
                     struct.pack(">II", first, first + 4 * side**2), columns, body.tobytes()])


class World:
    """Synthetic genes with fixed abundance, length and identifiers."""

    def __init__(self, seed: int, background: int | None = None):
        self.rng = np.random.default_rng(seed)
        genes, self.samples, self.config = run.design()
        reference = core.reference_genes()["gene_symbol"]
        rule = self.config["markers"]
        if background:
            score = genes.index[genes["direction"].ne(0)]
            genes = genes.loc[score.union(genes.index[:background])]
        extra = reference[reference.isin(rule["tested"] + rule["described"]) | reference.str.match(rule["silent_control"])]
        self.symbols = pd.concat([genes["gene_symbol"], extra[~extra.index.isin(genes.index)]])
        self.direction = genes["direction"].reindex(self.symbols.index).fillna(0).to_numpy(float)
        self.level = self.rng.normal(4, 2.5, len(self.symbols))
        silent = self.symbols.str.match(rule["silent_control"]) | self.symbols.eq("PRAC1")
        self.level[silent.to_numpy()] = SILENT
        self.level[self.symbols.isin(list(MARKERS)).to_numpy()] = 5
        self.length = self.rng.lognormal(7.5, 0.6, len(self.symbols)).round()
        self.ensembl = [f"ENSG{int(entrez):011d}" for entrez in self.symbols.index]
        self.genes = genes

    def truth(self, table: pd.DataFrame, step: dict[str, float], spread: float, markers: bool) -> np.ndarray:
        """Log2 abundance, gene x sample. Each person has one own size of the change at every site, and own gene levels."""
        people = table["person"].unique()
        size = {(p, s): self.rng.normal(v, spread if v or s in h1.NEAR else 0) for p in people for s, v in step.items()}
        own = dict(zip(people, self.rng.normal(0, 0.3, (len(people), len(self.level))), strict=True))
        columns = []
        for row in table.itertuples():
            value = self.level + own[row.person] + self.direction * size[row.person, row.site]
            if markers and row.site == "rectum":
                value = value + self.symbols.map(MARKERS).fillna(0).to_numpy(float)
            columns.append(value)
        return np.column_stack(columns)

    def measure(self, dataset: str, log2: np.ndarray, compression: float) -> np.ndarray:
        if dataset in ARRAY:        # background light hides weak genes; compression shrinks every log2 difference
            center = self.level[:, None]
            signal = center + (log2 - center) * (compression if dataset != "GSE90627" else 1.0)
            return np.log2(2**signal + 2.0**2) + self.rng.normal(0, 0.15, log2.shape)
        rate = 2**log2 * self.length[:, None]
        depth = self.rng.uniform(5e6, 30e6, log2.shape[1])
        noisy = rate * 2 ** self.rng.normal(0, 0.15, log2.shape)
        return self.rng.poisson(noisy / noisy.sum(axis=0) * depth)

    def expected_shift(self, people: int = 200) -> float:
        """Near-minus-far shift of the score on the scale of GSE90627, averaged over many synthetic people."""
        table = pd.DataFrame({"person": np.repeat(np.arange(people), 2), "sample": np.arange(2 * people), "site": ["near", "far"] * people})
        log2 = self.truth(table, {"near": STEP, "far": 0.0}, 0.0, False)
        values = pd.DataFrame(self.measure("GSE90627", log2, 1.0), index=self.symbols.index)
        scores = h1.score(values, self.genes).to_numpy()
        return float((scores[::2] - scores[1::2]).mean())

    def write(self, folder: Path, dataset: str, table: pd.DataFrame, log2: np.ndarray, compression: float) -> None:
        values = pd.DataFrame(self.measure(dataset, log2, compression), columns=table["sample"].to_numpy())
        if dataset in ARRAY:
            index = [f"{e}_at" for e in self.ensembl] if dataset == "GSE66407" else [f"P{e}" for e in self.symbols.index]
            if dataset == "GSE44076":
                index = self.probe_sets()
            values.insert(0, "ID_REF", index)
            with gzip.open(folder / f"{dataset}_series_matrix.txt.gz", "wt", compresslevel=1) as handle:
                handle.write('!Series_title\t"synthetic"\n!series_matrix_table_begin\n')
                handle.write("\t".join(f'"{c}"' for c in values) + "\n")
                values.to_csv(handle, sep="\t", header=False, index=False, float_format="%.3f")
                handle.write("!series_matrix_table_end\n")
        elif dataset == "GSE319878":
            values.insert(0, "gene", self.symbols.to_numpy())
            values.to_csv(folder / "GSE319878_countsNDI.csv.gz", index=False, compression={"method": "gzip", "compresslevel": 1})
        else:
            values = values * 50
            values.insert(0, "gene_id", [f"{e}.1" for e in self.ensembl])
            name = f"tcga.gene_sums.{dataset[5:]}" if dataset.startswith("TCGA") else f"sra.gene_sums.{dataset}"
            with gzip.open(folder / f"{name}.G026.gz", "wt", compresslevel=1) as handle:
                handle.write("##annotation=synthetic\n")
                values.to_csv(handle, sep="\t", index=False)

    def probe_sets(self) -> list[str]:
        """One Affymetrix probe set for every gene, from the real annotation of GSE44076."""
        names = run.probe_genes().reset_index().drop_duplicates("entrez_id").set_index("entrez_id")["probe_id"]
        return names.reindex(self.symbols.index).to_list()

    def write_raw(self, folder: Path, truths: dict[str, tuple[pd.DataFrame, np.ndarray]], compression: float, seed: int) -> None:
        """Raw arrays with the same truth as the deposited tables: probe affinity, background light and noise."""
        rng, count = np.random.default_rng(seed), len(self.symbols) * PROBES
        owner, side = np.repeat(np.arange(len(self.symbols)), PROBES), int(np.ceil(np.sqrt(count)))
        with sqlite3.connect(folder / arrays.DESIGN) as connection:
            pd.DataFrame({"fid": np.arange(count) + 1, "fsetid": owner + 1}).to_sql("pmfeature", connection, index=False)
            pd.DataFrame({"fsetid": np.arange(len(self.symbols)) + 1, "man_fsetid": self.probe_sets()}).to_sql("featureSet", connection, index=False)
        connection.close()
        affinity = rng.normal(0, 1, count)
        for dataset, (table, log2) in truths.items():
            center = self.level[:, None]
            signal = (center + (log2 - center) * compression)[owner] + affinity[:, None] + rng.normal(0, 0.15, (count, log2.shape[1]))
            light = 30 * 2**signal + rng.normal(100, 10, signal.shape).clip(1)
            with tarfile.open(folder / f"{dataset}_RAW.tar", "w") as tar:
                for column, sample in enumerate(table["sample"]):
                    data = gzip.compress(array_file(light[:, column], side), compresslevel=1)
                    member = tarfile.TarInfo(f"{sample}_synthetic.CEL.gz")
                    member.size = len(data)
                    tar.addfile(member, io.BytesIO(data))

    def annotation(self, folder: Path) -> None:
        names = list(zip(self.symbols.index, self.symbols, self.ensembl, self.length, strict=True))
        with gzip.open(folder / "Homo_sapiens.gene_info.gz", "wt") as handle:
            handle.write("GeneID\tSymbol\tdbXrefs\n" + "".join(f"{e}\t{s}\tEnsembl:{g}\n" for e, s, g, _ in names))
        with gzip.open(folder / run.LENGTHS, "wt") as handle:
            handle.write("".join(f'chr1\tX\tgene\t1\t2\t{n:.0f}\t+\t.\tgene_id "{g}.1";\n' for _, _, g, n in names))
        (folder / "GPL17077.txt").write_text("ID\tSPOT_ID\tLOCUSLINK_ID\n" + "".join(f"P{e}\tx\t{e}\n" for e, *_ in names), encoding="utf-8")


def one_case(name: str, explained: float, spread: float, compression: float, expected: str, processing: float = 1.0, *, seed: int,
             background: int | None = None, reply: pd.DataFrame | None = None) -> dict:
    world = World(seed, background)
    folder = Path(tempfile.mkdtemp(prefix="protocol_v2_"))
    try:
        world.annotation(folder)
        steps = {"near": STEP, "far": 0.0, "rectum": explained * STEP, "sigmoid": 0.0, "left": 0.0, "right": 0.0}
        tumor = pd.read_csv(run.HERE / "anchors.csv", dtype=str)
        near_far = world.samples[world.samples["dataset"].eq("GSE90627")]
        extra = tumor[tumor["dataset"].eq("GSE90627") & tumor["site"].eq("tumor")]
        both = pd.concat([near_far, extra])
        world.write(folder, "GSE90627", both, world.truth(both, steps | {"tumor": STEP + 1.5}, spread, False), 1.0)
        for dataset, part in tumor[tumor["dataset"].ne("GSE90627")].groupby("dataset"):
            truth = world.truth(part, {"normal": 0.0, "tumor": 1.5}, spread, False)
            world.write(folder, dataset, part, truth, compression)
            if dataset == "GSE44076":
                truths = {dataset: (part, truth)}
        for dataset in ("GSE66407", "SRP068609", "GSE319878"):
            part = world.samples[world.samples["dataset"].eq(dataset)]
            truth = world.truth(part, steps, spread, True)
            world.write(folder, dataset, part, truth, compression * processing if dataset in ARRAY else 1.0)
            if dataset == "GSE66407":
                truths[dataset] = (part, truth)
        world.write_raw(folder, truths, compression, seed + 1000)
        tables = run.analyze(folder, reply)
        true_shift = world.expected_shift()
    finally:
        shutil.rmtree(folder)
    table = tables["h1_residual"]
    row = table[table["role"].eq("PRIMARY")].iloc[0]
    repeat = table[table["role"].eq("replication")].iloc[0]
    raw = table[table["role"].str.contains("raw arrays")].iloc[0]
    markers = tables["marker_direction"]
    markers = markers[markers["dataset"].eq("GSE66407")].set_index("gene")
    truth = (1 - explained) * true_shift
    scale = tables["h1_scale"].set_index("dataset").loc["primary"]
    return {"case": name, "true_percent_explained": 100 * explained, "true_residual": truth, "residual": row["residual"],
            "residual_low": row["residual_low"], "residual_high": row["residual_high"],
            "interval_holds_truth": row["residual_low"] < truth < row["residual_high"],
            "percent_explained": row["percent_explained"], "known_change_ratio": scale["known_change_ratio"],
            "tumor_ratio": scale["tumor_ratio"], "units_comparable": row["units_comparable"], "outcome": row["outcome"],
            "final_outcome": row["final_outcome"], "overall_outcome": row["overall_outcome"], "expected": expected or "any", "as_expected": not expected or row["final_outcome"] == expected,
            "raw_residual": raw["residual"], "raw_residual_low": raw["residual_low"], "raw_residual_high": raw["residual_high"],
            "raw_tumor_ratio": tables["h1_scale"].set_index("dataset").loc["primary_raw", "tumor_ratio"], "raw_outcome": raw["final_outcome"],
            "replication_residual": repeat["residual"], "replication_outcome": repeat["final_outcome"],
            "HOXD10": markers.loc["HOXD10", "log2_difference"], "HOXD13": markers.loc["HOXD13", "log2_difference"],
            "PRAC1": markers.loc["PRAC1", "status"], "tests": "; ".join(tables["h1_secondary_tests"]["test"]),
            "roles": "; ".join(table["role"])}


def main() -> None:
    seed = run.design()[2]["seed"]
    rows = Parallel(n_jobs=4)(delayed(one_case)(*case, seed=seed + i) for i, case in enumerate(CASES))
    run.OUTPUT.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(rows).drop(columns=["tests", "roles"]).round(4)
    table.to_csv(run.OUTPUT / "synthetic_dry_run.csv", index=False)
    print(table.T.to_string(header=False))


if __name__ == "__main__":
    main()
