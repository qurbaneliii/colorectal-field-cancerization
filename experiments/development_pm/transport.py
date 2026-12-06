"""Fit a prespecified transport refit, score unlabeled CELs and evaluate sealed scores."""

import argparse
from contextlib import contextmanager
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.verify_phase_ii import binary_metrics  # noqa: E402
from src.data.provenance import file_sha256  # noqa: E402
from src.preprocessing.frozen_quantile import FrozenQuantile  # noqa: E402

HERE = Path(__file__).parent
MAPPING = ROOT / "data/metadata"
PANEL = ["CEMIP", "ETV4"]
ENDPOINT = "primary_tumor_vs_normal_colon"
ASSAY = ["sample_id", "donor_id", "specimen_id", "accession", "platform", "member", "cel_sha256"]
GSE41258_ARCHIVE_SHA = "740aaf0c5ec4c0ba72107b1d4ef50b5a309cb5cab88aa29ea73fc48594f778ee"
CDF_SHA = "3b2bdb336b43bab4f11a6a054616511809d87b791638bb4da133a197afde5190"


def save(path, value):
    path.write_text(
        json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


@contextmanager
def new_directory(path):
    if path.exists():
        raise ValueError("Run output already exists")
    path.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=path.parent) as temp:
        stage = Path(temp) / "data"
        stage.mkdir()
        yield stage
        stage.rename(path)


def read_verified(path, digest):
    if file_sha256(path) != digest:
        raise ValueError(f"Checksum mismatch for {path.name}")
    return json.loads(path.read_text())


def fit(cache, cdf, dest, r_command):
    if file_sha256(cdf) != CDF_SHA:
        raise ValueError("Unknown GPL96 probe design")
    catalog = json.loads((cache / "index.json").read_text())
    development = (
        pd.read_csv(MAPPING / "gse44076_samples.csv", dtype=str)
        .query("inclusion_status == 'included' and tissue_class in ['adjacent_normal','tumor']")
        .set_index("geo_accession")
    )
    mapping_dev = MAPPING / "GSE44076_probe_gene_mapping_raw_cel_rma.csv"
    if catalog["contract"]["mapping"] != file_sha256(mapping_dev):
        raise ValueError("Incompatible development probe mapping")
    catalog_rows = {r["sample_id"]: r for r in catalog["inputs"]}
    samples = development.index.tolist()
    if (
        len(samples) != 196
        or development.patient_id.nunique() != 98
        or not development.index.is_unique
    ):
        raise ValueError("Unexpected development population")
    rows = [catalog_rows[i] for i in samples]
    arrays = []
    for row in rows:
        path = cache / row["file"]
        if file_sha256(path) != row["sha256"]:
            raise ValueError("Development input hash mismatch")
        arrays.append(np.fromfile(path, dtype="<f8"))
    pm = np.stack(arrays)
    reference = FrozenQuantile.fit(dict(zip(samples, pm[:, -4097:])), samples)
    probe_ranks = pd.DataFrame(pm[:, :-4097].T, index=catalog["probes"], columns=samples)
    dev_map = pd.read_csv(mapping_dev, keep_default_na=False)
    target_mapping = MAPPING / "GSE41258_probe_gene_mapping_raw_cel_rma.csv"
    target_map = pd.read_csv(target_mapping, keep_default_na=False)

    def mapped(frame):
        return set(frame.loc[frame.mapping_status.eq("mapped_unique"), "gene_symbol"])

    universe = sorted(mapped(dev_map) & mapped(target_map))
    if not set(PANEL) <= set(universe) or "FOXQ1" in universe:
        raise ValueError("Unexpected shared panel coverage")
    x = reference.transform(probe_ranks, dev_map)[universe].rank(axis=1, pct=True)[PANEL]
    scaler = StandardScaler().fit(x)
    model = LogisticRegression(
        C=1.0, class_weight="balanced", max_iter=1000, random_state=44076
    ).fit(scaler.transform(x), development.tissue_class.eq("tumor"))
    if model.classes_.tolist() != [False, True]:
        raise ValueError("Unexpected classifier class order")
    weights = dict(
        features=PANEL,
        mean=scaler.mean_.tolist(),
        scale=scaler.scale_.tolist(),
        coefficients=model.coef_[0].tolist(),
        intercept=float(model.intercept_[0]),
    )
    np.testing.assert_allclose(
        linear(x, weights), model.predict_proba(scaler.transform(x))[:, 1], rtol=1e-12, atol=1e-12
    )
    with new_directory(dest) as out:
        reference.save(out / "reference.json")
        save(out / "weights.json", weights)
        save(out / "rank_universe.json", universe)
        save(
            out / "training.json",
            dict(
                donor_id=sorted(development.patient_id.unique()),
                sample_id=samples,
                cel_sha256=[r["cel_sha256"] for r in rows],
            ),
        )
        shutil.copyfile(target_mapping, out / "mapping.csv")
        shutil.copyfile(HERE / "extract_pm.R", out / "extract_pm.R")
        subprocess.run(
            [
                *r_command,
                str(HERE / "export_u133a.R"),
                str(cdf),
                str(out / "design.bin"),
                str(out / "probes.txt"),
            ],
            check=True,
        )
        lock = dict(
            schema=1,
            model_id="C2-PM-L2-01",
            endpoint=ENDPOINT,
            classes=["normal_colon", "primary_tumor"],
            platform="GPL96",
            chip="HG-U133A",
            training_accession="GSE44076",
            evaluation_accession="GSE41258",
            evaluation_archive_sha256=GSE41258_ARCHIVE_SHA,
            annotation="hgu133acdf 2.18.0; unique manufacturer mapping",
            cdf_sha256=CDF_SHA,
            transform="RMA background, median PM percentile, frozen quantiles, shared-gene rank",
            qc="pinned CEL; platform and PM dimensions; finite intensity and positive corrected PM",
            cutoff=0.41,
            cutoff_provenance="historical reference threshold; no L2 threshold optimization",
            input_sha256={
                p.name: file_sha256(p)
                for p in [
                    MAPPING / "gse44076_samples.csv",
                    mapping_dev,
                    cache / "index.json",
                    ROOT / "requirements-lock.txt",
                    ROOT / "renv.lock",
                ]
            },
            environment=dict(
                python=platform.python_version(),
                R="4.5.1",
                affyio="1.78.0",
                preprocessCore="1.70.0",
            ),
            development_cache_contract=catalog["contract"],
            revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
            files={p.name: file_sha256(p) for p in out.iterdir()},
        )
        save(out / "bundle.json", lock)


def linear(x, weights):
    features = weights["features"]
    if (
        list(x.columns) != features
        or not x.columns.is_unique
        or not np.isfinite(x.to_numpy()).all()
    ):
        raise ValueError("Invalid ordered model features")
    mean, scale, coef = (
        np.asarray(weights[k], dtype=float) for k in ("mean", "scale", "coefficients")
    )
    if (
        any(a.shape != (len(features),) or not np.isfinite(a).all() for a in (mean, scale, coef))
        or (scale <= 0).any()
        or not np.isfinite(weights["intercept"])
    ):
        raise ValueError("Invalid numeric classifier")
    return expit(((x.to_numpy() - mean) / scale) @ coef + weights["intercept"])


def bundle(path, sha):
    lock = read_verified(path / "bundle.json", sha)
    required = {
        "reference.json",
        "weights.json",
        "rank_universe.json",
        "training.json",
        "mapping.csv",
        "extract_pm.R",
        "design.bin",
        "probes.txt",
    }
    if (
        lock["schema"] != 1
        or lock["endpoint"] != ENDPOINT
        or lock["classes"] != ["normal_colon", "primary_tumor"]
        or set(lock["files"]) != required
        or not 0 < lock["cutoff"] < 1
    ):
        raise ValueError("Invalid bundle schema or endpoint")
    for name, digest in lock["files"].items():
        if file_sha256(path / name) != digest:
            raise ValueError(f"Bundle component mismatch: {name}")
    return lock


def score(path, sha, archive, specimens, dest, r_command):
    lock = bundle(path, sha)
    data = pd.read_csv(specimens, dtype=str, keep_default_na=False)
    if (
        list(data.columns) != ASSAY
        or data.empty
        or data.apply(lambda c: c.str.strip().isin(["", "unknown"]).any()).any()
        or set(data.platform) != {lock["platform"]}
        or set(data.accession) != {lock["evaluation_accession"]}
    ):
        raise ValueError("Unexpected unlabeled specimen manifest or assay")
    training = json.loads((path / "training.json").read_text())
    for name in ("donor_id", "sample_id", "cel_sha256"):
        if set(data[name]) & set(training[name]):
            raise ValueError("Training specimen or donor overlap")
    if any(
        data[name].duplicated().any()
        for name in ("sample_id", "specimen_id", "cel_sha256", "member")
    ):
        raise ValueError("Duplicate specimen or technical replicate")
    ref = FrozenQuantile.load(path / "reference.json")
    mapping = pd.read_csv(path / "mapping.csv", keep_default_na=False)
    probes = (path / "probes.txt").read_text().splitlines()
    universe = json.loads((path / "rank_universe.json").read_text())
    weights = json.loads((path / "weights.json").read_text())
    if (
        not isinstance(universe, list)
        or not universe
        or len(set(universe)) != len(universe)
        or weights["features"] != PANEL
        or not set(PANEL).issubset(universe)
        or tuple(training["sample_id"]) != ref.training_ids
    ):
        raise ValueError("Locked rank universe, panel or training reference mismatch")
    result = []
    archive_sha = file_sha256(archive)
    # The original schema-1 public bundle used the protocol constant for its archive.
    if archive_sha != lock.get("evaluation_archive_sha256", GSE41258_ARCHIVE_SHA):
        raise ValueError("GSE41258 archive digest mismatch")
    with (
        new_directory(dest) as out,
        TemporaryDirectory(dir=out) as temp,
        tarfile.open(archive) as tar,
    ):
        cel = Path(temp) / "input.CEL.gz"
        stats = Path(temp) / "pm.bin"
        for row in data.itertuples():
            member = tar.getmember(row.member)
            if not member.isfile():
                raise ValueError("Specimen must identify a regular CEL archive member")
            with tar.extractfile(member) as handle:
                cel.write_bytes(handle.read())
            if file_sha256(cel) != row.cel_sha256:
                raise ValueError("Input CEL hash mismatch")
            subprocess.run(
                [
                    *r_command,
                    str(path / "extract_pm.R"),
                    str(cel),
                    str(path / "design.bin"),
                    str(stats),
                    lock["chip"],
                ],
                check=True,
            )
            pm = np.fromfile(stats, dtype="<f8")
            if len(pm) != len(probes) + 4097 or not np.isfinite(pm).all():
                raise ValueError("Incomplete PM statistics")
            genes = ref.transform(pd.DataFrame({row.sample_id: pm[:-4097]}, index=probes), mapping)
            if not set(universe).issubset(genes.columns):
                raise ValueError("Assay does not cover the complete frozen rank universe")
            x = genes[universe].rank(axis=1, pct=True)[weights["features"]]
            probability = float(linear(x, weights)[0])
            result.append(
                dict(
                    sample_id=row.sample_id,
                    donor_id=row.donor_id,
                    specimen_id=row.specimen_id,
                    cel_sha256=row.cel_sha256,
                    score=probability,
                    decision=probability >= lock["cutoff"],
                )
            )
        pd.DataFrame(result).to_csv(out / "scores.csv", index=False)
        save(
            out / "scores.json",
            dict(
                schema=1,
                endpoint=ENDPOINT,
                classes=lock["classes"],
                bundle_sha256=sha,
                reference_sha256=lock["files"]["reference.json"],
                model_sha256=lock["files"]["weights.json"],
                archive_sha256=archive_sha,
                inputs_sha256=file_sha256(specimens),
                cutoff=lock["cutoff"],
                count=len(result),
                scores_sha256=file_sha256(out / "scores.csv"),
            ),
        )


def evaluate(path, sha, labels, dest):
    record = read_verified(path / "scores.json", sha)
    if (
        record["schema"] != 1
        or record["endpoint"] != ENDPOINT
        or file_sha256(path / "scores.csv") != record["scores_sha256"]
    ):
        raise ValueError("Invalid score manifest")
    frame = pd.read_csv(
        path / "scores.csv", dtype={"sample_id": str, "donor_id": str}, float_precision="round_trip"
    )
    label = pd.read_csv(labels, dtype=str, keep_default_na=False)
    if (
        list(label.columns) != ["sample_id", "donor_id", "endpoint", "tissue"]
        or set(label.endpoint) != {ENDPOINT}
        or set(label.tissue) != set(record["classes"])
        or label.sample_id.duplicated().any()
        or len(frame) != record["count"]
        or frame.sample_id.duplicated().any()
        or set(label.sample_id) != set(frame.sample_id)
    ):
        raise ValueError("Eligibility, labels or endpoint mismatch")
    joined = frame.merge(label, on=["sample_id", "donor_id"], validate="one_to_one")
    if len(joined) != len(frame) or joined.duplicated(["donor_id", "tissue"]).any():
        raise ValueError("Canonical donor or specimen mismatch")
    y = joined.tissue.eq(record["classes"][1]).to_numpy()
    p = joined.score.to_numpy()
    pred = p >= record["cutoff"]
    if not np.array_equal(pred, joined.decision):
        raise ValueError("Changed cutoff decision")
    metrics = binary_metrics(y, pred, p)
    with new_directory(dest) as out:
        save(
            out / "evaluation.json",
            dict(
                endpoint=ENDPOINT,
                score_manifest_sha256=sha,
                labels_sha256=file_sha256(labels),
                sample_count=len(y),
                donors=joined.donor_id.nunique(),
                positive=int(y.sum()),
                negative=int((~y).sum()),
                metrics={k: float(v) for k, v in metrics.items()},
            ),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    for name, fields in [
        ("fit", "cache cdf dest"),
        ("score", "bundle archive specimens dest"),
        ("evaluate", "scores labels dest"),
    ]:
        cmd = sub.add_parser(name)
        for field in fields.split():
            cmd.add_argument(field, type=Path)
        if name != "fit":
            cmd.add_argument("--sha256", required=True)
        if name != "evaluate":
            cmd.add_argument("--r-command", nargs="+", default=["Rscript", "--vanilla"])
    a = parser.parse_args()
    if a.operation == "fit":
        fit(a.cache, a.cdf, a.dest, a.r_command)
    elif a.operation == "score":
        score(a.bundle, a.sha256, a.archive, a.specimens, a.dest, a.r_command)
    else:
        evaluate(a.scores, a.sha256, a.labels, a.dest)


if __name__ == "__main__":
    main()
