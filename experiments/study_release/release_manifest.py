"""Create or check an exact-byte allowlist for the measured study deliverables."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "manuscript/study-2026-12"
RESULTS = ROOT / "results"


def hash_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def revision():
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def stored():
    dev = RESULTS / "DEV-PM-01/execution.json"
    score = RESULTS / "TRANSPORT-PM-01/scores.json"
    fitted = RESULTS / "TRANSPORT-PM-01/bundle.json"
    replay = RESULTS / "VERIFY-PM-01/replay.json"
    sample_plan = ROOT / "reports/study_release/SAP.md"
    execution = json.loads(dev.read_text())
    files = []
    for path in sorted(DOCS.rglob("*")):
        if not path.is_file():
            continue
        evidence = path.parent.name == "evidence"
        sources = [replay, score] if evidence else [dev, replay, sample_plan]
        if evidence:
            sources += [RESULTS / "phase_iii/frozen_preprocessing/publication_manifest.json"]
        files.append(
            (
                path,
                "draft publication",
                execution["analysis_commit"],
                "experiments/study_release/publication.py"
                if evidence
                else "study authorship draft",
                sources,
            )
        )
    for scope, run, inputs, producer in [
        (
            "DEV-PM-01",
            execution["analysis_commit"],
            [dev, sample_plan],
            "experiments/development_pm/run.py",
        ),
        (
            "TRANSPORT-PM-01",
            json.loads(fitted.read_text())["revision"],
            [score, fitted],
            "experiments/development_pm/transport.py",
        ),
        (
            "VERIFY-PM-01",
            execution["analysis_commit"],
            [dev, replay, score],
            "experiments/study_release/verify_study.py",
        ),
    ]:
        for path in sorted((RESULTS / scope).iterdir()):
            driver = (
                "experiments/study_release/task_b_subsets.py"
                if path.name == "task_b_subsets.csv"
                else producer
            )
            files.append(
                (
                    path,
                    "measured evidence" if path.name != "bundle.json" else "bundle inventory",
                    run,
                    driver,
                    inputs,
                )
            )
    biology = RESULTS / "tables/supplementary_full_raw_cel_de_results.csv"
    source_manifest = ROOT / "reports/result_artifact_manifest.csv"
    files.append(
        (
            biology,
            "archived gene effect evidence",
            None,
            "R/04_differential_expression.R",
            [source_manifest],
        )
    )
    for ext in ("png", "pdf"):
        figure = RESULTS / f"figures/paired_tumor_vs_adjacent_volcano.{ext}"
        files.append(
            (
                figure,
                "archived publication figure",
                None,
                "scripts/build_publication_figures.py",
                [biology, source_manifest],
            )
        )
    pairing = RESULTS / "PAIR-PM-01/execution.json"
    paired_revision = json.loads(pairing.read_text())["revision"]
    for path in (pairing, pairing.with_name("paired_development.csv")):
        files.append(
            (
                path,
                "measured evidence",
                paired_revision,
                "experiments/study_release/paired_development.py",
                [replay, pairing],
            )
        )
    return [
        dict(
            path=path.relative_to(ROOT).as_posix(),
            bytes=path.stat().st_size,
            sha256=hash_file(path),
            role=role,
            analysis_commit=analysis,
            producer=producer,
            format=path.suffix.lstrip("."),
            input_sha256={p.relative_to(ROOT).as_posix(): hash_file(p) for p in inputs},
            status="VERIFIED",
        )
        for path, role, analysis, producer, inputs in files
    ]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("manifest", type=Path)
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    files = stored()
    if args.verify:
        actual = json.loads(args.manifest.read_text())
        if actual["schema"] != 1 or actual["artifacts"] != files:
            raise ValueError("Release manifest and tracked deliverable bytes disagree")
    else:
        with args.manifest.open("x") as output:
            json.dump(
                dict(
                    schema=1,
                    inventory_commit=revision(),
                    workflow_commit=None,
                    inventoried_utc=datetime.now(timezone.utc).isoformat(),
                    hash_policy="exact bytes SHA-256",
                    artifacts=files,
                ),
                output,
                indent=2,
            )
            output.write("\n")
    print(f"Verified {len(files)} release deliverables")


if __name__ == "__main__":
    main()
