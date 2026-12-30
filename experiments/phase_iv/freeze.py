"""Record hashes of the protocol, code, metadata and inputs before any outcome is scored.

Usage: python experiments/phase_iv/freeze.py CACHE_DIR
Refuses to replace an existing freeze.
"""
import json
import sys
from datetime import UTC, datetime
from pathlib import Path

from run_analysis import OUTPUT, ROOT, sha256

REPOSITORY_FILES = [
    "reports/phase_iv/03_ANALYSIS_PROTOCOL.md",
    "reports/phase_iv/dataset_registry.csv",
    "experiments/phase_iv/core.py",
    "experiments/phase_iv/run_analysis.py",
    "experiments/phase_iv/build_manifest.py",
    "experiments/phase_iv/config.yaml",
    "data/metadata/phase_iv_sample_manifest.csv",
    "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv",
    "config/msigdb_hallmark_v7.5.1.csv",
    "config/immediate_early_stress_genes.tsv",
    "config/sampling_depth_genes.tsv",
    "results/tables/final_high_confidence_field_signature.csv",
    "results/tables/supplementary_full_raw_cel_de_results.csv",
    "results/tables/supplementary_sample_metadata.csv",
]
INPUT_FILES = [
    "GSE315715_RAW.tar", "GSE76987_RightColonProcessed.xlsx", "GSE76987_LeftColonProcessed.xlsx",
    "GSE97689_series_matrix.txt.gz", "GSE90627_series_matrix.txt.gz",
    "GSE23194_series_matrix.txt.gz", "GSE23011_series_matrix.txt.gz",
    "GSE20916_series_matrix.txt.gz", "GSE106582_series_matrix.txt.gz",
    "GSE44076_series_matrix.txt.gz", "GPL6244.annot.gz", "GPL570.annot.gz", "GPL6883.annot.gz",
    "GPL10558.annot.gz", "GPL17077.txt", "Homo_sapiens.gene_info.gz",
]


def main(cache: Path) -> None:
    target = OUTPUT / "FREEZE.json"
    if target.exists():
        sys.exit(f"{target} exists. A freeze is never replaced.")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    record = {
        "frozen_at_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "statement": "Recorded before any expression value of a Phase IV cohort was compared "
                     "between groups. Only headers, row IDs and a noise dry run were used.",
        "repository_files": {name: sha256(ROOT / name) for name in REPOSITORY_FILES},
        "input_files": {name: sha256(cache / name) for name in INPUT_FILES},
    }
    target.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(f"Frozen {len(REPOSITORY_FILES)} repository files and {len(INPUT_FILES)} inputs")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]))
