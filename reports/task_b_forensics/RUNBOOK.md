# Exact continuation and reproduction

Run from the repository root with Python 3.12 and `requirements-lock.txt`. Establish the existing verified PM cache with the [raw-CEL runbook](../study_release/RUNBOOK.md). The follow-up used the `/tmp/crc-pm-current` index. Its digest is recorded in the cross-fitted and handling manifests. The underlying current-GEO archive is separately pinned.

## Hosted archived prediction audit

```bash
gh workflow run full-data.yml --ref study/task-b-forensics -f runner=task-b-forensics
```

Run [47684532259](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/47684532259) produced the verified prediction-level [artifact 16002900410](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/47684532259/artifacts/16002900410), zip SHA-256 `4ee334212db9a93cf0cb38e4cdec66d79b6ca7749192fd8db24e30dcab77d7cf`. It contains donor means, fold predictions, metrics and calibration bins for both pinned input archives. The repository retains aggregate replay evidence. Download through the authorized GitHub run UI if the local signed storage redirect is unavailable.

## Local measured corrections

Use new output directories and use the input digests recorded in each experiment. Public GEO matrix and annotation accessions are shown in the source names. GPL17077 uses the full GEO platform SOFT table rather than the unavailable annotation FTP export.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR=/tmp/task-b-matplotlib
mkdir -p "$MPLCONFIGDIR"
python experiments/task_b_forensics/design.py /tmp/design
python experiments/task_b_forensics/crossfit.py /tmp/crc-pm-current /tmp/crossfit
python experiments/task_b_forensics/robustness.py /tmp/crc-pm-current /tmp/robustness
python experiments/task_b_forensics/triangulate.py handling \
  /tmp/task-b-forensic-inputs/GSE37175_series_matrix.txt.gz \
  /tmp/task-b-forensic-inputs/GPL6947.annot.gz /tmp/handling --cache /tmp/crc-pm-current
python experiments/task_b_forensics/triangulate.py spatial \
  /tmp/task-b-forensic-inputs/GSE90627_series_matrix.txt.gz \
  /tmp/task-b-forensic-inputs/GPL17077.soft.txt /tmp/spatial
python scripts/run_task_b_transfer_sensitivity.py \
  --primary-matrix /tmp/crc-inputs/GSE44076_series_matrix.txt.gz \
  --external-matrix /tmp/task-b-forensic-inputs/GSE4107_series_matrix.txt.gz \
  --external-annotation /tmp/task-b-forensic-inputs/GPL570.annot.gz \
  --external-geo-text /tmp/task-b-forensic-inputs/GSE4107_samples.txt --retain-scores \
  --output /tmp/gse4107-audit
python experiments/task_b_forensics/score_shift.py /tmp/gse4107-audit /tmp/score-shift
python experiments/task_b_forensics/figures.py /tmp/verified-task-b-figures
python -m pytest -q -m 'not full_data'
```

## Second audit, 29 December 2026

The feature cache needs R 4.5.1 with affyio 1.78.0 and preprocessCore 1.70.0 (built with
`--disable-threading`) from Bioconductor 3.21, and the SQLite file inside `pd.hg.u219_3.12.0.tar.gz`. A correct
cache has `index.json` digest `a734fa0a…`. Building it took two minutes with four parallel `--sample` calls.

```bash
python experiments/development_pm/prepare.py GSE44076_RAW.tar pd.hg.u219.sqlite /tmp/pm
python experiments/task_b_forensics/recheck.py /tmp/recheck
python experiments/task_b_forensics/recover_hosted.py 16000344000.zip 16000094749.zip --out /tmp/archive
python experiments/task_b_forensics/preserve_metrics.py 16000344000.zip 16000094749.zip --out /tmp/metrics
python experiments/task_b_forensics/cel_headers.py GSE44076_RAW.tar /tmp/headers
python experiments/task_b_forensics/overfit_routes.py /tmp/pm /tmp/gap
python experiments/task_b_forensics/ikuta_public_tables.py 12943_2024_2159_MOESM7_ESM.xlsx /tmp/ikuta
python -m pytest -q tests/test_prediction_integrity.py
```

The two bundles can be downloaded until 5 January 2027. After that the preserved files remain in
`results/TASK-B-ARCHIVE-03` and `results/HOSTED-METRICS-03`. The workbook is in EMBL-EBI BioStudies record S-EPMC11546198. Reading it needs
`openpyxl` (3.1 was used), which is not in the lock file. Each script rejects an
input whose digest differs from the pinned one.

The figure generator checks stored run digests and reads the tracked experimental evidence. Replace mounted input paths with local verified copies. The tree at `61262fb` holds the preceding MIT-licensed integration evidence. The follow-up draft is stacked on it and contains no modifications to the original scientific snapshots.
