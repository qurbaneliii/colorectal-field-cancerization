# Transcriptomic field cancerization in colorectal cancer

> **Status, 1 January 2027: not ready for submission.** Five critical findings are open, including the direction and the
> marker genes of the bowel-position analysis. See the [project state](docs/STATE.md) and the
> [findings register](docs/FINDINGS.md).

> **Current focus.** The [manuscript](manuscript/manuscript.md) now asks how much of the reported field signal in normal
> colorectal mucosa survives when collection method and bowel position are taken into account. No open cohort allows a
> matched cancer-versus-healthy test, so the Task B panel is retired as a predictor and kept as a negative
> benchmark. Mucosa next to the tumor is shifted toward the tumor profile in 22 of 23 patients (GSE97689), but bowel position
> explains part of this and removes the apparent replication in GSE90627. See the
> [Phase IV results](reports/phase_iv/04_EXPERIMENT_RESULTS.md) and
> [decision](reports/phase_iv/05_GO_NO_GO_DECISION.md). The sections below describe the first-stage analysis.

Publication-oriented reanalysis of **GSE44076** with raw Affymetrix CEL
files. **GSE41258** is used only for locked tumor-versus-normal-colon external
validation; it cannot independently validate the healthy-versus-adjacent field-effect
task.

The executed primary route is:

- R 4.5.1 / Bioconductor 3.21 raw-CEL RMA and platform-specific annotation;
- limma inference, including patient-fixed-effect paired contrasts;
- patient/donor-grouped repeated nested cross-validation in Python;
- fold-internal compact-panel selection and group-aware SVM calibration;
- GSE44076-locked rank threshold and patient-clustered cross-platform evaluation;
- 1,000-iteration permutation tests of a fixed-setting Elastic Net and, for Tasks B and C, of the
  [whole nested panel policy](results/nested_permutation/README.md), and grouped bootstrap intervals.

This is a retrospective reanalysis of public cohorts, not a clinical-readiness claim. Three tissue
group means are not interpreted as longitudinal progression.

## Executed result snapshot

- GSE44076: 246 HG-U219 arrays (50 healthy, 98 adjacent, 98 tumor; 98 complete pairs).
- GSE41258: 390 HG-U133A arrays audited; 233 tumor/normal arrays from 190 patients are
  eligible for external validation.
- Raw RMA assertions: 49,386 GSE44076 and 22,283 GSE41258 probe sets.
- High-confidence field signature: **107 genes**; 77 retain composition-adjusted support,
  66 after also adjusting for muscle and nerve markers of sampling depth, and 3 overlap
  the curated immediate-early/stress set.
- First-stage Task B compact panel (retired as a predictor): **CLC, DYNC1H1, FOS, VIP, SNORA12**. Every healthy
  sample is a colonoscopy biopsy and every adjacent sample a surgical margin, so the
  near-perfect internal score (macro-F1 1.000, but 0.850 for the fixed panel after composition and
  demographic adjustment) **cannot be read as evidence of field cancerization**.
  FOS is on the study's own handling-stress list. The stress genes alone reach macro-F1
  0.992, VIP alone 0.977, and bowel-wall depth markers 0.956.
- Exploratory check in GSE161023 right-colon mucosa (106 cancer, 7 cancer-free patients,
  matched collection assumed): the locked Task B panel signal was **not shown**, ROC AUC 0.476
  (0.261-0.709). With seven controls this is inconclusive. See
  [the result](results/gse161023/README.md).
- Task B confounding challenge with the panel fixed after selection on all donors:
  macro-F1 0.977 after fold-local age/sex/location residualization and 0.850 after adding
  two composition PCs. Reselecting the panel in each residualized fold gives 0.843. The
  demographic-only baseline is 0.626.
- Secondary Task C compact panel: **FOXQ1, CEMIP, ETV4**. All three meet the strict
  stability rule; only **CEMIP** and **ETV4** are present on GPL96.
- External Task C primary analysis: 233 canonical patient-tissue arrays from 190
  patients; patient-clustered ROC AUC 0.9829 and macro-F1 0.8282 at the
  GSE44076-locked threshold of 0.41, where specificity is only 0.558 (29/52). The calibration slope
  is 2.62 and the intercept -2.07, so the probabilities did not transfer either. Several single genes
  chosen on GSE44076 reach a similar ROC AUC. The two-gene transport refit is distinct from the
  exact three-gene primary model.
- The [independent audit](reports/independent_audit/01_AUDIT_REPORT.md) lists defects,
  fixes, limitations and the verdict on each claim.

See [the final readiness report](reports/publication_readiness_final.md),
[the manuscript](manuscript/manuscript.md), and
[the artifact manifest](reports/result_artifact_manifest.csv).
The audit trail starts with two records from August 2026, whose counts predate the later fixes:
[objective alignment](reports/objective_alignment_baseline_audit.md) and the
[research traceability matrix](reports/research_objective_traceability.md).
The [raw-CEL reproduction continuation](reports/ai_audit/15_raw_reproduction_continuation.md)
records the historical and current GEO archive identities, fresh runs, and
remaining reproducibility blockers.

## Reproduce

The supported interpreter versions are Python 3.12 and R 4.5.1. Put `Rscript` on
`PATH`, or call the installed executable by its full path.

```powershell
py -3.12 -m venv .venv-publication
.\.venv-publication\Scripts\python -m pip install -r requirements-lock.txt
.\.venv-publication\Scripts\python -m pip install --no-deps -e .

Rscript R/00_install_packages.R
Rscript R/verify_environment.R
.\.venv-publication\Scripts\python scripts/run_data_audit.py
Rscript R/01_extract_and_audit_cel.R
.\.venv-publication\Scripts\python scripts/extract_gse44076_plates.py
Rscript R/02_preprocess_gse44076.R
Rscript R/03_preprocess_gse41258.R
.\.venv-publication\Scripts\python scripts/convert_r_outputs.py
Rscript R/04_differential_expression.R
.\.venv-publication\Scripts\python scripts/run_processed_matrix_pipeline.py
.\.venv-publication\Scripts\python scripts/run_raw_vs_processed_sensitivity.py
.\.venv-publication\Scripts\python scripts/run_covariate_sensitivity.py
Rscript R/06_tissue_composition_sensitivity.R
.\.venv-publication\Scripts\python scripts/run_stress_gene_sensitivity.py
.\.venv-publication\Scripts\python scripts/run_modeling.py --provenance raw_cel_rma
.\.venv-publication\Scripts\python scripts/run_compact_panel_analysis.py --provenance raw_cel_rma
.\.venv-publication\Scripts\python scripts/run_acquisition_proxy_sensitivity.py
Rscript R/05_functional_enrichment.R
.\.venv-publication\Scripts\python scripts/run_task_b_confounding_sensitivity.py
.\.venv-publication\Scripts\python scripts/run_permutation_tests.py --provenance raw_cel_rma
.\.venv-publication\Scripts\python scripts/select_task_c_threshold.py
.\.venv-publication\Scripts\python scripts/run_external_validation.py --provenance raw_cel_rma
.\.venv-publication\Scripts\python scripts/build_publication_tables.py
.\.venv-publication\Scripts\python scripts/build_publication_figures.py
.\.venv-publication\Scripts\python scripts/build_confounding_figures.py
.\.venv-publication\Scripts\python scripts/build_model_cards.py
.\.venv-publication\Scripts\python scripts/build_manuscript_outputs.py
.\.venv-publication\Scripts\python -m pip check
.\.venv-publication\Scripts\ruff check src scripts tests
.\.venv-publication\Scripts\python -m pytest -q
```

`make all` expresses the same full route on systems with GNU Make. `make phase-iv` downloads the
second-stage inputs, checks them against the freeze and reruns that analysis; it needs `pip install -e .[phase-iv]`. `make smoke` runs a
no-data grouped-CV smoke test. `make sensitivity-all` reproduces the explicitly labeled
GEO-deposited-series-matrix sensitivity route.

Stage verified archives in an isolated checkout with
`scripts/stage_geo_inputs.py`. It reuses a checksum-verified cache and defaults
to the historical manifest. The current GEO pins and the explicit opt-in
command are documented in the continuation audit.

The executed QC bundle includes cohort-wide pre/post distributions, RLE, MA, PCA,
sample correlation, hierarchical clustering, objective multimetric exclusion flags,
and `arrayQualityMetrics` HTML reports for both cohorts. GPL96 also has affyPLM NUSE;
no surrogate NUSE is used for the oligo platform.

## Provenance and safeguards

Raw inputs under `data/raw/` are never modified. Their paths, sizes, SHA-256 hashes,
archive-member counts, GEO mappings, and platform checks are recorded under
`data/metadata/`. Raw-CEL and deposited-matrix artifacts use separate filenames and
result namespaces.

Model splits preserve patient and donor groups. Nested CV fits variance filtering,
univariate selection, scaling, tuning, calibration and panel ranking within training
partitions. RMA was fit on the entire cohort before those splits. The historical
Task C threshold uses grouped development scores conditional on a panel and
hyperparameters selected on all development samples. The external scores and
threshold were frozen for evaluation.

The locked environments are `requirements-lock.txt` and `renv.lock`. CI runs lint,
no-data tests, and a synthetic grouped-CV smoke test. The manual full-data workflow
supports a self-hosted runner with local inputs or `github-hosted` with the
`current-geo` pins. Hosted runs retain the input hashes, stage logs, generated
publication outputs and their checksums. The optional `analysis_sha` input replays
an exact prior commit with matching pins and dependency locks.

The [independent scientific audit](reports/ai_audit/FINAL_EXECUTIVE_RESEARCH_REPORT.md)
documents sampling-protocol confounding, validation estimands and real-data
sensitivities. Run `python scripts/verify_external_results.py` to reconcile the
active external reports with saved predictions.
[Final acceptance code review](reports/ai_audit/16_final_acceptance_review.md)

## Data availability

The raw and deposited expression inputs are public through NCBI GEO (GSE44076,
GSE41258 and, for one exploratory check, GSE161023). Large raw/intermediate matrices and fitted models are intentionally ignored by
Git; the checksum manifest and generation commands make their provenance auditable.

### Superseded results

The audit corrected some first-stage results in place. [The register](results/superseded/README.md) lists every changed
file with its original hash and the reason, and keeps exact copies of the originals that later runs depend on.

### December 2026 reproducibility study (supporting evidence)

See the [study evidence index](reports/study_release/README.md) for the separated
historical replay, single-array development and locked scoring commands. Its
[study record](manuscript/study-2026-12/manuscript.md) reports the retrospective preprocessing
benchmark. The [current manuscript](manuscript/manuscript.md) uses its main results.

### Task B prediction forensics (supporting evidence)

A separate follow-up reproduced exact archived AUC and average precision, tested
fold-local raw-CEL preprocessing and cross-fitted calibration, and re-evaluated
the previously exposed GSE4107 sensitivity. Diagnosis and collection method were
completely aliased in GSE44076. All 22 GSE4107 probabilities fell below the fixed
0.50 cutoff. A second audit rebuilt the results from raw CEL files, corrected the
positive class used for threshold metrics, and found array plates balanced by class.
Overfitting and normalisation do not explain the perfect score. Disease and
collection effects remain inseparable.
[Final report, version 2](reports/task_b_forensics/FINAL_RESEARCH_V2_REPORT.md) ·
[Study record](manuscript/task-b-forensics.md) ·
[Runbook](reports/task_b_forensics/RUNBOOK.md)

### Software license

The project's original analysis software is available under the MIT license.
GEO records, third-party packages, probe annotations and external reference
materials remain governed by their source terms. The MIT license does not cover them:

- `config/msigdb_hallmark_v7.5.1.csv` comes from MSigDB 7.5.1 (CC BY 4.0).
- `results/IKUTA-DEG-03/` holds fold changes and donor counts taken from the supplement of
  [Ikuta et al. 2024](https://doi.org/10.1186/s12943-024-02159-9). Europe PMC lists that article as CC BY-NC-ND.
 [MIT license](LICENSE) ·
[GEO data disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)
