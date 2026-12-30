# Baseline execution at `876f52c`

The unmodified code was run from raw CEL files in a separate worktree on 2026-12-29.
Stage results are in `evidence/stage_status.csv`.

| Check | Result |
|---|---|
| Lint, 42 data-independent tests, smoke test | PASS |
| `scripts/verify_external_results.py` | PASS, threshold 0.41 |
| `experiments/frozen_reference/verify_results.py` | PASS, 744 metrics |
| GEO inputs | 246 and 390 CEL files match the current-GEO pins. The two TAR files do **not** match the historical hashes (issue 5) |
| Full pipeline, 20 stages including RMA, arrayQualityMetrics, NUSE, nested CV and 1,000 permutations | All PASS |
| Full test suite with data | 70 passed |
| `scripts/verify_phase_ii.py` | **NOT RUN**. It needs a hosted-run bundle that is not in the repository |
| Docker image, `renv::restore()`, `make verify-env` | **NOT RUN**. R was installed from conda-forge and source packages instead |
| Phase II and Phase III experiments | **NOT RUN** again. Only the saved Phase III metrics were replayed |
| `make sensitivity-all` (models on the deposited matrix) | **NOT RUN**. The deposited matrix was used for differential expression only |

## Agreement with the committed results

106 tables matched within 1e-6. All nested cross-validation predictions matched the project's own hosted run.
The other five files differ for these reasons:

| File | Difference |
|---|---|
| Two probe-mapping tables, `final_expression_trajectory_genes.csv` | Row order only |
| `final_field_cancerization_candidates.csv` | Committed file is older than the code and lacks two columns |
| `data_manifest.csv` | Overwritten by the audit stage. This is finding A04 |

## Environment differences

R 4.5.1 and all 220 locked packages were present, but 54 had another version than `renv.lock`. The main
analysis packages (oligo, affy, affyPLM, limma, clusterProfiler, ReactomePA, MCPcounter, arrayQualityMetrics) had
the locked versions. BiocParallel was 1.42.2 instead of 1.42.1. Python packages came from `requirements-lock.txt`.
Fonts differ, so regenerated figures are not pixel-identical to the old ones.
