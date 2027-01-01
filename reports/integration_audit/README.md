# Integration audit, 30 December 2026

This report covers every branch and pull request, compares the two unmerged study lines, and records what was
fixed before they were joined. Findings A01 to A19 are described in the
[independent audit](../independent_audit/01_AUDIT_REPORT.md).

> **Update, 31 December 2026.** The text below describes 30 December 2026, before the merge. Since then:
>
> - `main` contains all of this work: PR 15 (merge `cbcc2d4`), PR 17 (`b307c4f`) and PR 18 (`d167db8`). Every finding marked
>   "Fixed" is now fixed on `main`. PRs 11, 12 and 16 are merged. PR 13 was closed because its commits arrived through PR 15.
> - I08: the owner decided to keep the values, with a [licence notice](../../results/IKUTA-DEG-03/LICENSE_NOTICE.md).
> - I10: `provenance.py` is now in both source lists. New runs record it. The published model cards keep the lists they were
>   made with.
> - I11: still open. The hosted workflow does not build the CEL cache that this experiment reads. The manuscript uses no
>   number from it.
> - The raw-CEL pipeline ran on `main` at `b307c4f` with all 28 `full_data` tests
>   ([run 52749429563](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/52749429563)): 21 stages and
>   204 tests passed.
> - It ran again on the consistency fixes at `80517ba` on 31 December 2026
>   ([run 53051776451](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/53051776451)): 209 tests
>   passed, including 29 `full_data` tests, and the results were unchanged. A first attempt (run 53041810149) failed one
>   test that compared archived predictions with a rebuilt table. The test was corrected at the same numerical limit.

## 1. Inventory and decisions

"Behind" means commits that `main` at `876f52c` did not contain.

| Item | State | Head | Behind | Decision | Reason |
|---|---|---|---:|---|---|
| PR 1 to 4, 8, 9, 10 | Merged | - | 0 | None needed | Fully in `main` |
| PR 14, statsmodels pin | Merged | `192834d` | 1 | MERGE | Dependency fix. No stored result changed |
| PR 12, independent audit | Open | `d384629` | 21 | FIX THEN MERGE | Corrects real errors, but overwrote files that line A had sealed |
| PR 13, Phase IV | Open, on PR 12 | `590adf1` | 25 | FIX THEN MERGE | Frozen analysis reproduced. Changes the manuscript thesis |
| PR 11, single-array study | Draft | `61262fb` | 46 | FIX THEN MERGE | Sound evidence. Its manuscript competes with the main one |
| `study/task-b-forensics` | No PR | `92244ff` | 60 | SUPERSEDED | Contained in the next branch |
| `claude/clever-babbage-avfwiu` | No PR | `b55d060` | 79 | FIX THEN MERGE | Contains PR 11 and the forensics work |
| `codex/phase-ii-external-validation` | No PR | `b001260` | 4 | SUPERSEDED | All four patches reached `main` through PR 8 |

Merge order: PR 14 first, then one integration pull request that contains 12, 13 and
`claude/clever-babbage-avfwiu` as merge commits. Merging PR 12 or 11 alone would leave `main` with a broken
hash record or two manuscripts.

Issues 5 (historical TAR files), 6 (JGAD000785 access) and 7 (single-array preprocessing) stay open.

## 2. Line A against line B

Line A is PR 11, `study/task-b-forensics` and `claude/clever-babbage-avfwiu`. Line B is PR 12 and PR 13.

**The two lines agree on the main point:** disease and collection method cannot be separated in GSE44076.
They also share the same nested predictions, byte for byte.

| Analysis | Line A | Line B | Used in the merged study |
|---|---|---|---|
| Task B threshold metrics | Restated beside the old table | Code fixed, tables regenerated | **B.** Values are identical; one corrected table is clearer |
| Tier 1 field genes | 101 | 107 | **B.** A name mismatch had dropped six genes. None was lost |
| Task B after composition adjustment | AUC 0.887, genes reselected in each fold, arrays normalized in the fold | AUC 0.939 with a fixed panel; macro-F1 0.843 when reselected | **Both, labelled.** They answer different questions. 0.939 is optimistic because the panel saw all donors |
| Normalization leakage | Fold-local normalization, AUC 1.000 | Stated as a limitation | **A.** It closes the open question |
| Random five-gene panels, median AUC | 0.81 | 0.84 | **B** in the text. Different model and gene pool, same conclusion |
| GSE90627, near against far | FOS higher near the tumor (Holm P = 0.016) | Tumor-direction shift, gone after adjusting for bowel position | **B.** Line A did not adjust for position |
| Matched collection | Published Ikuta lists: 69% same direction, 65% expected, P = 0.056 | GSE161023: AUC 0.476 (0.261-0.709), 7 controls | **Both.** Each is inconclusive |
| Task C in GSE41258 at 0.41 | Specificity 0.885, single-array, L2 model | Specificity 0.558, joint RMA, Elastic Net | **0.558 stays primary** because it was locked first. 0.885 is a later sensitivity |
| Task C, new cohort | - | GSE106582: AUC 0.983, specificity 0.957 | **B** |
| Manuscript | Two separate documents | Rewritten main manuscript | **B**, with the results of line A added |

## 3. Findings

"Fixed" means fixed on the integration branch. `main` still has the defect until that branch is merged.

| ID | Severity | Location | Finding | Status |
|---|---|---|---|---|
| A03 | High | `src/modeling/evaluation.py:59` (main) | Task B sensitivity and related metrics described healthy tissue as the positive class | Fixed, tested |
| A19 | High | `scripts/run_processed_matrix_pipeline.py` (main) | Retired gene names dropped 2,611 genes before tiering | Fixed, tested |
| A01, A02 | High | `scripts/build_manuscript_outputs.py` (main) | Stress-gene overlap not disclosed; later rules called prespecified | Fixed |
| I01 | High | `results/TASK-B-RECHECK-03`, `TASK-B-GAP-03`, `IKUTA-DEG-03` | Line B replaced seven files whose hashes line A had sealed | Fixed: exact originals kept, [register](../../results/superseded/README.md), tested |
| I02 | High | `reports/task_b_confounding_sensitivity.md` | Git joined line A's warning about the old positive class to line B's corrected table without a conflict | Fixed, tested |
| I03 | High | `manuscript/` | Three documents with different titles and gene counts | Fixed: one manuscript and an [index](../../manuscript/README.md), tested |
| I04 | Medium | `config/raw_stages.txt`, `scripts/execute_pinned_run.sh` | The shared stage list lacked `acquisition`, and replays of old commits would have failed on it | Fixed, tested |
| I05 | Medium | `.gitignore` | The manuscript could not be rebuilt from a clean clone because one table was ignored | Fixed: a test rebuilds it and compares every byte |
| I06 | Medium | `requirements-lock.txt` | statsmodels 0.14.4 could not be imported with SciPy 1.17.1 | Merged in PR 14 |
| A04 to A12 | Medium | See the independent audit | Overwritten input pins, stale data, silent figure errors, missing baselines and others | Fixed, tested where code changed |
| I07 | Medium | `manuscript/task-b-forensics.md` | The FOS gradient is not adjusted for bowel position | Record kept unchanged, marked as not current, and not used |
| I08 | Medium | `results/IKUTA-DEG-03/` | Values come from an article listed as CC BY-NC-ND, and the repository did not say so | Disclosed. Owner to decide whether to keep them |
| I09 | Medium | `manuscript/manuscript.md` | No ethics statement | Open, owner. Nothing was invented |
| I10 | Low | `scripts/run_compact_panel_analysis.py:42`, `scripts/run_external_validation.py:34` | `src/data/provenance.py` is missing from the recorded source lists (PR 3 review) | Open. Fix with the next full run, because it changes recorded hashes |
| I11 | Low | `results/TASK-B-GAP-03` | One random-panel pool excluded 101 genes, not 107 | Open. Rerun NOT RUN; it needs the raw CEL cache |
| I12 | Low | `reports/study_release/release-manifest.json` | Its hash of the artifact manifest describes its own commit, not this one | Left as a historical record |

No donor overlap, outcome leakage or tuning on external data was found in either line.

## 4. What was recomputed

| Check | Result |
|---|---|
| Headline metrics of both lines from saved predictions, with separate code | All match |
| Phase IV frozen analysis and post hoc checks, from fresh GEO downloads | All 16 inputs match the freeze. Output is byte-identical |
| GSE161023, from fresh GEO downloads | Output is byte-identical |
| Ikuta table, with 107 genes in place of 101 | Same conclusion: no Tier 1 gene is listed |
| Manuscript and generated reports, from stored tables | Byte-identical, now a test |
| Sealed and frozen files of `main`, line A and line B in the merged tree | Unchanged |
| Raw-CEL pipeline and the 28 `full_data` tests, locally | NOT RUN. They need the CEL archives |

## 5. Metrics before and after

Before is `main` at `876f52c`. No model, threshold or prediction changed.

| Metric | Before | After |
|---|---|---|
| Task B nested panel, AUC / macro-F1 | 1.000 / 1.000 | Same |
| Task B, composition and demographics removed, sensitivity / specificity | 0.920 / 0.827 | 0.827 / 0.920 |
| Same model, average precision | 0.876 | 0.968 (positive class changed, model did not) |
| Tier 1 genes / kept after composition adjustment | 101 / 74 | 107 / 77 |
| Task C in GSE41258, AUC / sensitivity / specificity | 0.983 / 1.000 / 0.558 | Same |
| Stress genes alone, Task B macro-F1 | Not in the manuscript | 0.992 |
| Task B with fold-local normalization, AUC | Not available | 1.000 |
| Task B panel in GSE161023, AUC | Not available | 0.476 (0.261-0.709) |
| Near against far mucosa in GSE97689 | Not available | +0.033, Holm P < 0.001; +0.023 (0.007-0.038) with position held constant |
| Same score in GSE90627 | Not available | +0.035; -0.022 (-0.056-0.013) with position held constant |

[Full table](../independent_audit/03_METRICS_BEFORE_AFTER.md)

## 6. Remaining limits

- No open cohort compares active cancer with healthy donors under the same recorded collection method.
- The gradient in GSE97689 is one cohort without a recorded collection method or bowel segment. The position check was added after the result was known.
- GSE41258 had been seen before its final rules were set.
- The historical GSE44076 and GSE41258 archives are still missing (issue 5).

The [independent audit](../independent_audit/04_UNRESOLVED_LIMITATIONS.md) lists the others. Its item L05 is now
partly answered: fold-local, single-array preprocessing was tested for the whole selection procedure in GSE44076.
