# Research state and resume checkpoint

29 December 2026. Branch `claude/clever-babbage-avfwiu`, built on `study/task-b-forensics` (`92244ff`), which is
stacked on [PR #11](https://github.com/qurbaneliii/colorectal-field-cancerization/pull/11) (`61262fb`) and `main`
(`876f52c`). Neither `main` nor PR #11 was changed, and no pull request was opened.

## Recovered state

The 6 December study had already replayed the hosted predictions, shown the collection alias, and run the
nested calibration, handling, spatial and robustness experiments. Five files named in the current request
did not exist in any branch: `PREPROCESSING_COMPARISON.md`, `IKUTA_ACCESS_AND_FEASIBILITY.md`,
`FINAL_RESEARCH_V2_REPORT.md`, `LOCKED_EXTERNAL_EVALUATION_PLAN.md` and `AGENTS.md`. The first three were
created. The fourth is covered by the earlier
[analysis plan](../phase_iii/independent_validation/04_PRESPECIFIED_ANALYSIS_PLAN.md) and was not duplicated.

## Done on 29 December

| Work | Output |
|---|---|
| Independent recalculation, and the class-convention error found and fixed | `results/TASK-B-RECHECK-03`, `src/modeling/evaluation.py` |
| Expiring predictions preserved | `results/TASK-B-ARCHIVE-03` |
| All 22 hosted metric files preserved whole; Task A and C metrics recalculated, 2,046 comparisons without a failure; patients disjoint in all 45 folds | `results/HOSTED-METRICS-03` |
| Plates and scan dates read from CEL headers | `results/CEL-HEADER-03` |
| Overfitting, plate transfer, normalisation and random panels | `results/TASK-B-GAP-03` |
| Public Ikuta tables: donors and gene directions | `results/IKUTA-DEG-03` |
| NEST-CAL-B-02, DEV-PM-01 and ROBUST-B-02 rebuilt from raw CEL files | 8, 4 and 4 tables, all byte-identical |

## Failed or abandoned attempts

- The Ikuta supplement could not be fetched from PMC (browser check), Europe PMC (transfer cut off) or the
  publisher (HTTP 503). EMBL-EBI BioStudies served it.
- The first robustness rerun hit a 100-second limit and wrote nothing. The second finished and matched.
- The first run of `overfit_routes.py` stopped on an internal check that demanded bit-identical floats. The
  check now allows 1e-12. The planned 1e-6 gate was not changed.
- Regenerated figures match in data but not in pixels, because a different font is installed.
- The first Task A and C recalculation missed the 1e-9 tolerance in 56 of 2,046 comparisons, by at most
  4e-9. The project rescales each row of probabilities to sum to one, and the first version did not. With the
  same definition all differences are below 1e-14. The tolerance was not changed.
- 1,568 Git blobs were searched for the older figure source without success.

## Not done

| Item | Why |
|---|---|
| Joint RMA rerun and 28 `full_data` tests | Need the complete R pipeline and the 1.4 GB GSE41258 archive |
| SCAN.UPC comparison | Would not change identifiability. Low priority |
| Extraction and labelling batch | Not recorded in public files. Ask the GSE44076 authors |
| Any test with matched collection | Controlled access |

## Blockers

1. JGAD000785 needs an eligible principal investigator, ethics approval or waiver, institutional authorisation
   and Type I storage. NBDC resumes work on 4 January 2027.
2. The hosted artifacts 16000344000 and 16000094749 expire on 5 January 2027. Everything in them that was not in
   Git is now preserved except two test logs, a timing table and an input list. This no longer blocks anything.

## Resume

```bash
git fetch origin claude/clever-babbage-avfwiu
```

```bash
git switch claude/clever-babbage-avfwiu
```

```bash
python -m pytest -q -m 'not full_data'
```

Then choose: decide the primary biopsy site for a future JGAD000785 application, or write to the GSE44076
authors about extraction batches and handling times. Commands for every experiment are in the
[runbook](RUNBOOK.md).
