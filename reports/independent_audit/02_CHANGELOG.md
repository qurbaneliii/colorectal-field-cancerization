# Changelog

Branch `claude/keen-mendel-yxmzt4`, based on main `876f52c`. One commit per fix, except where noted.
Every code fix has a regression test in `tests/test_audit_regressions.py` or
`tests/test_artifact_manifest.py`. The study hierarchy, endpoints, primary model, panel rule and
threshold rule are unchanged, and nothing was tuned on GSE41258.

The commits follow severity only roughly. A02 and the text half of A01 came after some Medium fixes
because the new wording needed numbers from the new analyses.

| Finding | Severity | What changed |
|---|---|---|
| A01 | High | New stage `make acquisition` compares the panel with stress genes, depth markers, single genes and random panels. Manuscript, README and model card disclose the overlap |
| A02 | High | "Prespecified" removed for rules set after external results existed. Methods and Limitations state the order of events |
| A03 | High | Case class declared explicitly and saved as `positive_class` |
| A19 | High | Both expression routes use one gene annotation, so 2,611 genes are no longer dropped before tiering |
| A04 | Medium | Observed input hashes go to `data_manifest_observed.csv`. Pins are never overwritten |
| A05 | Medium | Newer R output replaces an older parquet |
| A06 | Medium | Adjusted scores are labelled as conditional on an all-donor panel. 0.843 is reported |
| A07 | Medium | New table of exact intervals for per-class recall |
| A08 | Medium | Tier 1 genes re-tested with muscle, nerve and stress scores |
| A09 | Medium | Single-gene baselines for Task B and Task C |
| A10 | Medium | Task B model card and report state the alias |
| A11 | Medium | Manifest covers exactly the committed files and a CI test checks it. The hosted workflow has its own run inventory and a stage for the new analysis |
| A12 | Medium | A failed figure write is an error |
| A13 | Low | Counts in the manuscript are read from tables |
| A14 | Low | Pathway overlap uses twenty terms, as described |
| A15 | Low | Array plate read from CEL headers, tabulated and tested |
| A16 | Low | Supplement lists only committed files |
| A18 | Low | Broad exception, dead function and private path removed |
| A17 | Low | **Closed without a change.** The owner decided to keep both arrays excluded (see 04) |

## Added after the audit

At the owner's request, an exploratory check of the locked Task B panel in GSE161023 was added, following
the owner's written plan. It fits nothing, and it does not change the study hierarchy, endpoints, models or
threshold. See `results/gse161023/README.md`.

## A19, found while fixing

*Severity High, CONFIRMED.* `scripts/run_processed_matrix_pipeline.py` aggregated the deposited matrix with
GEO's platform table, which uses retired symbols such as CYR61. `scripts/run_covariate_sensitivity.py:241-242`
then joined it to raw-CEL results that use current symbols such as CCN1. The join kept 15,879 of 18,490
genes and gave no message. Genes that were dropped could not enter any evidence tier. The tier rule itself did not
change.

## Files left as they were

`data/raw/`, `data/metadata/data_manifest.csv`, `results/ai_audit/`, `results/phase_ii/`, `results/phase_iii/`
and the earlier audit reports were not edited. Some of them still quote the old numbers, because they
record what was found at the time.
