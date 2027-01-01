# Findings register

Opened on 1 January 2027. One row per finding; no row is ever removed.

- **Evidence:** VERIFIED (recalculated or read here), INFERRED, or NOT RUN.
- **Status:** OPEN, FIXED, DISCLOSED (in the manuscript as a limit), or REJECTED (shown to be wrong).
- `python scripts/reproduce_findings.py` recalculates the numbers for F1-F4 and F6 into
  [`results/audit_2027`](../results/audit_2027). It checks stated numbers and adds no analysis.

F1-F5 must be closed before the study can be called ready for submission.

## Critical

| ID | Finding | Evidence | Status | Resolved in |
|---|---|---|---|---|
| F1 | **Anatomy direction.** In polyp-free people the tumor-direction score is lower in the left than in the right colon (-0.019, -0.029 to -0.010; 10 of 10 people, GSE76987). The position model assumes that a more distal site raises the score | VERIFIED. Right versus left is not sigmoid versus rectum, so the comparison with the near-far shift is indirect | OPEN | Phase 4A |
| F2 | **Marker validity.** The genes used to measure bowel position may not measure it near a tumor | See the details below | OPEN | Phase 1, then 4A |
| F3 | **Influence.** The position-adjusted shift in GSE97689 depends on one patient | VERIFIED. All 23 patients: +0.023 (0.007 to 0.038), slope P = 0.078. Without PX3: +0.014 (-0.004 to 0.032), slope P = 0.018. In GSE90627 three of 32 patients hold 38% of the leverage | OPEN | Phase 4C |
| F4 | **Omitted counter-evidence.** An independent delay signature from GSE37175 gives ROC-AUC 0.630 in Task B, far below the stress genes, and the manuscript does not report it. Tier 1 reaches 0.817 and 0.804 with unmatched collection but also 0.825 in the matched adenoma comparison | VERIFIED. The data support "not separable from collection", not "explained by collection" | OPEN | Phase 4B, 6 |
| F5 | **Missing literature.** Dampier et al. 2020 (doi 10.14309/ctg.0000000000000210) and Soneson et al. 2014 (doi 10.1371/journal.pone.0100335) are not cited | VERIFIED. Both records were read in Europe PMC. Dampier pools 462 healthy and 61 tumor-adjacent samples and reports an intermediate state, so it bears directly on novelty | OPEN | Phase 2, 6 |

### F2 in detail

| Point | Evidence |
|---|---|
| HOXD10 is higher near the tumor: +1.85 log2 in GSE97689 (22 of 23 patients), +4.13 in GSE90627 (31 of 32) | VERIFIED |
| PRAC1 does not change: +0.02 and +0.01 | VERIFIED |
| HOXB13, HOXD8 and PRAC1 are lower in tumor than in adjacent mucosa (-1.07, -0.92, -1.62 log2, GSE44076), so a tumor can move the markers itself | VERIFIED |
| In healthy biopsies HOXD9, HOXD10 and HOXD11 are higher in sigmoid than in rectum (Knight et al. 2016, PMC5111881) | VERIFIED from the abstract |
| HOXD12 behaves the same way, and the differences are 5 to 6 fold (Table 3 of that article) | NOT RUN. The site blocks automated reading and the article is not open access |
| The near and far labels and the probe mapping are correct | NOT RUN. First task of Phase 1 |

## Major

| ID | Finding | Evidence | Status | Resolved in |
|---|---|---|---|---|
| F6 | **Classifier P value.** P = 0.010 comes from one repeat and permutes only the selected model, so it ignores the choice among three models. The reported ROC-AUC of 0.860 is a mean of 20 repeats | VERIFIED in `experiments/phase_iv/run_analysis.py` | OPEN | Phase 4E |
| F7 | **Engineering.** Few tests cover the main pipeline, and CI is not hardened | VERIFIED. Line coverage of `src` and `scripts` is 40% in the data-independent tests; `run_modeling.py` and `run_external_validation.py` are at 0%. The CI workflow runs no R check and sets no permissions. Actions are pinned to tags, not commits | OPEN | Phase 5 |
| F8 | **Structure.** Overlapping or superseded narratives | VERIFIED. 139 Markdown files in `reports`, 25 files in `manuscript` outside its evidence folder | OPEN | Phase 5 |
| F9 | **Figure 1.** Stems start from an axis cut at 0.5, and no uncertainty is shown | VERIFIED in `scripts/build_confounding_figures.py` | OPEN | Phase 1, 6 |

## Carried over from earlier audits

| ID | Finding | Evidence | Status |
|---|---|---|---|
| C1 | One random-panel pool excluded 101 genes, not 107 (item I11, low severity). The hosted run does not build the cache it needs, and the manuscript uses no number from it | Rerun NOT RUN | OPEN |
| C2 | The raw archives of the first analysis are no longer available, so it cannot be matched byte for byte ([issue 5](https://github.com/qurbaneliii/colorectal-field-cancerization/issues/5)) | VERIFIED | DISCLOSED |
| C3 | No open cohort allows a matched test of cancer versus healthy mucosa ([issue 6](https://github.com/qurbaneliii/colorectal-field-cancerization/issues/6)) | VERIFIED for the registry of December 2026 | DISCLOSED |
| C4 | The single-array method was never compared with fRMA or SCAN | NOT RUN | OPEN |
| C5 | Reference 5 links 851 genes to anesthesia and 14 to the sampling method. The manuscript gives neither number | 851 VERIFIED from the abstract; 14 NOT RUN, the site refused the full text | OPEN |
| C6 | Ethics, AI use, contributions and ORCID wait for the author's statements | VERIFIED. Marked in `config/plos_one` | OPEN |
