# Independent audit: findings

Audited revision: `876f52c` (main). Date: 2026-12-29. Written before any code was changed.
Line numbers refer to the audited revision.

**Labels.** CONFIRMED means the defect or number was reproduced during this audit.
SUSPECTED means it was found by reading only.
**Type.** D is a fixable defect. L is a study-design limitation that code cannot repair.

## Short answer

- The arithmetic is sound. Every headline metric was recomputed from predictions and matched.
  A rerun from raw CEL files gave the same nested cross-validation predictions, bit for bit.
- No patient leakage was found, and labels, pairs and exclusions match the GEO records.
- The Task B score of 1.000 is real but cannot be read as field cancerization. Healthy samples came
  from colonoscopy and adjacent samples from surgery. Genes that respond to surgical handling
  separate the groups almost as well as the published panel (macro-F1 0.992 against 1.000).
- Two statements in the manuscript are contradicted by evidence in the repository: what was
  "prespecified" (A02), and how much stress-gene overlap exists (A01).

## Findings

| ID | Severity | Type | Label | Location | Finding |
|---|---|---|---|---|---|
| A01 | High | D + L | CONFIRMED | `scripts/build_manuscript_outputs.py:510-523,585-602` | Primary Task B panel includes FOS, which is in the study's own handling-stress list. The manuscript reports stress overlap only for the 101-gene signature and omits both this and the stress-only classifier (macro-F1 0.992) |
| A02 | High | D | CONFIRMED | `scripts/build_manuscript_outputs.py:560,781,365` | External estimand, threshold rule and Tier 1 rule are called "prespecified". Git history shows they replaced earlier rules after external results existed |
| A03 | High | D | CONFIRMED | `src/modeling/evaluation.py:59` | Task B sensitivity, specificity, PPV, NPV, PR-AUC and calibration intercept describe *healthy* as the positive class |
| A04 | Medium | D | CONFIRMED | `scripts/run_data_audit.py:206-207` | `make audit` overwrites the historical input checksums with the hashes of whatever files are present |
| A05 | Medium | D | CONFIRMED | `scripts/convert_r_outputs.py:24-25` | Newer R expression output is silently ignored when an older parquet file exists |
| A06 | Medium | D | CONFIRMED | `scripts/build_manuscript_outputs.py:512-523`, `README.md:32-34` | Adjusted Task B scores (0.977, 0.850) use a panel chosen on all donors, and this is not stated |
| A07 | Medium | D | CONFIRMED | `src/modeling/evaluation.py:107-168` | Bootstrap intervals of "1.000 (1.000-1.000)" are degenerate and imply certainty |
| A08 | Medium | D + L | CONFIRMED | `R/06_tissue_composition_sensitivity.R:141-198` | "Composition robust" (74/101) cannot cover muscle or nerve content, which differs strongly between groups |
| A09 | Medium | D | CONFIRMED | manuscript Results, table 6 | No simple baselines are reported. Single genes match the published panels |
| A10 | Medium | D | CONFIRMED | `reports/task_b_model_card.md`, `models/task_b_final_model_card.json` | Task B model card does not mention that class and acquisition are aliased |
| A11 | Medium | D | CONFIRMED | `reports/result_artifact_manifest.csv` | 19 committed files, including `manuscript.md`, do not match their recorded SHA-256 |
| A12 | Medium | D | CONFIRMED | `src/visualization/publication_figures.py:27-46` | If a figure cannot be written, the old one is kept and the stage reports success |
| A13 | Low | D | CONFIRMED | `scripts/build_manuscript_outputs.py:510,540,767` | "Four", "12,039" and "18,490" are typed text, not read from results |
| A14 | Low | D | CONFIRMED | `scripts/build_publication_tables.py:301-314` | Pathway overlap says "up to the top 20" terms but its input holds at most 5 per set |
| A15 | Low | D | CONFIRMED | `reports/ai_audit/03_data_quality_report.md:32-33` | Array batch is described as unavailable. The CEL headers contain it, and it is balanced |
| A16 | Low | D | CONFIRMED | `manuscript/supplementary_materials.md` | Lists fold assignments, OOF predictions and hyperparameters that are not in the repository |
| A17 | Low | D | CONFIRMED | `src/data/metadata.py:206-212` | Two author-approved re-hybridised arrays are dropped together with the originals they replace |
| A18 | Low | D | CONFIRMED | `src/modeling/evaluation.py:91,171`; `scripts/run_data_audit.py:62` | Broad `except` turns calibration failures into NaN; dead duplicate bootstrap function; developer path `D:\R\...` |
| L01 | Critical | L | CONFIRMED | GSE44076 design | Case status and collection method are the same variable. No analysis of this cohort can separate them |
| L02 | High | L | CONFIRMED | GSE41258 | Locked threshold does not transport: AUC 0.983 with specificity 0.558 |

L01 and L02 were already documented. They are listed because they bound every other conclusion.

## Evidence, impact and proposed fix

### A01. Handling-stress genes in the primary panel

*Evidence.* FOS is the first entry of `config/immediate_early_stress_genes.tsv` and the third gene of the
Task B panel. It is 3.5 log2 units higher in adjacent tissue. Healthy against adjacent, three repeats of
five-fold cross-validation:

| Predictor | ROC AUC | macro-F1 |
|---|---|---|
| Published five-gene panel (nested) | 1.000 | 1.000 |
| Curated stress genes only (`results/ai_audit/task_b_development_ablations.csv`) | n/a | 0.992 |
| VIP alone | 0.998 | 0.977 |
| FOS alone | 0.985 | 0.955 |
| Muscle and nerve markers (sampling depth) | 0.993 | 0.956 |
| Random five-gene panels, median of 150 | 0.84 | 0.76 |

The curated stress score is also raised in tumors against healthy (AUC 0.927). Tumors are surgical
specimens too, so the score follows surgery and not adjacent mucosa in particular. Muscle and nerve
scores are raised in adjacent tissue (AUC 0.94 and 0.99) and not in tumor, as expected if a surgical margin
includes deeper wall layers than a biopsy.

*Impact.* Handling and sampling depth are sufficient explanations for most of the Task B signal. This does
not prove that no field effect exists.
*Fix.* Report the overlap and the stress-only and depth-marker baselines in the manuscript and model card.

### A02. "Prespecified" is not supported

*Evidence.* Commit `448c060` (2026-07-31) already contains GSE41258 results with a different primary
analysis. Commit `0684c47` (2026-08-01) then changed the rules.

| Item | 2026-07-31 | 2026-08-01, now called prespecified |
|---|---|---|
| Primary external unit | One array per patient (190) | One array per patient and tissue (233) |
| Threshold | 0.5 | Maximum balanced accuracy in GSE44076 (0.41) |
| Panel sizes | 5, 10, 15, 20, 30 | 3, 5, 10, 15, 20 |
| Tier 1 rule | Absent | Added |
| Primary external result | AUC 0.997, sensitivity 0.833, specificity 1.000 | AUC 0.983, sensitivity 1.000, specificity 0.558 |

*Impact.* The change did not improve the scores, so there is no sign of cherry-picking. The word still
claims a protection against bias that did not exist.
*Fix.* Replace the word and state the order of events. The estimand and threshold stay as they are.

### A03. Task B positive class is reversed

*Evidence.* `positive = classes[1]` takes the second label alphabetically, which is `healthy` for Task B.
In all rows of `task_b_confounding_sensitivity.csv`, `sensitivity` equals `recall_healthy`. The Figure 13
legend says the positive class is adjacent-normal. No test covers it.

| Composition + demographics scenario | Published | Adjacent as positive |
|---|---|---|
| Sensitivity / specificity | 0.920 / 0.827 | 0.827 / 0.920 |
| PR-AUC | 0.876 | 0.968 |
| PPV / NPV | 0.730 / 0.953 | 0.953 / 0.730 |
| Calibration intercept | -0.787 | +0.787 |

*Impact.* Published Task B tables are mislabelled. ROC AUC, macro-F1, balanced accuracy, Brier score, log
loss and calibration slope do not change. Task C and external results were correct.
*Fix.* Declare the case class explicitly, record it in the tables, regenerate them.

### A04. Audit step replaces the historical checksums

*Evidence.* After `make audit`, `data/metadata/data_manifest.csv` held the current-GEO TAR hashes instead of
the historical ones. The same file is read as the trusted pin by `stage_geo_inputs.py` and
`src/data/geo_archive.py`.
*Impact.* One run removes the evidence behind the open question in issue 5, and later checks pass
automatically. *Fix.* Write observed hashes to a separate file and leave the pins alone.

### A05. Stale expression data

*Evidence.* With an old parquet (value 1.0) and a new R file (value 2.0), the script printed "Converted 0"
and Python read 1.0. This happens whenever R runs without `arrow`.
*Impact.* R and Python stages could analyse different data. Committed results are not affected: the
rerun matched. *Fix.* Convert when the R file is newer.

### A06. Adjusted Task B scores are conditional on the panel

*Evidence.* `run_task_b_confounding_sensitivity.py` loads the final panel, which was chosen on all 148 donors.
Reselecting the panel inside each fold, without marker or stress genes, gives macro-F1 0.843. That number
is in `results/ai_audit` and not in the manuscript or README.
*Fix.* State the condition and report 0.843 next to 0.850.

### A07. Degenerate intervals

*Evidence.* With no errors, resampling can only return 1.000. Exact 95% intervals are 0.963-1.000 for 98/98
adjacent and 0.929-1.000 for 50/50 healthy.
*Impact.* Sampling uncertainty is understated for the primary endpoint. *Fix.* Report exact intervals.

### A08. "Composition robust" has a gap

*Evidence.* MCP-counter covers eight immune and two stromal populations. It has no smooth-muscle or nerve
score. An independent least-squares fit reproduced 74/101. Adding muscle and nerve scores leaves 64/101, and
adding a stress score leaves 60/101.
*Impact.* A majority still holds, so the signature weakens and does not collapse.
*Fix.* Add this as a reproducible sensitivity and narrow the wording.

### A09. Missing simple baselines

*Evidence.* Genes chosen on GSE44076 alone gave external AUCs of 0.989 (UGP2), 0.984 (CDH3) and 0.983 (ENC1)
against 0.983 for the published two-gene model. Others failed (PACC1: 1.000 internally, 0.696 externally).
*Impact.* The compact models have no demonstrated advantage over single genes.
*Fix.* Add a baseline table.

### A10 to A18

- **A10.** Neither card mentions the alias or FOS. Both could be used without the main warning. *Fix:* add it.
- **A11.** Files were edited after the manifest was built. *Fix:* rebuild it last and test it in CI.
- **A12.** Reproduced with a simulated write error: the old file stayed and only a warning was printed.
  *Fix:* fail.
- **A13.** The text would be wrong, or the script would crash, if results changed. *Fix:* compute the values.
- **A14.** The union of directions is taken correctly. Only the stated depth is wrong. *Fix:* state 5.
- **A15.** Three plates; healthy/adjacent/tumor counts 16/33/33, 17/31/31, 17/34/34 (P = 0.96). All pairs
  share a plate; one scanner, two days. This removes array batch as an explanation for Task B. RNA
  extraction batch is still unknown. *Fix:* add to the limitations. The old report is kept as it is.
- **A16.** Internal scores cannot be recomputed from the repository alone. *Fix:* commit the compact files.
- **A17.** GSM1012495 and GSM1012653 are flagged "Yes" by the authors. Including them adds one correct and one
  wrong call (specificity 29/53 against 29/52). *Not changed:* this alters the endpoint set and needs the
  owner's decision.
- **A18.** Maintenance only.

## Checked and found correct

| Area | Result |
|---|---|
| Labels and pairing | 246 samples re-parsed from GEO: 0 differences in ID, age, sex or site; 98 complete pairs; 50 separate donors |
| External eligibility | 52 normal, 181 tumor, 190 patients reproduced |
| Patient leakage | 0 patients shared between training and test in any of the outer folds |
| Fold-internal steps | Filtering, selection, scaling, tuning, panel choice and SVM calibration are fitted on training rows |
| Probe mapping | Same mapping regenerated for 53,600 and 23,754 rows |
| limma | 1,579 genes from an independent fit without moderation, against 1,580 |
| Probability columns | External class order handled correctly |
| Bootstrap unit | Patients are resampled, keeping all their arrays |
| Permutation tests | Conditional on observed-label tuning, as the Methods already say |

## Study-design limitations

- **L01.** Matching, residualization and subgroup analyses all keep the alias, because every healthy sample
  is a biopsy and every adjacent sample is surgical. New data are required: colonoscopy biopsies from both
  patients and controls.
- **L02.** Normal colon scores higher on HG-U133A (mean probability 0.42), so a fixed threshold misclassifies
  44% of normal samples. It must not be retuned on GSE41258.
- Cohort-wide RMA, threshold choice on a panel selected from all samples, FOXQ1 missing on GPL96, and the
  unmatched historical TAR hashes are documented correctly.
- There is no ethics statement in the manuscript. It is flagged for the author and was not written.

## Added during the fix phase

The text above is kept as first written, before any code changed. These points correct or extend it.

| Topic | Correction |
|---|---|
| New finding **A19** (High, D, CONFIRMED), `scripts/run_processed_matrix_pipeline.py:78-91` with `scripts/run_covariate_sensitivity.py:241-242` | The two expression routes used different gene names, so 2,611 of 18,490 genes were dropped before evidence tiers were assigned. Tier 1 is 107 genes, not 101. "Probe mapping: same mapping regenerated" was true for each table, but I had not yet compared the two tables with each other |
| A01 | The stress-only classifier has ROC AUC 0.998 in the earlier audit and 0.997 here. A panel reselected **without** stress or marker genes still reaches macro-F1 1.000. Stress genes are sufficient for the separation and not necessary |
| A06 | 0.843 comes from reselecting the panel inside each fold after residualization, with stress and marker genes removed |
| A08 | With 107 genes the counts are 77, 66 and 62 |
| A17 | The owner decided to keep both arrays excluded. No result changes |
| A14 | Fixed by using twenty terms, not by changing the text to five |
| A15 | The P value over all three tissues is 0.999. The 0.96 above compares healthy with adjacent |
| Leakage | 100 label shuffles with tuning repeated gave a mean macro-F1 of 0.492 (maximum 0.625) |
| Baseline | All 20 stages passed. See `00_BASELINE.md` |
| Cosmetic, not fixed | Long pathway names overlap in some enrichment dot plots |

Other files: [baseline](00_BASELINE.md), [changelog](02_CHANGELOG.md), [metrics](03_METRICS_BEFORE_AFTER.md),
[limitations](04_UNRESOLVED_LIMITATIONS.md), [claim verdicts](05_CLAIM_VERDICTS.md).
