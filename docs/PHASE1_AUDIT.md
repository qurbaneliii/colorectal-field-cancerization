# Phase 1 audit

1 January 2027. Each main claim was followed from the raw input through the code, the table and the figure to the
sentence. Findings have their numbers in [FINDINGS.md](FINDINGS.md). Conclusions, title and frozen files were not changed.

**Commands**

| Command | What it does | Time |
|---|---|---|
| `python scripts/audit_labels_and_probes.py --cache DIR --raw DIR` | F2: labels, raw files, probes, size of the shift | 1 minute |
| `python scripts/audit_recompute_claims.py --cache DIR --agilent FILE` | Second calculation of 66 numbers, sharing no code with the analysis. All 66 agree | 1 minute |

Both state in their header which public files they need. Results are in [`results/audit_2027`](../results/audit_2027).

## F2 verdict
**Labels and probes are correct. The near-far shift of the marker genes is real. Its cause is not settled.**

| Explanation | Verdict | Reason |
|---|---|---|
| Swapped labels | Rejected | 220 of 220 samples agree with GEO and with their own raw file. The marker gap grows with the recorded distance of the far sample, which a swap would reverse |
| Wrong probes | Rejected | One probe or cluster per gene, in the right gene and on the right strand, with no other match |
| Anatomy | Possible | Most of the rise lies between the far end and 5 cm, and grows with distance. In the tumor itself both HOXD genes are low again |
| Tumor effect | Possible | An effect that reaches beyond 5 cm would look the same in these cohorts |
| Wrong direction in Table 3 of PMC5111881 | Not excluded | The abstract reports HOXD9, HOXD10 and HOXD11 higher in sigmoid than in rectum. That is opposite to the anatomical reading. The table was not available in Phase 1. Read in Phase 2, it confirms the direction (HOXD10 6.03) |

These cohorts cannot separate anatomy from a tumor effect. Healthy sigmoid and rectal samples can (Phase 4A).

## Claim table
"Recomputed" means calculated again from the deposited or raw data with separate code. "Code read" means that the code
was read in full, but the number was not calculated a second time.

| # | Claim in the manuscript | Estimand, test and interval | Evidence | Main threat | Verdict |
|---|---|---|---|---|---|
| 1 | Disease and collection method are inseparable in GSE44076 | Design fact, no test | 246 of 246 labels agree with GEO; 98 complete pairs; no healthy donor is also a patient | None | SUPPORTED |
| 2 | The five-gene panel reaches macro-F1 1.000, or 0.850 after adjustment | Mean over 15 donor-grouped outer folds; exact intervals for each class | Code read; 270 result files reproduced from raw data | The adjusted value keeps a panel that was chosen on all donors | SUPPORTED as a description |
| 3 | Stress genes (0.992), depth genes (0.956) and VIP (0.977) do almost as well | Same folds; no interval | Stress score recomputed from the deposited matrix (ROC-AUC 0.991) | Stress genes are also raised when collection is matched (0.825), so they are not a pure marker of surgery (F4) | SUPPORTED as "not separable", not as "explained by collection" |
| 4 | Normalization and array plate do not explain the separation | ROC-AUC, donor bootstrap | Code read | Collection method remains in every fold | SUPPORTED |
| 5 | The panel signal was not shown in GSE161023 (0.476) | ROC-AUC, 106 versus 7, stratified bootstrap | Recomputed: 0.477 | Seven controls; collection method not recorded | SUPPORTED as inconclusive |
| 6 | No open cohort allows the matched comparison | Registry of 39 entries, 29 December 2026 | Registry read; not searched again | Dampier 2020 and others were missed (F5) | UNRESOLVED until Phase 2 |
| 7 | Unmatched cohorts behave erratically | ROC-AUC, donor bootstrap or exact interval | All eight values recomputed | 6 to 16 donors per group; age differs | SUPPORTED |
| 8 | Seven of eight primary tests show no field signal | Two-sided label permutation or sign flip; Holm over eight | Effects and P values of all eight recomputed | Low power; pooled previous-cancer result hides opposite values (F16) | SUPPORTED as "not shown" |
| 9 | Mucosa next to the tumor shifts toward the tumor profile in 22 of 23 patients (+0.033) | Mean paired difference; patient bootstrap and sign flip | Recomputed from the deposited table, and from the CEL files (+0.037, 22 of 23) | Bowel segment is not recorded, so anatomy may cause it | SUPPORTED as a difference; cause unresolved |
| 10 | GSE90627 shows the same shift (+0.035, 27 of 32), and the cohorts agree gene by gene (0.69) | As above; rank correlation with a sign-flip null | Recomputed: +0.035 and 0.68 | Both cohorts share the anatomical confounder; the chance level of 0.55 is not stated (F15) | SUPPORTED with limits |
| 11 | Bowel position explains part of the gradient | Intercept after regression on marker genes; least-squares t interval | Recomputed: +0.023 (0.007 to 0.038) | Opposite direction in polyp-free people (F1), unproven markers (F2), one patient (F3, F12) | NOT SUPPORTED AS WRITTEN |
| 12 | After adjustment the replication in GSE90627 disappeared (-0.022) | As above | Recomputed: -0.022 (-0.056 to 0.013); -0.005 with all probes | Extrapolation to zero difference; three patients hold 38% of the leverage; four of eight markers (F10) | NOT SUPPORTED AS WRITTEN. The result is imprecise, not absent |
| 13 | Normal segments differ in the tumor-direction score (10 of 10 people) | Paired difference, left minus right | Stored table read; segment differences were not recalculated in this phase | The sign opposes claim 11, which the text does not say. Batch is unknown (F19) | SUPPORTED, but it counts against claim 11 |
| 14 | Cross-validated performance did not transfer (0.860 to 0.613) | ROC-AUC, 20 repeats, then one external test | Code read | P ignores the choice among three models (F6); the external interval is 0.31 to 0.89 | SUPPORTED as "not shown to transfer"; the size of the drop is uncertain |
| 15 | The tumor model ranks well in GSE41258 (0.983), but its cutoff fails (specificity 0.558) | ROC-AUC, patient-cluster bootstrap; exact interval | 390 of 390 labels agree; metrics recomputed from the stored probabilities, which were not calculated again | Cohort seen before; one sex mismatch (F25) | SUPPORTED |
| 16 | The tumor-direction score detects tumor in GSE106582 (0.983) | Same | Recomputed: 0.983 | 13 samples disagree with the recorded sex (stated in the text) | SUPPORTED |
| 17 | Published lists agree in direction for 69% of genes, against 65% by chance | Fisher exact test | Percentages and P recalculated from the stored counts; the published workbook was not read again | Lists contain large differences only | SUPPORTED as inconclusive |
| 18 | Title: collection method and bowel position confound the evidence | Synthesis of 1 to 13 | See above | The part on collection holds by design. For position only an unexplained marker difference is shown | PARTLY SUPPORTED. To be decided after Phase 4 |

## Donor overlap
| Cohorts | Result |
|---|---|
| GSE44076 | No healthy donor is also a patient. Mirrored in GSE166427 |
| GSE41258 | One array per patient and tissue (233 arrays, 190 patients). Mirrored in GSE68468 |
| GSE97689 and GSE4107 | Same group in Singapore; no shared patient code (F24) |
| GSE23194 and GSE23011 | Same program in Turin; overlap cannot be excluded (F16) |
| GSE161023, references 5 and 6 | Same program in Edinburgh (F24) |
| GSE106582 and GSE101764 | Same patients; only GSE106582 was used |
| GSE76987 and GSE46513 | Overlap likely; only GSE76987 was used |
| Signature cohort against test cohorts | Different institutions. INFERRED: no overlap |
| Repeated arrays | None. The highest rank correlation between two arrays is 0.993 within a cohort and 0.923 between cohorts on one platform |

For Phase 2: BarcUVa-Seq and GSE44076 both come from Barcelona, so healthy donors may overlap.

## Figures at print size
| Figure | Result |
|---|---|
| 1 | Values correct. Cut axis, no uncertainty, and the top row is a mean of folds while the others pool predictions (F9) |
| 2 | Values and n correct. The legend title does not hold for Tier 1 (F4) |
| 3 | Values correct. PX3 drives the left end of panel B. The interval methods are now named (F20) |
| S1, S3, S9, S10, S11, S16, S17, S21 | Defects listed in F22 and F23 |
| S5 | Wrong heatmap, corrected (F21). Title cut at the top edge (F23) |
| S2, S4, S6-S8, S12-S15, S18-S20 | Values agree with their tables. In S2, S6 and S8 text touches a line or a box edge |

## Raw-data run after the corrections
Run [53172775038](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/53172775038) of commit `6378ba5` passed
all 22 stages and 240 tests. Every table gives the same numbers as the previous full run, and the only PNG images that changed are the
two heatmaps of Figure S5. Each of them now equals its mirror image in every cell; in the earlier ones 55% and 62% of the cells did.

One stored value differs from both runs: the median ROC-AUC of 200 random five-gene panels is 0.8420 in
`task_b_acquisition_proxy_baselines.csv` and 0.8428 in the runs. The manuscript text does not quote it, and the stored file stays as it is.

## Not done
- Bootstrap intervals, pathway results, the GSE76987 left-right difference and the first-stage models were checked by reading the code, not by a second calculation.
- Table 3 of PMC5111881 was not read in Phase 1. It was read in Phase 2, see [PHASE2_SEARCH.md](PHASE2_SEARCH.md).
- No signature or marker difference between healthy bowel segments was calculated. That waits for the frozen protocol.
