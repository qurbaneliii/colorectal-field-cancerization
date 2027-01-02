# Findings register

Opened on 1 January 2027. One row per finding; no row is ever removed.

- **Evidence:** VERIFIED (recalculated or read here), INFERRED, or NOT RUN.
- **Status:** OPEN, FIXED, DISCLOSED (in the manuscript as a limit), or REJECTED (shown to be wrong).
- `python scripts/reproduce_findings.py` recalculates the numbers for F1-F4 and F6 into
  [`results/audit_2027`](../results/audit_2027). It checks stated numbers and adds no analysis.
- F2 and F10-F25 come from the Phase 1 audit. Its claim table, figure check and commands are in
  [PHASE1_AUDIT.md](PHASE1_AUDIT.md). F26-F30 come from the search of Phase 2, in [PHASE2_SEARCH.md](PHASE2_SEARCH.md).
  F31 comes from the work on the protocol, in [PROTOCOL_V2.md](PROTOCOL_V2.md). F33-F36 come from the cohort audit of
  2 January 2027, in [COHORT_AUDIT.md](COHORT_AUDIT.md).

F1-F5 must be closed before the study can be called ready for submission.

## Critical

| ID | Finding | Evidence | Status | Resolved in |
|---|---|---|---|---|
| F1 | **Anatomy direction.** In polyp-free people the tumor-direction score is lower in the left than in the right colon (-0.019, -0.029 to -0.010; 10 of 10 people, GSE76987). The position model assumes that a more distal site raises the score | VERIFIED. Right versus left is not sigmoid versus rectum, so the comparison with the near-far shift is indirect | OPEN | Phase 4A |
| F2 | **Marker validity: conflicting published evidence.** The genes used to measure bowel position may not measure it near a tumor. Published work agrees for left against right colon, but not for sigmoid against rectum, the comparison that matters here | Labels and probes are correct (Phase 1). The conflict is VERIFIED from 12 sources (Phase 2). Whether the shift is anatomy or a tumor effect is unresolved: position may still prove to be the explanation. See the details below | OPEN | Phase 4A |
| F3 | **Influence.** The position-adjusted shift in GSE97689 depends on one patient | VERIFIED. All 23 patients: +0.023 (0.007 to 0.038), slope P = 0.078. Without PX3: +0.014 (-0.004 to 0.032), slope P = 0.018. In GSE90627 three of 32 patients hold 38% of the leverage | OPEN | Phase 4C |
| F4 | **Omitted counter-evidence.** An independent delay signature from GSE37175 gives ROC-AUC 0.630 in Task B, far below the stress genes, and the manuscript does not report it. Tier 1 reaches 0.817 and 0.804 with unmatched collection but also 0.825 in the matched adenoma comparison | VERIFIED. The data support "not separable from collection", not "explained by collection" | OPEN | Phase 4B, 6 |
| F5 | **Missing literature.** Dampier et al. 2020 (doi 10.14309/ctg.0000000000000210) and Soneson et al. 2014 (doi 10.1371/journal.pone.0100335) are not cited | VERIFIED. Both papers were read in full in Phase 2. Dampier compares 462 healthy biopsies with 61 adjacent samples, reports 1,701 genes as a field effect, and does not name anesthesia, ischemia, biopsy against surgery or bowel segment as limits. The novelty statement is written and calls the novelty weak to modest; the manuscript does not cite them yet | OPEN | Phase 6 |

### F2 in detail

| Point | Evidence |
|---|---|
| HOXD10 is higher near the tumor: +1.85 log2 in GSE97689 (22 of 23 patients), +4.13 in GSE90627 (31 of 32) | VERIFIED |
| PRAC1 does not change: +0.02 and +0.01 | VERIFIED |
| HOXB13, HOXD8 and PRAC1 are lower in tumor than in adjacent mucosa (-1.07, -0.92, -1.62 log2, GSE44076), so a tumor can move the markers itself | VERIFIED |
| In healthy biopsies HOXD9, HOXD10 and HOXD11 are higher in sigmoid than in rectum (Knight et al. 2016, PMC5111881) | VERIFIED from the abstract |
| The sizes in Table 3 of that article: HOXD10 6.03, HOXD9 5.84, HOXD12 5.32, HOXD11 5.11, sigmoid over rectum, 10 healthy people | VERIFIED in Phase 2; the article page was read. HOXD13, HOXB13 and PRAC1 were not found there. Its abstract and its table disagree on HOXA3 (table: 0.54) |
| **HOXD13 may run the other way.** RNA staining finds it in normal distal colon, "the rectum in particular" (Marra 2021, PMC7797135) | VERIFIED in the full text. Direction only; no measured size and no number of normal samples |
| For HOXB13 one study finds 7.2-fold more in sigmoid or rectosigmoid than in cecum (PMC1774427), another no substantial difference between regions (PMC2361828). LaPointe 2008 finds no gene between neighboring segments | VERIFIED; the last from the abstract |
| No source measures upper against lower rectum, and none measures HOXD13 or PRAC1 between healthy sigmoid and rectum | VERIFIED for the records searched: 15 results in `results/search_2027/marker_evidence.csv` |
| HOXD10 is higher in the crypt bottom than in the rest of the crypt (PMID 23980595), so sampling depth can look like position | VERIFIED from the abstract |
| **Near and far labels are correct.** All 220 samples of both cohorts agree between our manifest, the GEO title, source and characteristics, and the raw file name. Every deposited column matches its own raw file best (220 of 220) | VERIFIED, sample by sample in `label_audit.csv` |
| **A swap is rejected.** In GSE90627 the gap between the 5 cm sample and the resection end grows with the recorded distance of that end (HOXD13 rank correlation 0.73, P = 2e-6; HOXD10 0.51, P = 0.003). The gap between 1 cm and 5 cm does not (-0.23, -0.17). A swap would reverse this | VERIFIED |
| **The probes are correct.** HOXD10, HOXD13, HOXB13 and PRAC1 each have one probe or probe cluster on both arrays, on the right chromosome and strand. Choosing the brightest probe therefore changes nothing. 101 of 104 HuGene probes and all four Agilent probes lie fully in the gene, and no other RefSeq gene matches on the same strand | VERIFIED in `marker_probes.csv` against 186,716 transcripts |
| **The shift is real, but its size in GSE90627 is inflated by a floor.** At the resection end HOXD10 and HOXD13 are above background in only 47% and 50% of arrays, against 100% at 1 cm. With a floor of 32 raw units the shifts fall from +4.03 to +3.22 and from +5.04 to +3.94 log2. No array is saturated or flagged, and quantile normalization gives the same size | VERIFIED in `marker_summary.csv` |
| **The rise happens far from the tumor.** Of the HOXD10 rise of +4.13, +3.72 lies between the resection end and 5 cm and +0.41 between 5 cm and 1 cm (HOXD13: +5.17, +4.49, +0.68). The 5 cm sample lies between the other two in 18 of 32 patients for HOXD10 and 27 of 32 for HOXD13. In the tumor both genes are low again | VERIFIED. This fits position better than a short-range tumor effect, but a long-range effect is not excluded |
| Tissue mixture does not explain the shift: epithelial and muscle genes change by about 0.6 log2 or less | VERIFIED |

## Major

| ID | Finding | Evidence | Status | Resolved in |
|---|---|---|---|---|
| F6 | **Classifier P value.** P = 0.010 comes from one repeat and permutes only the selected model, so it ignores the choice among three models. The reported ROC-AUC of 0.860 is a mean of 20 repeats | VERIFIED in `experiments/phase_iv/run_analysis.py` | OPEN | Phase 4E |
| F7 | **Engineering.** Few tests cover the main pipeline, and CI is not hardened | VERIFIED. Line coverage of `src` and `scripts` is 40% in the data-independent tests; `run_modeling.py` and `run_external_validation.py` are at 0%. The CI workflow runs no R check and sets no permissions. Actions are pinned to tags, not commits | OPEN | Phase 5 |
| F8 | **Structure.** Overlapping or superseded narratives | VERIFIED. 139 Markdown files in `reports`, 25 files in `manuscript` outside its evidence folder | OPEN | Phase 5 |
| F9 | **Figure 1.** Stems start from an axis cut at 0.5, and no uncertainty is shown | VERIFIED in `scripts/build_confounding_figures.py` | OPEN | Phase 6 |

## Found in Phase 1

| ID | Finding | Evidence | Status | Resolved in |
|---|---|---|---|---|
| F10 | **The position score rests on four of eight genes in GSE90627** (HOXB13, HOXD10, HOXD13, PRAC1), below the 80% limit that the manuscript sets for signatures. The text says only "where measured" | VERIFIED. The deposited table leaves out weak probes. With every probe of the raw files seven genes are available, and the adjusted shift is -0.005 (-0.024 to 0.013) instead of -0.022 (-0.056 to 0.013). Both intervals include zero | OPEN | Phase 4C, 6 |
| F11 | **Position markers at the detection floor.** A linear adjustment treats the floor as a real level | VERIFIED, see F2. The protocol must say how low signals are handled | OPEN | Phase 3, 4C |
| F12 | **Patient PX3 is reversed.** In GSE97689 all four markers fall toward the tumor in this patient (HOXD10 -1.23, HOXB13 -1.87 log2), who also carries the leverage of F3 | VERIFIED. Either the far sample lies more distal or the two samples were exchanged. The public record cannot decide | OPEN | Phase 4C |
| F13 | **The last step is not what position predicts.** From 5 cm to 1 cm the tumor-direction score rises by +0.021 while the markers hardly move (F2). The manuscript says that position would predict this step too | VERIFIED as a number. It is a post hoc observation, seen after the results were known, and **not** evidence for field cancerization: the markers themselves are in doubt (F2), and position may still explain it | OPEN | Phase 4A, 6 |
| F14 | **PRAC1 is silent.** The manuscript calls PRAC1 the gene that differs most between proximal and distal mucosa and adds that lower-bowel genes rose toward the tumor. PRAC1 itself did not rise in either cohort | VERIFIED (+0.02 and +0.01). INFERRED: near and far samples both lie in the distal bowel, so sigmoid versus rectum is the relevant comparison, not left versus right | OPEN | Phase 3, 4A, 6 |
| F15 | **Results stated without their weak side.** (a) "Patients with a larger position difference also had a larger tumor-direction shift" omits slope P = 0.078 in GSE97689. (b) The gene-by-gene agreement of 0.69 is given without its chance level, 0.55 at the 95th percentile. (c) The GSE90627 change does not follow the tumor profile of GSE44076 beyond chance (0.40, P = 0.12), which is not mentioned | VERIFIED | OPEN | Phase 6 |
| F16 | **Pooling hides opposite results.** The Tier 1 value of 0.553 for previous cancer combines 0.633 (GSE23194) and 0.250 (GSE23011). Both cohorts come from one program, so shared donors cannot be excluded. The registry says so; the manuscript does not | VERIFIED | OPEN | Phase 6 |
| F17 | **Recorded distances were not used.** The supplement of reference 3 lists the distance of every resection end (6 to 30 cm). Our manifest says only "resection_end" | VERIFIED. Now stored in `gse90627_distances.csv`. In three patients the far sample is only 6 cm from the tumor | OPEN | Phase 3, 4C |
| F18 | **Record slips in GSE97689.** The GEO description of GSM2575518 names the wrong crypt fraction, and the names inside two files of patient PX18 are exchanged between fractions. The arrays of PX5 are weak | VERIFIED. Near and far are not affected, because both fractions are averaged | OPEN | Phase 4C |
| F19 | **Left and right colon in GSE76987 come from two separate data files**, and the paper names no finer segment. Batch could have been part of the difference in F1 | **Sequencing batch is ruled out** (VERIFIED in Phase 2): in the 86 public run records, the right and left sample of each of the ten people share flow cell and lane and have consecutive library numbers, which also supports the pairing. The paper (PMC4941619) defines right as cecum to splenic flexure and left as the rest, so "ascending" and "sigmoid" stay INFERRED. The date of RNA extraction is not recorded | OPEN | Phase 3, disclose |
| F20 | **Wrong interval method in the text.** Every interval not called exact was described as a bootstrap interval. Those of the adjusted shifts are least-squares t intervals | VERIFIED. The text and the legend of Figure 3 are corrected, with a test. No number changed | FIXED | Phase 1 |
| F21 | **Figure S5 did not show correlations.** The sample-correlation heatmaps were standardized by row, so they were not symmetric | VERIFIED. Code corrected, with a test. Both images were redrawn from the raw data in run 53172775038 | FIXED | Phase 1 |
| F22 | **An empty sensitivity analysis.** In GSE41258 "all arrays" and "one array per patient and tissue" are the same 233 arrays, so Figure S21 compares a result with itself | VERIFIED | OPEN | Phase 6 |
| F23 | **Figure defects.** S1: an arrow from Task B to Task C suggests a dependency that does not exist. S3: axis text is unreadable at print size. S5: the heatmap titles are cut at the top edge. S9: no class labels. S10 and S11: the legends mention content that is not shown. S16: error bars pass 1.0, which macro-F1 cannot. S17 and S21: raw variable names. Figure 2: the legend title does not hold for Tier 1 (F4) | VERIFIED at print size | OPEN | Phase 6 |
| F24 | **Undisclosed links between cohorts.** GSE97689 and GSE4107 come from one group in Singapore, although the registry says "none known". GSE161023 and references 5 and 6 come from one program in Edinburgh | VERIFIED. No shared patient code and no duplicate array was found. Independence is still not shown | OPEN | Phase 6 |
| F25 | **One sex mismatch in GSE41258** (GSM1012605, recorded male, female pattern) | VERIFIED. One of 233 arrays | OPEN | Phase 6 |

## Found in Phase 2

| ID | Finding | Evidence | Status | Resolved in |
|---|---|---|---|---|
| F26 | **Reference 4 already reports the site problem.** Aran et al. found that their colon result depends on whether the healthy tissue is sigmoid or transverse. The manuscript cites the paper only for the intermediate state of adjacent tissue | VERIFIED in the full text (PMC5651823) | OPEN | Phase 6 |
| F27 | **Published evidence on the near-tumor gradient is missing, for and against.** For: 12 genes differ at 1 cm in right-colon cancer, with samples from both sides (PMID 38062443). Against: no relation with distance in a few genes (PMID 15150130), and no gene that differs between 3-5 cm and 10 cm or more (PMID 42891902) | VERIFIED from the full texts of the first and third, and the abstract of the second | OPEN | Phase 6 |
| F28 | **Better anatomy data exist and were not used.** Sigmoid and rectum from the same people without cancer: GSE66407 (14, same array type as GSE44076) and SRP068609 (17). Left colon and rectum: GSE319878 (57). Right colon and rectum: GSE193677 (91). That is the contrast that matches a rectal tumor; right against left (F1) is not | VERIFIED from the records. No expression value was opened. Under an assumed spread, one set gives the residual to about +/-0.02, against a shift of 0.035, so these data allow an estimate but probably no decision (`expected_residual_precision.csv`). SRP068609 took its rectal biopsies at 10 to 12 cm, so no set is known to show the lower rectum | OPEN | Phase 3, 4A |
| F29 | **No open dataset measures anesthesia alone.** This part of H2 depends on the gene lists of reference 5 | VERIFIED for the records searched, and for reference 5 in its full text: it lists 851 genes for anesthesia (601 up, 250 down; Supplementary Table 6), but not for anesthesia alone. All 298 stripped samples come from surgery, which needs general anesthesia, and all 126 biopsies come from the rectum. With 342 of 424 people under anesthesia, about 44 biopsies with it stand against 82 without (INFERRED from these counts). The authors name site, method and cancer status as collinear. The list itself was not opened. The owner decided on 1 January 2027 to leave anesthesia out; the manuscript must say so | OPEN | Phase 6 |
| F30 | **Storage time differs between the groups of GSE44076.** The patients had surgery from 1996 to 2000; the healthy donors were invited prospectively; all arrays were scanned in August 2010. Tissue of patients was therefore frozen for about ten years or more. The manuscript names anesthesia, ischemia and method, but not storage | VERIFIED for the patients (PMC9526730) and the scan dates. The time of storage of the healthy samples is not stated (INFERRED: shorter). **Update of 2 January 2027:** it is stated in PMC4162553: the healthy biopsies were taken from February to May 2010, some months before the scan. The same paper recruits patients until 2007, not 2000 | OPEN | Phase 3, 6 |

## Found in Phase 3

| ID | Finding | Evidence | Status | Resolved in |
|---|---|---|---|---|
| F31 | **Neoadjuvant treatment in GSE90627 is unknown.** Radiotherapy before surgery is common in rectal cancer and would act most near the tumor, so it could produce a near-far shift without any field effect | VERIFIED: the GEO record, the paper (PMC5617410) and its supplement do not mention neoadjuvant treatment, radiotherapy or chemotherapy, and give no tumor height. The supplement lists 12 patients in stage I, 9 in II, 10 in III and 1 in IV. **The two counts of stage disagree:** Table 1 of the paper has 15 patients in I and II and 17 in III and IV, the supplement 21 and 11. The paper does not say whether the stage is pathological or clinical; if it is pathological, tumors downstaged by treatment may be counted in stage I. So stage I does not mean untreated. The manuscript says that treatment is not recorded, but does not name it as another explanation for the shift. The owner contacted the authors on 1 January 2027 (UTC) about treatment, tumor height and stage. No reply yet. PROTOCOL_V2.md, section 11, fixes how a reply is used | OPEN | Phase 4A, 6 |
| F32 | **Temporary copies of raw arrays held real measurements.** The script for the format test replaced only the intensities of 43 arrays of GSE66407. Our note said that no real value was stored | VERIFIED from the script and the session record: the copies existed for 33 minutes on 1 January 2027, no program used the remaining measurements, and no output shows a real value. INFERRED from the file format: what remained was the standard deviation and the number of pixels of each cell | DISCLOSED | [Format test](../reports/protocol_v2_format_test/README.md), PROTOCOL_V2_DEVIATIONS.md |

## Found in the cohort audit

| ID | Finding | Evidence | Status | Resolved in |
|---|---|---|---|---|
| F33 | **"Adjacent" mucosa of GSE44076 is distant mucosa, and "at least 10 cm" is stated too firmly.** GEO calls the source "Normal distant colon mucosa cells". Three papers give a minimum of 10 cm, one of them adds "usually", and a fourth gives about 5-10 cm for the same patients. In GSE90627 we call similar distances "far" | VERIFIED: GEO record; PMC4023701, PMC4182786, PMC6203735, PMC4162553. Ten of 32 "far" samples of GSE90627 lie only 6 to 8 cm away. The groups and numbers do not change, but Task B and Tier 1 describe distant mucosa (INFERRED). Affected: `manuscript/manuscript.md:104`, `manuscript/methods.md:23`, `manuscript/task-b-forensics.md:19` | OPEN | After Gate 1 |
| F34 | **The donor numbers of GSE20881 contradict GSE11223.** Both hold the same 73 control arrays of 30 people, but 70 arrays carry another person in GSE20881. There, 18 of 30 controls would have several arrays of one segment, against 1 of 30 in GSE11223 | VERIFIED from both records (`overlap.csv`). That GSE11223 is right is INFERRED. Use GSE11223 only, and never both | OPEN | Study plan |
| F35 | **Several "healthy" sets are smaller or less healthy than stated.** GSE66407: 16 of 28 controls have a colorectal sample. GSE9254: tissue from surgical specimens, not healthy people, as Phase 2 suggested. GSE11223: 8 of 31 controls inflamed (abstract). GSE179285: controls "with or without infectious colitis". GSE48634: 27 controls, not 26 | VERIFIED from the records and abstracts in [COHORT_AUDIT.md](COHORT_AUDIT.md) | OPEN | Study plan |
| F36 | **No usable cancer cohort that we read clearly states the segment of the normal sample itself.** GSE41258 and GSE44076 seem to give the tumor's segment or side, and TCGA does. GSE20916 lists a segment for 17 normal samples, without a person key. GSE161023 gives left or right only, and left is closed. A model of bowel position would mostly be tested against the tumor's position | VERIFIED for the fields of the records; INFERRED that the field of GSE41258 and GSE44076 describes the tumor. A new search for cohorts is NOT RUN | OPEN | Gate 1 |

## Carried over from earlier audits

| ID | Finding | Evidence | Status |
|---|---|---|---|
| C1 | One random-panel pool excluded 101 genes, not 107 (item I11, low severity). The hosted run does not build the cache it needs, and the manuscript uses no number from it | Rerun NOT RUN | OPEN |
| C2 | The raw archives of the first analysis are no longer available, so it cannot be matched byte for byte ([issue 5](https://github.com/qurbaneliii/colorectal-field-cancerization/issues/5)) | VERIFIED | DISCLOSED |
| C3 | No open cohort allows a matched test of cancer versus healthy mucosa ([issue 6](https://github.com/qurbaneliii/colorectal-field-cancerization/issues/6)) | VERIFIED for the registry of December 2026. None of the 364 GEO series of Phase 2 adds one | DISCLOSED |
| C4 | The single-array method was never compared with fRMA or SCAN | NOT RUN | OPEN |
| C5 | Reference 5 links 2,515 genes to bowel site, 851 to anesthesia and 14 to the sampling method. The manuscript gives none of these numbers | All three VERIFIED in the full text (FDR below 0.05). Site: 1,102 genes higher above and 1,413 higher below the splenic flexure (Supplementary Table 8), so this is not sigmoid against rectum. Anesthesia: Supplementary Table 6. Sampling method, stripped mucosa against biopsy: 8 up, 6 down (Table 6 of the paper) | OPEN |
| C6 | Ethics, AI use, contributions and ORCID wait for the author's statements | VERIFIED. Marked in `config/plos_one` | OPEN |
