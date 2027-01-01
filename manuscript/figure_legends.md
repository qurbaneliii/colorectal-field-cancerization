# Figure legends

**Figure 1. Collection-related genes nearly reproduce the classifier in GSE44076.** Macro-F1 for separating surgical-margin mucosa of
98 cancer patients from colonoscopy biopsies of 50 healthy donors, using the same donor-grouped outer
folds. The top row is the mean over outer folds of the nested selection policy; the other rows pool the held-out
predictions. The axis starts at 0.5. File: `confounding_internal_proxies`.

**Figure 2. Scores behave differently when collection method is matched.** ROC-AUC with 95% donor bootstrap intervals for four scores in five
comparisons. Orange squares: all cases surgical and all controls from colonoscopy, so the value cannot be attributed to
disease. Blue circles: same recorded method in both groups. The vertical dashed line marks no discrimination.
The stress genes completely separated the 6 cancer and 10 healthy samples of GSE315715. A bootstrap then has zero width, because every
resample is also separated, so the dashed bar shows an exact interval instead (0.541-1.000): the Clopper-Pearson interval for
6 of 6 case-control pairs that share no sample. It uses only those pairs and is conservative.
Numbers of cases and controls are given in the row labels. File: `confounding_method_contrast`.

**Figure 3. The within-patient gradient and bowel position.** (A) Difference in tumor-direction score between mucosa near the
tumor and far from it, one point per patient; bars show means. (B) The same difference against the difference in
lower-bowel genes, with least-squares lines. (C) Mean shift before adjustment, and the expected shift when the
near-far difference in stress genes, bowel position or both is zero, with 95% intervals (bootstrap before adjustment, least squares after). Near and far are next to the tumor and at least 20 cm away in
GSE97689, and 1 cm away and the proximal resection end in GSE90627. Panels B and C are post hoc. File: `confounding_gradient_position`.

## Supplementary figures

**Figure S1. First-stage objectives and dataset roles.** GSE44076 (246 HG-U219 arrays;
50 healthy, 98 adjacent-normal, 98 tumor) was used for first-stage Task B development,
supporting Task A, and Task C development; GSE41258 supplies 233
eligible HG-U133A patient-tissue arrays for secondary tumor-normal evaluation.
Arrows distinguish inference, internal validation, and external transfer; no
error bars or statistical tests are used. Abbreviations: CV, cross-validation. File: `study_objectives_and_dataset_roles`.

**Figure S2. Sample inclusion flow.** Audited GEO arrays, tissue classes, paired
structure, exclusions, and the 190-patient external estimand are
shown. Counts follow CEL/metadata reconciliation; no inferential test or interval
is displayed. File: `sample_count_flowchart`.

**Figure S3. Raw-array quality control.** Arrays flagged by arrayQualityMetrics (AQM) and by the custom
checks, then boxplots, relative log expression and MA plots (first six arrays) for each cohort, and NUSE for GPL96. All
are based on CEL files processed by RMA within each cohort. Samples required
two severe independent custom failures for exclusion; PCA separation alone did
not qualify. NUSE, normalized unscaled standard error; RLE, relative log expression.
Files: `raw_array_qc_summary`, `GSE44076_post_rma_boxplot`, `GSE41258_post_rma_boxplot`, `GSE44076_rle`, `GSE41258_rle`, `GSE44076_ma_diagnostic`, `GSE41258_ma_diagnostic`, `GSE41258_nuse`.

**Figure S4. Pre- and post-RMA signal distributions.** Semi-transparent density
curves represent every array in GSE44076 (n=246) and GSE41258 (n=390), before and
after cohort-specific RMA. Curves are descriptive; no hypothesis test or error
bar is used. RMA, robust multi-array average.
Files: `GSE44076_pre_rma_density_all_arrays`, `GSE44076_post_rma_density_all_arrays`, `GSE41258_pre_rma_density_all_arrays`, `GSE41258_post_rma_density_all_arrays`.

**Figure S5. PCA, correlation, and clustering.** Unsupervised views use RMA
gene-expression values; the PCA plots are colored by audited tissue class. PCA was a
diagnostic and not an exclusion criterion; no confidence intervals are shown.
Files: `GSE44076_pca`, `GSE41258_pca`, `GSE44076_sample_correlation`, `GSE41258_sample_correlation`, `GSE44076_hierarchical_clustering`, `GSE41258_hierarchical_clustering`.

**Figure S6. Adjacent-normal versus healthy differential expression.** Volcano
plots show U0 tissue-only and U1 age/sex-adjusted limma estimates for 18,490 genes
from 98 adjacent-normal and 50 healthy samples. Dashed lines mark BH FDR 0.05 and
absolute log2 fold change 0.5; red points satisfy both. BH, Benjamini-Hochberg.
Files: `unadjusted_adjacent_vs_healthy_volcano`, `adjusted_adjacent_vs_healthy_volcano`.

**Figure S7. Unadjusted-adjusted concordance.** Each point is one gene; axes show
U0 and U1 log2 fold changes from the same 148 GSE44076 samples. The diagonal is
identity. The reported Pearson coefficient is descriptive; no error bars are used.
File: `unadjusted_vs_adjusted_field_logfc`.

**Figure S8. Paired tumor versus adjacent-normal differential expression.** limma
patient fixed effects compare 98 complete pairs (196 arrays). Thresholds are BH
FDR 0.05 and absolute log2 fold change 0.5; no longitudinal interpretation is made.
File: `paired_tumor_vs_adjacent_volcano`.

**Figure S9. High-confidence field signature and gene distributions.** Heatmap
and representative distributions use GSE44076 RMA expression across 50 healthy,
98 adjacent-normal, and 98 tumor arrays. Tier 1 status comes from the configured
multi-evidence rule, not clustering; group summaries are cross-sectional.
Files: `final_field_signature_heatmap`, `top_field_gene_group_distributions`.

**Figure S10. Tissue composition and evidence tiers.** MCP-counter 1.2.0 scores
for eight immune and two stromal populations are compared between 50 healthy and
98 adjacent-normal samples by the recorded two-group test with BH correction.
Boxplots show medians and interquartile ranges; whiskers follow the standard
1.5-IQR definition. Tier bars count genes after U0/U1/U2, QC, subgroup,
preprocessing, trajectory, and composition checks.
Files: `tissue_composition_by_group`, `field_gene_evidence_tier_summary`.

**Figure S11. Pathway enrichment.** Nonredundant GO Biological Process and
Reactome terms are shown for high-confidence and composition-stratified field
sets. Bar length is -log10 BH FDR. Over-representation used the tested mapped
gene universe; ranked panels are explicitly labeled separately.
File: `high_confidence_field_enrichment`.

**Figure S12. Overview of the classification results.** ROC-AUC, sensitivity and specificity with 95% intervals. Filled circles are
held-out folds in GSE44076 and open diamonds are other cohorts. Task A shows the macro-average of one class against the rest.
Task B in GSE44076 and GSE4107 is confounded: healthy samples were biopsies and adjacent samples were surgical. Matched collection in
GSE161023 is assumed, not recorded. Scores and cutoffs differ between rows, so the rows are not a ranking. Intervals are percentiles of donor, patient or class-stratified bootstraps, or exact (Clopper-Pearson) where a bootstrap has no width because the group contains no mixed result.
File: `evaluation_overview`.

**Figure S13. Held-out folds of every model.** Each point is the macro-F1 of one of 15 held-out folds (three repeats of
five donor-grouped folds) in GSE44076; bars are means. The folds share donors across repeats, so their spread is not a confidence
interval. Shading marks Task B, whose class is also the collection method. File: `evaluation_models_by_fold`.

**Figure S14. Task B under each confounding check.** Large markers are pooled held-out results and small points are single folds.
All rows remain confounded by collection method, because every healthy sample was a biopsy and every adjacent sample was surgical.
The dashed line is a model given demographics and no genes (macro-F1 0.626). Intervals for sensitivity and specificity are
exact (Clopper-Pearson) and treat the panel as fixed; none is given for macro-F1. File: `evaluation_task_b_confounding`.

**Figure S15. Task B scores in three cohorts.** One point per person; bars are medians. (A) Held-out probabilities in GSE44076.
(B) A four-gene refit in GSE4107. (C) A mean of within-sample ranks in GSE161023, for which no cutoff was set. A and B compare
biopsies with surgical samples and are confounded by collection method. The three scores are different quantities, so their levels cannot be
compared between panels. Intervals are percentiles of donor, patient or class-stratified bootstraps, or exact (Clopper-Pearson) where a bootstrap has no width because the group contains no mixed result. File: `evaluation_task_b_transfer`.

**Figure S16. Compact-panel selection for Tasks B and C.** Points show mean untouched
outer-fold macro-F1 and bars show outer-fold standard deviation for candidate
panel sizes. Panel size was selected only inside grouped inner CV using the
configured performance and Brier-loss tolerances. Files: `task_b_panel_size_performance`, `task_c_panel_size_performance`.

**Figure S17. Feature stability in Task C.** Feature frequency divides
by all 15 repeat-fold opportunities; strict stability requires frequency >=0.65
and sign consistency >=0.80. File: `stable_feature_coefficient_plot_task_c`.

**Figure S18. Task C in GSE41258.** The two-gene rank model with its cutoff locked in GSE44076, in 233 samples
from 190 patients. (A) ROC curve. (B) Precision-recall curve; the dashed line is the share of tumors. (C) Observed tumor fraction in
ten equal-width score bins, with exact intervals and the number of samples; the intervals ignore that some patients gave two samples.
(D) All scores. (E) Calls at the locked cutoff. Other intervals are 95% patient-cluster bootstrap intervals from 1,000 draws. File: `evaluation_task_c_external`.

**Figure S19. Sensitivity and specificity at every cutoff.** The same model in held-out GSE44076 samples (A) and in GSE41258 (B).
Markers show the cutoff of 0.41, locked in GSE44076, with 95% intervals. GSE41258 was not used to choose a cutoff,
and no better cutoff is proposed from it. File: `evaluation_threshold_transfer`.

**Figure S20. Nested permutation test.** Mean macro-F1 of the held-out folds after the labels were shuffled 1,000 times and the whole
nested selection was repeated. The line is the result with true labels. P = 0.000999 is the smallest value that 1,000 permutations can give.
For Task B the test shows that the classes differ, not why: collection method differs with them. File: `evaluation_permutation_null`.

**Figure S21. External patient-structure and signature-intersection sensitivity.**
The primary analysis (one array per patient and tissue) is compared with all arrays and with one array per
patient, all at the locked threshold of 0.41. The intersection identifies CEMIP, ETV4
as present on GPL96 and FOXQ1 as missing. No external result influenced
gene, representation, panel-size, or threshold selection. Files: `external_patient_structure_sensitivity`, `signature_intersection`.
