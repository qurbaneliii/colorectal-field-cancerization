# Results

## Cohort and raw-CEL audit

All 246 expected GSE44076 CEL files were reconciled to 50 healthy donors and 98
complete tumor-adjacent patient pairs. All 390 expected GSE41258 CEL files were
reconciled to metadata and GPL96. The external primary analysis included
233 canonical patient-tissue arrays from 190
patients; the patient identifier, tissue role, and exclusions remain available
for every row.

## Raw-array quality control

All-array pre/post-RMA densities replaced the previous single-array diagnostic.
arrayQualityMetrics completed for both cohorts and produced
21 and
21 retained report files,
respectively. It flagged 8/246 and
48/390 arrays on at least one criterion.
No array met two severe custom failure criteria, so no primary exclusion changed.
GSE41258 NUSE medians ranged from 0.979
to 1.113. The single custom-QC
borderline GSE44076 array was retained; excluding it changed U1 significant genes
from 1,580 to
1,584, with
the full comparison in `results/tables/qc_exclusion_sensitivity.csv`.

## Differential expression and covariate sensitivity

At FDR <0.05 and absolute log2 fold change >=0.5, U0 identified
1,662 adjacent-versus-healthy
genes, U1 identified 1,580,
and U2 identified 1,521.
All designs were full rank. The patient-fixed-effect tumor-versus-adjacent
contrast identified 4,502
genes. These contrasts describe cross-sectional group differences and paired
tumor differences; they do not establish temporal progression.

Evidence integration yielded 107 Tier 1 high-confidence and
1,547 Tier 2 provisional field-associated genes. The complete
gene-level table preserves adjusted estimates, subgroup direction, preprocessing
agreement, QC sensitivity, trajectory, composition status, and evidence score.

## Tissue composition and stress sensitivity

77/107 (72.0%) high-confidence
genes remained composition robust and 30 were composition
sensitive. MCP-counter scores differed most strongly for fibroblasts
(adjusted adjacent-minus-healthy 1.376)
and endothelial cells (0.360),
with BH FDR values 4.93e-22
and 2.83e-25.
This attenuation indicates substantial microenvironmental contribution but does
not distinguish altered cell abundance from altered expression within cells.
The curated set contained 24 genes, 24
were measured, and 3 overlapped Tier 1; 104 Tier 1
genes remained after removal. A further 14 were in Tier 2,
including FOS.

MCP-counter does not measure smooth muscle or enteric nerve. Adding scores for
both to the age, sex, and composition model left 66/107 Tier 1 genes
significant in the same direction, and adding the stress score left 62/107.
Array plate did not explain the contrast: 3 plates were balanced
across tissue classes, and 107/107 genes were
retained after plate adjustment.

## Biological enrichment

High-confidence upregulated genes were enriched for extracellular matrix
organization, ECM degradation, proteoglycans, collagen degradation, and
regulation of insulin-like growth-factor transport. Composition-robust and
composition-sensitive subsets both retained ECM themes, supporting a mixed
epithelial/microenvironmental interpretation. Provisional downregulated genes
were enriched for fatty-acid, organic-acid, and small-molecule catabolism,
whereas provisional upregulated genes included angiogenesis and cell-substrate
adhesion. The three-gene Task C panel produced exploratory hyaluronan-related
terms; these small-set results are descriptive, not mechanistic evidence.

## Internal predictive performance

Task A was supporting. The Elastic Net donor/patient-bootstrap median and
interval were 0.959 (0.929-0.982) for aggregated OOF macro-F1 and
0.995 (0.988-0.999) for multiclass ROC-AUC. Its conditional
permutation null tested tumor-versus-adjacent information and gave p=
0.0010.

Task B was primary. The nested panel policy selected a median of
5 genes and produced mean
outer-fold macro-F1 1.000 (fold SD
0.000). The final panel was
CLC, DYNC1H1, FOS, VIP, SNORA12. Donor-bootstrap medians and intervals for aggregated
repeated OOF predictions were ROC-AUC 1.000 (1.000-1.000),
macro-F1 1.000 (1.000-1.000),
Brier score 0.027 (0.023-0.031), and log loss
0.164 (0.153-0.178). Correct calls were 98/98 (exact 95% CI 0.963-1.000)
for adjacent-normal and 50/50 (exact 95% CI 0.929-1.000) for healthy samples. The group-level permutation p value was
0.0010.
4 of 5 panel genes met strict stability; SNORA12 did not and is labeled exploratory.

Simple acquisition proxies performed almost as well as the panel. The stress genes
alone gave macro-F1 0.992, ROC-AUC 0.997; depth markers gave
macro-F1 0.956, ROC-AUC 0.993; VIP alone gave macro-F1 0.977, ROC-AUC 0.998; and FOS
alone gave macro-F1 0.955, ROC-AUC 0.986. Random five-gene panels had a median macro-F1 of
0.756. The stress score was also higher in tumor than in healthy
mucosa (ROC-AUC 0.927), which is expected if it follows surgery.
A panel reselected in each fold without stress or MCP-counter marker genes still
gave macro-F1 1.000. These genes are therefore sufficient
for discrimination but not necessary.

The following sensitivities used the final panel, which was selected on all 148
donors, and are conditional on that selection. Task B remained strong after
age/sex/location residualization (macro-F1
0.977) and
in the age/sex-matched subset (1.000).
The demographics-only model reached macro-F1
0.626. By contrast,
composition-plus-demographic residualization reduced macro-F1 to
0.850
(ROC-AUC 0.939),
or 0.843 when the panel was reselected inside each residualized fold,
which is a central limitation and is consistent with a substantial stromal or
immune contribution to the classifier signal.

Task C was secondary. The nested policy selected a median of
3 genes and mean outer-fold
macro-F1 was 0.990 (fold SD
0.016). The final panel was
FOXQ1, CEMIP, ETV4. FOXQ1: strictly_stable_gene, selection frequency 1.000, sign consistency 1.000; CEMIP: strictly_stable_gene, selection frequency 1.000, sign consistency 1.000; ETV4: strictly_stable_gene, selection frequency 1.000, sign consistency 1.000. Patient-bootstrap medians and
intervals for aggregated OOF predictions were ROC-AUC
0.991 (0.963-1.000) and Brier score 0.021 (0.014-0.033).
Paired-permutation p=
0.0010.

## Locked threshold and external evaluation

The grouped GSE44076 rank-transport analysis, conditional on the full-development
signature and hyperparameters, selected threshold
0.41 with internal balanced accuracy
0.995; GSE41258 labels were not accessed.
The common platform universe contained 12,039 genes, but only
CEMIP, ETV4 of the three panel genes were present on GPL96.
Accordingly, external results refer to the separately serialized two-gene
transport refit.

In the primary external 233-array, 190-patient
estimand, ROC-AUC was 0.983, PR-AUC
0.994, macro-F1 0.828,
balanced accuracy 0.779, sensitivity
1.000, specificity
0.558, Brier score
0.053, and log loss
0.195. Patient-cluster 95% bootstrap intervals
were 0.957–1.000 for ROC-AUC,
0.755–0.889 for macro-F1, and
0.417–0.692 for specificity. Calibration
intercept was -2.066 and slope was
2.620. Thus ranking remained strong,
but the locked threshold produced incomplete specificity and non-ideal
calibration transport. Threshold 0.5 and one-array-per-patient results remain
labeled sensitivities rather than replacements for the primary estimand.

The two-gene model showed no clear advantage over single genes. Of the ten genes
that best separated GSE44076 tumors from adjacent tissue, 3 reached at least the
same external ROC-AUC. The others ranged down to
0.696, so internal separation did not guarantee transfer.

## Exploratory matched-collection check of Task B

In GSE161023 right-colon mucosa, with matched collection assumed, the locked Task B
panel signal was not shown. Between 106 patients with and 7 without colorectal cancer, ROC-AUC was
0.476 (95% bootstrap interval 0.261-0.709), below the
random-panel 95th percentile of 0.719. Without a 17-year-old control it was
0.388 (95% bootstrap interval 0.220-0.575). The 24 stress genes gave
0.652 (95% bootstrap interval 0.381-0.888). Of the Tier 1 genes, 69/107
changed in the GSE44076 direction (one-sided permutation p=0.280).
With 7 controls the check cannot exclude a moderate effect, so this result is neither
validation nor evidence that a field effect is absent.
