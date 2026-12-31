# Supplementary materials

This supplement gives the full methods and results of the first-stage analysis. In it, "field"
gene tiers are names for a surgical-versus-biopsy contrast and do not imply that a field effect was shown.
Figures S1 to S21 accompany it.

## Supplementary methods

### Cohort definitions

This retrospective secondary analysis used public Affymetrix data. GSE44076 on
GPL13667 contained 246 audited arrays: 50 healthy-donor mucosa, 98
adjacent-normal mucosa, and 98 tumors from the same 98 cancer patients [2].
Healthy donors received unique donor IDs; paired tumor and adjacent samples
shared patient IDs. GSE41258 on GPL96 contained 390 deposited arrays [20]. The
external endpoint retained one canonical sample per patient and tissue after
excluding non-primary lesions and designated technical replicates, yielding
233 arrays from 190 patients (52
normal-colon and 181 primary-tumor
arrays); 43 patients contributed both tissues. No cross-platform
normalization or pooled fitting was performed.

### Raw-data audit, preprocessing, and quality control

CEL membership was reconciled to GEO accessions and platform CDFs before
analysis. GSE44076 was processed with the `oligo` route appropriate to HG-U219;
GSE41258 used the `affy` route appropriate to HG-U133A. Each cohort was
background corrected, quantile normalized, and summarized independently using
robust multi-array average [8]. Probe sets were mapped to gene symbols using
platform-specific annotation; ambiguous mappings and collapse rules are retained
in supplementary mapping tables.

Quality assessment comprised pre/post-RMA all-array density distributions,
boxplots, relative log expression, MA diagnostics, PCA, sample correlations,
hierarchical clustering, robust sample median/IQR diagnostics, and executed
arrayQualityMetrics reports [27]. For GPL96, probe-level models supplied NUSE;
no surrogate NUSE was generated for the oligo platform. A sample could be
excluded only after at least two independent severe custom technical failures;
PCA separation alone was never sufficient. Borderline arrays remained in the
primary analysis and were removed only in a labeled sensitivity analysis.

### Differential expression and field-gene evidence

Gene-wise linear models were fit with limma empirical Bayes moderation [9]. For
adjacent-normal versus healthy tissue, U0 included tissue only, U1 included
tissue, continuous age, and sex, and U2 additionally included left/right
location. Stage was not added because it is structurally undefined for healthy
donors. The paired tumor-versus-adjacent model used patient fixed effects and a
tissue coefficient. All design matrices and coefficient names were audited for
full rank. P values were adjusted by the Benjamini-Hochberg procedure [10]; the
main reporting threshold was FDR <0.05 and absolute log2 fold change >=0.5.

Tier 1 high-confidence field genes required strong U1 evidence (FDR <0.01 and
absolute adjusted log2 fold change >=1), consistent U0/U1 direction, U2 support,
at least 80% sample-direction consistency, deposited-matrix support, QC-exclusion
robustness, consistent direction in adequately represented age/sex/location
strata, and a field-compatible three-group trajectory. Tier 2 genes were labeled
provisional. Model coefficients did not define biological evidence tiers.

### Composition, stress, and enrichment sensitivity

MCP-counter 1.2.0 estimated eight immune and two stromal population scores from
human gene symbols [28, 29]. The U3 sensitivity model added two composition principal
components learned from these scores. Genes retaining significance and direction
were called composition robust; attenuation was reported rather than interpreted
as proof of cell-intrinsic or cell-extrinsic causality. A 24-gene literature-based
immediate-early/stress set [15] was audited against measured symbols and removed
in a sensitivity enrichment analysis.

GO Biological Process and Reactome analyses used `clusterProfiler` [30] and the
Reactome knowledgebase [31]. Over-representation analyses used the tested mapped
gene universe, direction-specific gene sets, and BH correction. Ranked analyses
used signed limma statistics. Redundant GO terms were reduced by semantic
similarity; every output records the set, direction, database, universe, and
analysis type.

### Post hoc acquisition-proxy analysis

After the primary results were known, we tested whether plausible markers of
specimen collection carry the Task B signal. Fixed-feature logistic models used
the same grouped outer splits. Predictors were the 24 stress genes, 16 smooth-muscle
and enteric-neural markers of bowel-wall depth, each panel gene alone, and 200
random panels of equal size. Marker scores were also compared with tumor, which is
a surgical specimen. Tier 1 genes were re-tested after adding depth and stress scores
to the composition model by ordinary least squares. For Task C, single genes were
ranked on GSE44076 and scored once on GSE41258. These analyses were exploratory,
and no model or threshold was changed because of them. Array plates were read
from the CEL headers.

### Exploratory matched-collection check

GSE161023 [6] contains Illumina HumanHT-12 v4 profiles of normal mucosa from patients with
and without colorectal cancer. A written plan fixed the samples, score, statistic
and decision rule after the GSE44076 results were known and, by the author's account,
before any GSE161023 expression value was opened. It was not registered. Open details were fixed and hashed before the CRC
comparison. Only right-colon samples with known cancer status were used, because a
related preprint describes sampling by surgical stripping of resected specimens or by rectal
biopsy [5]. Collection method is not recorded per sample, so matching is
assumed. The score was the mean within-sample percentile rank of the locked panel
genes, signed by their GSE44076 direction, with no refitting and no threshold.
A signal required a stratified bootstrap interval above 0.5 and an ROC-AUC above the 95th
percentile of 1,000 random panels. Tier 1 directions were compared with labels permuted within batch
after adjustment for age, sex, and batch.

### Predictive modeling and internal validation

In the first stage, Task B (healthy versus adjacent-normal) was the primary predictive endpoint;
Task C (tumor versus adjacent-normal) was secondary; Task A was supporting.
Elastic Net logistic regression [11] was designated as the primary interpretable model,
with calibrated linear SVM and random forest comparators. All scaling, variance
filtering, univariate selection, residualization, hyperparameter tuning, feature
ranking, and compact-panel selection occurred within training partitions for
the nested CV analyses. RMA normalized and summarized each entire cohort before
splitting. Internal estimates therefore describe cohort-processed expression
and do not estimate performance after frozen-reference preprocessing of a new
array. For the SVM comparator, variance filtering, supervised selection and
scaling were refitted separately inside each group-disjoint calibration training
partition. Sigmoid calibration used the corresponding held-out groups. Every
fitted classifier weighted the classes inversely to their size.

Internal performance used three deterministic repetitions of five-fold outer
cross-validation with donor/patient groups kept intact. Four-fold grouped inner
cross-validation selected hyperparameters and panel size from candidates 3, 5,
10, 15, and 20 plus the fold-specific nonzero model. The smallest panel within
the configured macro-F1 tolerance, balanced-accuracy floor, and Brier-loss limit
was selected. Outer-fold means and variability describe model-building-policy
performance; patient/donor bootstrap intervals of sample-aggregated repeated OOF
predictions describe a separate estimand. These intervals are conditional on the
fitted models. They have no width when no error occurs, so counts with exact
Clopper-Pearson 95% intervals are given for per-class recall, with each donor counted once.
No interval covers confounding or transport to a new cohort. Calibration was assessed with curves,
Brier score, log loss, intercept, and slope where estimable [32].

Stability used all repeat-fold opportunities in its denominator. A gene was
strictly stable only with selection frequency >=0.65 and sign consistency >=0.80;
compact-consensus and exploratory labels were reported separately. Null tests
were task-specific: Task A held healthy labels fixed while permuting the
tumor/adjacent component, Task B permuted group-level healthy/adjacent labels,
and Task C exchanged tumor/adjacent labels within patients. Each used 1,000
permutations of one model: an Elastic Net on one set of five outer folds, with
the most frequent hyperparameters from the observed-label nested analysis. Folds
and hyperparameters were not chosen again for permuted labels, and no compact
panel was selected. These p values therefore do not test the nested panel
policy, and reusing choices made with the observed labels can make them too small.
A second test for Tasks B and C therefore repeated the whole nested policy for each of
1,000 permutations: outer folds, tuning, gene ranking, panel-size selection and
refitting. Its number of permutations was fixed before the run.

### Locked Task C threshold and external evaluation

The Task C panel and probability threshold were derived without GSE41258 labels.
Within-sample percentile ranks were computed over the label-independent common
gene universe. Repeated grouped GSE44076 OOF probabilities used a signature and
hyperparameters previously selected on all development samples. Scores were
averaged across repeats by sample. The development threshold maximized balanced
accuracy on these same scores, with ties
resolved toward 0.5 and then the lower threshold. Because FOXQ1 was
absent from GPL96, the exact three-gene serialized primary model was not directly
transportable. A distinct two-gene refit using CEMIP, ETV4 and
GSE44076 outcomes was serialized and labeled as a transport refit. External
labels were used for evaluation of the locked model and threshold.

This analysis was not preregistered. GSE41258 had already been analyzed in an
earlier version of this work, with one array per patient and a threshold of 0.5.
The current external estimand, threshold rule, panel-size candidates, and Tier 1
rule were set after those results existed. The primary estimand used
all canonical patient-tissue rows and patient-cluster bootstrap intervals (1,000
replicates); one-array-per-patient and threshold 0.5 were sensitivities.

## Supplementary results

### Cohort and raw-CEL audit

All 246 expected GSE44076 CEL files were reconciled to 50 healthy donors and 98
complete tumor-adjacent patient pairs. All 390 expected GSE41258 CEL files were
reconciled to metadata and GPL96. The external primary analysis included
233 canonical patient-tissue arrays from 190
patients; the patient identifier, tissue role, and exclusions remain available
for every row.

### Raw-array quality control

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

### Differential expression and covariate sensitivity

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

### Tissue composition and stress sensitivity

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

### Biological enrichment

High-confidence upregulated genes were enriched for extracellular matrix
organization, ECM degradation, proteoglycans, collagen degradation, and
regulation of insulin-like growth-factor transport. Composition-robust and
composition-sensitive subsets both retained ECM themes, supporting a mixed
epithelial/microenvironmental interpretation. Provisional downregulated genes
were enriched for fatty-acid, organic-acid, and small-molecule catabolism,
whereas provisional upregulated genes included angiogenesis and cell-substrate
adhesion. The three-gene Task C panel produced exploratory hyaluronan-related
terms; these small-set results are descriptive, not mechanistic evidence.

### Internal predictive performance

Task A was supporting. The Elastic Net donor/patient-bootstrap median and
interval were 0.959 (0.929-0.982) for aggregated OOF macro-F1 and
0.995 (0.988-0.999) for multiclass ROC-AUC.

Task B was primary in the first stage and is now a retired predictor, kept as a negative benchmark. The nested panel policy selected a median of
5 genes and produced mean
outer-fold macro-F1 1.000 (fold SD
0.000). The final panel was
CLC, DYNC1H1, FOS, VIP, SNORA12. After averaging the three repeats, so that each donor counts once, correct
calls were 98/98 (exact 95% CI 0.963-1.000) for adjacent-normal and
50/50 (exact 95% CI 0.929-1.000) for healthy samples. ROC-AUC was also
1.000. No bootstrap interval is given for these values, because resampling
error-free predictions cannot show any variation. Donor-bootstrap medians and
intervals were 0.027 (0.023-0.031) for the Brier score and
0.164 (0.153-0.178) for log loss. These intervals treat the fitted models as fixed. They do not cover confounding by collection method or transport to a new cohort.
With the final panel held fixed, macro-F1 was 0.850 after composition and demographic adjustment.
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
FOXQ1, CEMIP, ETV4. FOXQ1: strictly stable, selection frequency 1.000, sign consistency 1.000; CEMIP: strictly stable, selection frequency 1.000, sign consistency 1.000; ETV4: strictly stable, selection frequency 1.000, sign consistency 1.000. Patient-bootstrap medians and
intervals for aggregated OOF predictions were ROC-AUC
0.991 (0.963-1.000) and Brier score 0.021 (0.014-0.033). Correct calls were
97/98 (exact 95% CI 0.944-1.000) for tumor and 98/98 (exact 95% CI 0.963-1.000) for adjacent-normal samples.

### Label permutation of a fixed-setting Elastic Net

This test used an Elastic Net with hyperparameters taken from the observed-label
analysis, not the compact panels above. Mean outer-fold macro-F1 was
0.993 observed against a null mean of 0.488 (95th percentile 0.575) for Task B,
0.989 observed against a null mean of 0.495 (95th percentile 0.586) for Task C and
0.943 observed against a null mean of 0.664 (95th percentile 0.714) for Task A, whose null permuted only tumor and
adjacent labels. No permutation reached the observed score, so each p value is 0.001, the
smallest value that 1,000 permutations can give. For Task B this shows an association with the class label,
which is also the collection method.

### Label permutation of the full nested panel procedure

This test applies to the compact panels above. Mean outer-fold macro-F1 was
1.000 observed against a null mean of 0.493 (95th percentile 0.564, highest 0.628) for Task B and
0.990 observed against a null mean of 0.496 (95th percentile 0.565, highest 0.632) for Task C.
No permutation reached the observed score, so each p value is 0.000999, the smallest value that
1,000 permutations can give. The Task B label is also the collection method, so this result shows
an association with that label. It cannot separate cancer from collection and does not validate Task B.
Task A was not tested in this way.

### Locked threshold and external evaluation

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
calibration transport. Threshold 0.5 (specificity 0.712), one array per patient and
single-array preprocessing (specificity 0.885) are sensitivity
analyses and do not replace the primary estimand. GSE41258 was not used to choose a
threshold or to recalibrate the model. A protocol for doing so in a new cohort is in
`reports/task_c_recalibration_protocol.md`.

The two-gene model showed no clear advantage over single genes. Of the ten genes
that best separated GSE44076 tumors from adjacent tissue, 3 reached at least the
same external ROC-AUC. The others ranged down to
0.696, so internal separation did not guarantee transfer.

### Exploratory matched-collection check of Task B

In GSE161023 right-colon mucosa, with matched collection assumed, the locked Task B
panel signal was not shown. Between 106 patients with and 7 without colorectal cancer, ROC-AUC was
0.476 (95% bootstrap interval 0.261-0.709), below the
random-panel 95th percentile of 0.719. Without a 17-year-old control it was
0.388 (95% bootstrap interval 0.220-0.575). The 24 stress genes gave
0.652 (95% bootstrap interval 0.381-0.888). Of the Tier 1 genes, 69/107
changed in the GSE44076 direction (one-sided permutation p=0.280).
With 7 controls the check cannot exclude a moderate effect, so this result is neither
validation nor evidence that a field effect is absent.

### Expression-route sensitivity

In the separately pinned current-GEO expression sensitivity, the same
panel, probe mapping and evaluation patients were used for both expression
routes. At the common 0.41 cutoff, specificity
was 0.558 with raw-CEL RMA and
0.942 with GEO-deposited expression.
ROC-AUC was 0.983 and
0.986, respectively. The calibration intercept
and slope were -2.066 and
2.620 for raw RMA, and
1.372 and
1.420 for deposited expression.
The comparison changes the expression route in both cohorts and cannot isolate
a single normalization step. The cutoff was fixed using GSE44076.

## Supplementary files

Supplementary data include complete sample metadata; exclusion logs; CEL archive
and platform audits; probe-to-gene mappings; full U0/U1/U2/QC and paired limma
results; evidence tiers; composition and stress sensitivity; GO/Reactome and
ranked enrichment outputs; feature stability; fold-level performance;
acquisition-proxy and single-gene baselines; the GSE161023 plan, scores and results;
the second-stage cohort registry, protocol, per-donor scores, comparison tables and post hoc checks; task-specific permutation tests; threshold provenance; external
patient-tissue structure, predictions, and patient-cluster bootstrap intervals;
model cards; and a SHA-256 artifact manifest. Fold assignments, internal
out-of-fold predictions, fold-level hyperparameters, serialized models, and raw
and intermediate matrices are not committed. The documented workflow recreates them.
