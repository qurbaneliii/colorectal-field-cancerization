# Single-array preprocessing and transport of colorectal tissue transcriptomic scores

Qurbanəli Feyzullayev · Independent researcher

Corresponding author · qurbanelifeyzullayev@gmail.com

## Abstract

**Objective.** Quantify discrimination and score transport under single-array preprocessing, and examine what an acquisition-confounded colorectal mucosal cohort can support.

**Methods.** GSE44076 comprises 50 cancer-free colonoscopy controls and 98 colorectal cancer (CRC) patients with paired adjacent normal and tumor specimens. We used repeated nested donor-grouped cross-validation for de novo discovery from CEL files. We compared training-frozen PM quantile interpolation with median PM ranks, evaluated metadata, stress and composition controls, and performed fold-local composition residualization. In previously analyzed GSE41258, we evaluated a locked two-gene tumor–normal refit at the historical 0.41 cutoff. Specimen scoring and outcome evaluation ran as separate processes.

**Results.** For the GSE44076 adjacent-normal versus healthy endpoint, frozen preprocessing yielded donor ROC AUC 1.000 and balanced accuracy 0.995. The stress-only model yielded AUC 0.997 and fold-local composition residualization yielded AUC 0.887 (conditional 95% CI 0.830–0.939). Outcome and acquisition were aliased. In GSE41258 (233 specimens, 190 donors), the frozen L2 refit yielded AUC 0.983 (0.956–0.999), macro-F1 0.949 and specificity 0.885. The historical joint RMA L2 comparator yielded AUC 0.983 and specificity 0.615. The paired conditional specificity difference was 0.269 (0.151–0.386).

**Conclusions.** The retrospective benchmark found similar rank discrimination alongside a change in threshold performance. GSE44076 supports a contrast between the observed cohorts. A cancer-associated difference under common acquisition remains an open empirical question.

## Introduction

The original GSE44076 study described transcriptional differences in morphologically normal mucosa adjacent to colorectal tumors. Specimen procurement and processing can influence the same measurements as disease and tissue composition. Array-based prediction introduces a second design issue. Joint quantile normalization and multi-array summarization use the distribution of the submitted batch. A transport analysis can therefore obtain similar ordering with materially different probabilities or threshold decisions. We examined these two problems using the same development tissue series and a previously exposed external tumor–normal series. [Sanz-Pamplona et al.](https://doi.org/10.1186/1476-4598-13-46) · [Irizarry et al.](https://doi.org/10.1093/nar/gng015)

## Methods

**Cohorts and outcomes.** GSE44076 used GPL13667/HG-U219. Cancer-free controls underwent colonoscopy. Adjacent normal tissue came from the proximal tumor resection margin under a minimum 10 cm sampling rule. Case tissue and acquisition were completely aliased for Task B (98 versus 50 donors). Task C used the 98 paired tumor and adjacent-normal specimens per class. Task A, a three-class analysis, is exploratory and retained in the archived evidence. The transport analysis used GSE41258 GPL96/HG-U133A. Of 390 audited arrays, 233 canonical primary-tumor or normal-colon specimens remained (181 and 52 respectively). The retained specimen and donor counts reflect the previously exposed two-tissue endpoint. [GSE44076](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44076) · [GSE41258](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41258)

**Biological association.** Archived joint RMA results used limma. The paired design fitted patient fixed effects for Task C. The unpaired adjacent-normal contrast used separate BH-corrected gene families and historical age, sex, site, QC and composition sensitivities. Cohort-level biological contrasts and predictive feature panels use different estimands. [Ritchie et al.](https://doi.org/10.1093/nar/gkv007)

**Development preprocessing and prediction.** Each CEL underwent RMA background correction independently, with midpoint ranks of corrected perfect match intensities and median PM rank per manufacturer probeset. The frozen transform averaged the 4,097-point quantile functions of the training arrays. It applied log2 interpolation at the probe-set PM median and took the median across uniquely mapped probesets within a gene. The rank arm used the same probesets without frozen interpolation. In each of 15 outer partitions per task, four inner donor-grouped folds repeated reference construction, effect ranking, feature selection, scaling and model fitting. The prespecified search considered panel sizes 3 and 10, two penalty strengths and L2 or elastic net. Inner log loss selected the model, and balanced accuracy selected a cutoff from inner held-out scores. Fixed historical panels, metadata, stress and cell-population marker proxies were evaluated on the same outer partitions. The composition residualization arm estimated the projection on training specimens within each fold. These marker summaries are expression-derived proxies and may reflect processing.

**Retrospective transport.** A two-gene L2 refit used CEMIP and ETV4 with within-array ranks over the locked shared annotation universe. FOXQ1 was absent from the shared universe, making the historical three-gene model ineligible on GPL96. Training used 196 GSE44076 specimens. The 0.41 cutoff served as a historical operating point and had originally been selected for a different model. Archived joint RMA L2 and Elastic Net scores are shown separately. The fresh L2 scorer consumed only the sealed model bundle, public assay roster and CELs. Outcome joining verified the score manifest and the canonical specimen–donor pairings.

**Uncertainty.** Development metrics use repeat-averaged held-out scores, with repeat-averaged thresholds for hard decisions. The 1,000-resample conditional development intervals use stratified donors for Task B and clusters for Task C. Transport intervals use 2,000 donor-cluster draws. Archived paired differences use 1,000 common cluster draws. Fixed-prediction intervals condition on the fitted models and design. We estimated calibration-in-the-large by fitting an offset to score log odds. Slope estimation omitted draws with separation or unstable information. Public cohorts and outcomes were previously examined, which limits confirmatory interpretation.

## Results

The Task B design matrix containing an intercept, CRC status and surgical procurement had rank 2 of 3. In the archived paired limma analysis, 4,502 of 18,490 genes met BH FDR <0.05 and absolute log2 fold change ≥0.5. For adjacent normal versus healthy, 1,580 met those thresholds under age and sex adjustment. The historical triangulation identified 101 high-confidence genes, including 74 with composition-adjusted support. The five-gene predictive panel was CLC, DYNC1H1, FOS, VIP and SNORA12.

The independent verifier checked 4,140 numerical fold results from 11,652 predictions across 30 outer and 120 inner splits. In Task B, frozen and rank arms achieved AUCs of 1.000 and 0.9996. Stress-only and composition-only AUCs were 0.9973 and 0.9857. Removing the curated stress or composition gene lists preserved AUC 1.000, while residualizing on composition proxies reduced AUC to 0.8869. The age, sex and site model achieved AUC 0.6955. In Task C, the frozen arm achieved AUC 0.9995 and balanced accuracy 0.9898. The rank arm achieved AUC 0.9998 and balanced accuracy 0.9949. A post-development restriction to 44 demographic pairs gave Task B AUC 1.000, as did exclusion of one borderline QC array (147 remaining donors). Both restrictions retained complete outcome–acquisition aliasing. Full performance and selection frequencies appear in the Supplement.

| GSE41258 model at 0.41 | ROC AUC | AP | Macro-F1 | Sensitivity | Specificity | Brier |
|---|---:|---:|---:|---:|---:|---:|
| Frozen PM L2 | 0.9829 | 0.9936 | 0.9491 | 0.9890 | 0.8846 | 0.0276 |
| Joint RMA L2 (archived) | 0.9827 | 0.9935 | 0.8548 | 1.0000 | 0.6154 | 0.0494 |
| Joint RMA Elastic Net (archived) | 0.9829 | 0.9935 | 0.8282 | 1.0000 | 0.5577 | 0.0533 |

Frozen L2 classified 179 of 181 tumors and 46 of 52 normals correctly. The paired AUC difference versus joint RMA L2 was 0.00021 (−0.00405 to 0.00442). Conditional 95% intervals for specificity were 0.792–0.962 for the frozen L2 refit and 0.481–0.744 for the joint RMA L2 comparator. Calibration-in-the-large was −0.260 and −2.015 respectively. Slope estimates were sensitive to donor composition, with 2 of 2,000 frozen and 417 of 2,000 joint RMA L2 resamples lacking an accepted slope. Fresh and archived frozen probabilities agreed within 4.45 × 10⁻¹⁶ on all 233 specimens. A separate CEL scored alone, in a reordered batch and with different companions gave identical probabilities and decisions.

## Discussion

High discrimination for Task B persisted after filtering curated marker lists. Strong stress-only and composition-only discrimination and attenuation under residualization demonstrate that the contrast carries multiple correlated signals. Neither residualization nor covariate adjustment supplies the missing acquisition strata. The observed cohort contrast warrants investigation in histologically confirmed pretreatment sigmoid mucosa collected by endoscopic biopsy from cases and controls. Ikuta and colleagues provide a controlled-access lead. Donor eligibility and specimen distance require verification under the approved protocol. The reported TruSeq Stranded mRNA method enriches polyadenylated transcripts. It leaves quantification of the mature SNORA12 snoRNA and the array-to-sequencing score scale unverified. [Ikuta et al.](https://doi.org/10.1186/s12943-024-02159-9)

In the tumor–normal comparison, the L2 contrast held the classifier family and endpoint constant. Frozen preprocessing changed background-corrected probe summarization as well as normalization relative to joint RMA. The observed specificity difference therefore belongs to the entire preprocessing contrast. The rank-only development arm gives a narrower comparison under common probe summarization. Established fRMA and SCAN are relevant single-array methods. Comparison requires chip-specific support and reference provenance. [McCall et al.](https://doi.org/10.1093/biostatistics/kxp059) · [Piccolo et al.](https://doi.org/10.1016/j.ygeno.2012.08.003)

## Limitations

Task B disease status and acquisition have no within-cohort overlap. The source cohorts reflect selected clinical populations and use different arrays and case definitions. The transport cohort was previously analyzed, and its retained donor clusters represent a retrospective case mix. The operating point was inherited and has no clinical utility analysis. Many internal scores separate, which makes unpenalized calibration slopes fragile. Fixed-prediction resampling understates full-procedure and between-cohort uncertainty. Cross-study canonical donor identity in the public arrays rests on source study structure, available identifiers and CEL hash checks. Assay compatibility for a locked Task B prediction analysis remains unresolved.

## Data and code availability

Raw and deposited expression are available from GEO under GSE44076 and GSE41258. The study branch includes code, output hashes, grouped assignments, metrics, release figures and a runbook. The original historical TAR bytes remain unrecovered. Current GEO archives were verified under separate pins. No JGAD000785 restricted data were accessed. [GSE44076](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44076) · [GSE41258](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41258) · [Code and evidence](https://github.com/qurbaneliii/colorectal-field-cancerization/tree/study/integration)

## Ethics

This analysis uses publicly deposited data. The original GSE44076 publication describes ethics committee approval and informed consent for collection. Repository records do not include a new institutional ethics determination for this secondary analysis. A future restricted cohort requires a separate decision through its institutional and data-governance processes. [Original collection methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4023701/)

## Author contributions

Qurbanəli Feyzullayev is the sole author. He conceived and designed the study,
curated and processed the publicly available data, developed the analysis
software, performed the analyses and validation, prepared the figures and
tables, and wrote and revised the manuscript.

The approved public-posting statement in the historical manuscript applies to
that version. This study draft awaits author approval for submission.

## Funding

The author self-funded this study. No external funding was received.

## Conflicts of interest

The author declares no competing interests.

## Figure legends

![Specimen flow and discrimination benchmark](evidence/benchmark-v1.png)

**Figure 1.** GSE44076 specimen flow and procurement, donor-grouped development Task B AUC, and GSE41258 transport AUC and specificity. Intervals condition on the stored predictions. [Figure 1](evidence/benchmark-v1.pdf)

![Calibration and paired transport differences](evidence/calibration-v1.png)

**Figure 2.** Retrospective GSE41258 calibration by decile of the unit score scale and paired frozen-minus-joint RMA L2 differences. Marker size reflects bin occupancy. The diagonal indicates perfect descriptive calibration. [Figure 2](evidence/calibration-v1.pdf)

![Paired tumor versus adjacent-normal limma analysis](../../results/figures/paired_tumor_vs_adjacent_volcano.png)

**Figure 3.** Archived paired GSE44076 differential expression. Each point is a gene. Dashed lines mark BH FDR 0.05 and absolute log2 fold change 0.5. The full gene table includes confidence intervals. [Archived figure](../../results/figures/paired_tumor_vs_adjacent_volcano.pdf) · [Source data](../../results/tables/supplementary_full_raw_cel_de_results.csv)

## Supplement

See [Supplement](supplement.md) for the reproducibility record, complete result and checklist locations, and proposed independent validation gates.
