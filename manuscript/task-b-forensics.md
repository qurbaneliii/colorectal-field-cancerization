---
title: Task B prediction forensics in colorectal field cancerization
subtitle: Evidence addendum for a retrospective methods study
date: 6 December 2026
---

> **Addendum, 29 December 2026.** CEL headers show that hybridisation plates and scan dates are balanced by
> class. Training and held-out performance differ little, and a joint quantile reference changes no
> held-out call. Random five-gene panels have a median AUC of 0.81. Published endoscopic comparisons do not
> clearly support the GSE44076 gene directions. The conclusions below stand. Details are in the
> [version 2 report](../reports/task_b_forensics/FINAL_RESEARCH_V2_REPORT.md).

## Research question and prespecified decisions

Can perfect discrimination of CRC-associated and healthy normal colorectal mucosa be independently recovered, and which inferences survive donor grouping, leakage-resistant preprocessing and transfer? The primary prediction hypothesis was that the archived 1.000 AUC and average precision are real properties of the stored held-out scores. Secondary hypotheses concerned joint normalization, procurement, handling, cell composition and cutoff transfer. GSE4107 labels were previously exposed to the project. Its reanalysis evaluates an existing sensitivity comparator. The handling and spatial analyses are exploratory. [Analysis plan](../reports/task_b_forensics/STATISTICAL_ANALYSIS_PLAN.md) · [Hypotheses](../reports/task_b_forensics/SCIENTIFIC_HYPOTHESES.md)

## Clinical setting and cohort eligibility

The GSE44076 source study profiled tumor, histologically normal mucosa sampled surgically at least 10 cm from tumor, and cancer-free colonoscopy controls. The Task B endpoint compares 98 CRC-associated surgical samples with 50 healthy colonoscopy samples. The 98 within-patient tumor–normal pairs support a separate question. GSE4107 supports a retrospective four-gene sensitivity on a different platform. GSE37175 provides repeated normal-colon samples under controlled ex vivo delays. GSE90627 provides paired normal-mucosa locations within surgical rectal cancer specimens. No untouched cohort met the complete independence, assay and acquisition-overlap criteria. [GSE44076 source study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4023701/) · [GSE4107](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4107) · [Eligibility registry](../reports/task_b_forensics/DATASET_ELIGIBILITY_REGISTRY.csv)

## Methods

Two historical GitHub Actions exports were checksum-verified. Stored labels, donor identities, fold membership, probabilities, ROC, precision–recall and calibration data were internally reconciled. For the prospective single-array calculation within the retrospective evaluation, each CEL was reduced to probe statistics independently, followed by a quantile reference trained inside the relevant split. Fifteen outer splits contained held-out donor groups. Each calibration out-of-fold prediction was produced with training and regularization selection restricted to its calibration training subset. A penalized Platt mapping was fitted to those predictions before applying it to the outer-test donors. The error metrics used donor-mean predictions. Conditional donor bootstrap intervals keep the prediction procedure and observed cohort fixed, with sampling performed at the donor level.

For GSE4107, the four shared model genes, score rule and 0.50 threshold were kept fixed. Unlabelled scores were sealed before reconciling outcomes against the eligibility manifest. In the handling analysis, the ranked signature was derived from 14 paired normal surgical donors in GSE37175 and projected to shared within-array ranks without using Task B outcomes for derivation. The spatial analysis used 32 donors with paired 1 cm and proximal measurements and Holm correction across the declared available gene and score contrasts. [Protocol](../reports/task_b_forensics/RUNBOOK.md) · [Leakage controls](../reports/task_b_forensics/DATA_LEAKAGE_AUDIT.md)

## Verified findings

| Evidence | Evaluation | Result |
|---|---|---|
| Archived compact model | Donor-grouped GSE44076 with joint cohort normalization | Each outer fold and the donor mean had AUC and AP of 1.000. Brier score 0.02684; 50 true negatives and 98 true positives. |
| Training-reference model | Donor-grouped GSE44076 with fully nested tuning | Native AUC and AP 1.000. Brier score 0.00555 and log loss 0.03044. |
| Cross-fitted Platt | Same donors and outer splits as the native arm | AUC and AP 1.000. Brier score 0.00234 and log loss 0.01204. Paired log-loss change −0.01840 (conditional 95% CI −0.03211 to −0.00681). |
| Four-gene deposited-expression refit | Exposed external GSE4107 sensitivity, 12 CRC-associated and 10 healthy donors | AUC 0.99167, AP 0.99359, Brier score 0.54216. At 0.50, all 22 scores produced healthy calls and balanced accuracy was 0.50. |
| External handling signature | Paired GSE37175 derivation, projected to GSE44076 | AUC 0.630. Spearman correlation with the model score 0.378 overall and 0.439 within the CRC-associated group. |
| Spatial contrast | Paired GSE90627 proximal minus 1 cm | FOS mean within-donor rank difference −0.0466 (conditional 95% CI −0.0720 to −0.0213, Holm P=0.0158). Covered-gene score Holm P=0.118. |

Normalization and model fitting both changed between the archived and corrected analyses, so their absolute score losses are descriptive. The paired comparison of the native and Platt arms within the corrected pipeline supports improvement in conditional log loss. The Brier change interval includes zero. The exploratory external threshold curve does not define a new operating point.

![Figure 1. Acquisition counts, held-out calibration and GSE4107 score distribution](../results/TASK-B-FIGURES-02/task-b-diagnosis.png){width=6.5in}

![Figure 2. Archived and external discrimination versus loss of threshold transfer](../results/TASK-B-FIGURES-02/task-b-transport.png){width=6.5in}

![Figure 3. Training-size sensitivity and association with the independent handling signature](../results/TASK-B-FIGURES-02/task-b-robustness.png){width=6.5in}

## Identifiability and interpretation

The CRC-status and resection indicators are identical. The intercept, CRC and resection design has rank two. There are no observations of both outcomes under a common collection method. The source cohort estimates the association for the observed joint diagnosis and procurement conditions. Its design cannot allocate the association to these factors separately. Historical joint normalization exposed each array to the cohort distribution. Perfect donor ranking persisted after replacing this with training-only reference estimation. The evidence identifies neither a sample-level implementation error that could explain the ranking nor a disease-specific effect.

High discrimination from stress and cell-composition proxies, a reduced score after residualizing composition proxies, and concordance with the GSE37175 delay signature support several plausible contributors. Individual procurement effects and absolute cell fractions are unmeasured. FOS varied by location in GSE90627, and CLC lacked unambiguous probe coverage. These surgical within-case observations support spatial heterogeneity. A temporal or premalignant claim would require a different design. [Mechanism evidence](../reports/task_b_forensics/ROOT_CAUSE_ANALYSIS.md) · [Biological interpretation](../reports/task_b_forensics/BIOLOGICAL_INTERPRETATION.md)

## Reporting, availability and research-use boundary

The contribution is an independent prediction-level replay combined with a measurement of acquisition aliasing and threshold failure. The overall evidence category is an externally evaluated retrospective research model with transport limitations. The new cross-fitted model has internal evaluation only. An acquisition-matched cancer-specific contrast and an independent clinical operating point are unverified. Apply TRIPOD+AI to the prediction results, PROBAST+AI to the bias and applicability assessment, and STROBE to the retrospective observational comparison. Human peer review and author review remain pending. [Readiness and reporting](../reports/task_b_forensics/PUBLICATION_READINESS.md) · [Claim matrix](../reports/task_b_forensics/CLAIM_EVIDENCE_MATRIX.csv) · [Research model card](../reports/task_b_forensics/MODEL_CARD.md)

Public GEO accessions, exact executed revisions, archived fingerprints, fresh outputs and commands are indexed in the runbook and artifact manifest. The project's analysis code uses the MIT license. Source datasets and probe resources retain their own terms. [Runbook](../reports/task_b_forensics/RUNBOOK.md) · [Artifact manifest](../reports/task_b_forensics/ARTIFACT_MANIFEST.csv) · [License](../LICENSE)

## References and supplementary evidence

- Sanz-Pamplona and colleagues. Aberrant gene expression in mucosa adjacent to tumor reveals a molecular crosstalk in colon cancer. *Molecular Cancer*, 2014. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4023701/)
- Musella and colleagues. Effects of warm ischemic time on gene expression profiling in colorectal cancer tissues and normal mucosa. *PLOS ONE*, 2013. [Article](https://doi.org/10.1371/journal.pone.0053406)
- Guo and colleagues. Integrated transcriptomic analysis of distance-related field cancerization in rectal cancer patients. *Oncotarget*, 2017. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC5617410/)
- Verified benchmarks and source-level measures. [Preprocessing](../reports/task_b_forensics/PREPROCESSING_BENCHMARK.csv) · [Confounding](../reports/task_b_forensics/CONFOUNDING_EXPERIMENTS.csv) · [Model comparison](../reports/task_b_forensics/MODEL_BENCHMARK.csv) · [Robustness](../reports/task_b_forensics/ROBUSTNESS_REPORT.md)
