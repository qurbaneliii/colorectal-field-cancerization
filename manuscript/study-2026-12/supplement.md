# Supplement

## Study flow and datasets

GSE44076 contains 246 arrays across 148 donors. The Task B endpoint uses 148 samples and Task C uses 196 samples. GSE41258 contains 390 arrays, of which 233 from 190 donors belong to the canonical retrospective test. The development group uses no GSE41258 outcomes. The assay roster for transport was selected in earlier work. The dataset registry records the sampling, expected endpoints and open verification requirements. GSE166427 is a SuperSeries containing the development data. GSE4107 repeats the acquisition contrast and serves as sensitivity evidence. GSE90627 can address within-case distance. GSE95132 can contribute biological sensitivity. JGAD000785 has no eligible donor count or verified coverage for the five-gene model. [Registry](../../reports/study_release/dataset_registry.csv) · [Analysis plan](../../reports/study_release/SAP.md)

## Processing and evaluation boundaries

```mermaid
flowchart LR
    A[Verified development CELs] --> B[Single-array PM ranks and quantiles]
    B --> C[Inner and outer donor-grouped training reference]
    C --> D[Panel, scaler, model and internal cutoff]
    A --> E[Joint cohort RMA and limma]
    B --> H[Prespecified two-gene transport refit]
    H --> F[Seal annotation, reference and numeric classifier]
    G[Unlabeled GSE41258 CEL roster] --> I[Single-array score]
    F --> I
    I --> J[Seal probabilities and decisions]
    K[External tissue outcomes] --> L[Verify and join by sample and donor]
    J --> L
    L --> M[Metrics and donor-cluster intervals]
```

The independent Task B design has a different endpoint and an unresolved assay gate. The diagram shows the executed Task C transport refit.

## Evidence tables

| Item | Evidence |
|---|---|
| Acquisition counts, tumor distance and positivity | [Design](../../reports/study_release/task_b_design.csv) · [Rank](../../reports/study_release/design_rank.json) |
| DE model counts and BH families | [Table S1](../../results/tables/table_3_unadjusted_and_adjusted_de_summary.csv) · [Full effects and confidence intervals](../../results/tables/supplementary_full_raw_cel_de_results.csv) |
| High-confidence and composition-adjusted genes | [Table S2](../../results/tables/final_high_confidence_field_signature.csv) |
| Frozen and rank development benchmark | [Table S3](evidence/development_summary.csv) · [Full conditional intervals](../../results/VERIFY-PM-01/development_intervals.csv) |
| Frozen interpolation minus rank with common donor draws | [Paired conditional estimates](../../results/PAIR-PM-01/paired_development.csv) |
| Grouped predictions, fold metrics, feature selection and thresholds | [Archive](../../results/DEV-PM-01) · [Frequency](../../results/VERIFY-PM-01/feature_stability.csv) |
| Transport summary, classification counts and calibration | [Table S4](evidence/transport_summary.csv) |
| Paired changes and descriptive bin calibration | [Table S5](evidence/paired_preprocessing_contrasts.csv) · [Table S6](evidence/transport_calibration_bins.csv) |
| Transport readout and independent numerical replay | [Score lineage](../../results/TRANSPORT-PM-01/scores.json) · [Replay](../../results/VERIFY-PM-01/replay.json) |
| Post-development QC restriction and demographic matching | [Subset estimates](../../results/VERIFY-PM-01/task_b_subsets.csv) · [SAP amendment](../../reports/study_release/SAP-amendment.md) |
| Historical null tests and panel sensitivity | [Null tables](../../results/metrics/group_preserving_permutation_tests.csv) · [Historical scope](../../reports/ai_audit/FINAL_EXECUTIVE_RESEARCH_REPORT.md) |

## Additional paired development inference

Both arms used the same median PM summarization and donor resamples. The frozen-minus-rank AUC difference was 0.00041 (conditional 95% CI 0.00000–0.00204) for Task B and −0.00031 (−0.00115–0.00000) for Task C. Frozen Task C Brier score exceeded the rank arm by 0.00351 (0.00040–0.00775), conditional on the two development procedures and stored predictions. All 2,000 draws were valid per task. The comparison accounts for common-case variation and does not quantify refitting or independent cohort variability.

## Comparisons with prior work

| Study or method | Contribution relative to that work |
|---|---|
| Sanz-Pamplona et al. 2014 | The same specimens anchor a reproducibility and prediction study that explicitly measures acquisition overlap. [Paper](https://doi.org/10.1186/1476-4598-13-46) |
| fRMA and SCAN | Established preprocessing methods motivate independent specimen scoring. The present method uses an explicit training quantile reference and simpler probe summarization and is benchmarked under a different numerical contract. [fRMA](https://doi.org/10.1093/biostatistics/kxp059) · [SCAN](https://doi.org/10.1016/j.ygeno.2012.08.003) |
| Sheffer et al. and GSE41258 | A previously studied archive enables retrospective discrimination, calibration and threshold transport evaluation on a canonical tumor–normal subset. [Paper](https://doi.org/10.1073/pnas.0902232106) |
| Ikuta et al. 2024 | Endoscopic step biopsies motivate the acquisition-matched protocol. Exact eligibility and compatible assay remain empirical prerequisites. [Paper](https://doi.org/10.1186/s12943-024-02159-9) |

## Reporting and review

The [reporting crosswalk](reporting.md) maps the manuscript and evidence to TRIPOD+AI, PROBAST+AI and relevant REMARK domains. The review should focus on procurement aliasing, selection of the transport operating point, interpretation of conditional intervals and calibration stability. Repository [execution evidence](../../reports/study_release/EXECUTION.md) records passed and outstanding gates.
