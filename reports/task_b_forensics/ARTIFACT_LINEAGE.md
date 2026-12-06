# Artifact lineage

```mermaid
flowchart LR
  GEO[Pinned GSE44076 CEL arrays] --> RMA[Joint RMA in R/02]
  RMA --> P[Historical cohort expression matrix]
  P --> CV[Grouped model search and compact panel selection]
  CV --> OOF[nested_panel_outer_predictions.csv]
  OOF --> AVG[Mean probabilities across repeats by donor]
  AVG --> FIG[Historical ROC, PR and calibration figure]
  GEO --> PM[Sample-local PM quantiles and summaries]
  PM --> F[Training-only reference, features and model]
  F --> D[Sequestered held-out model and calibration predictions]
  D --> A[Verified results and claims]
  OOF --> A
```

The figure producer is `scripts/build_publication_figures.py::internal_validation_figures`. The compact prediction producer is `scripts/run_compact_panel_analysis.py`. The baseline figure JSON exists in Git beginning at `d0cce43`. The pinned November `835263e` export supplies the underlying prediction file and its generation revision. The historical PNG's own generation timestamp is not established by the Git commit date. Paths and input hashes are preserved in the figure JSON and replay output. The complete per-output provenance and artifact inventories are in the prior study's [baseline inventory](../study_release/baseline/inventory.csv) and [hosted run index](../study_release/current-geo-runs.csv).
