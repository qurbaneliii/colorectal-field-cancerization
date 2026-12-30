# Raw-CEL versus processed-matrix sensitivity report

Raw-CEL RMA limma is the primary biological analysis. GEO deposited-matrix
Welch and paired-t results are retained only as a sensitivity analysis.

| comparison               | raw_model              |   shared_tested_genes |   pearson_log2fc_correlation |   spearman_rank_correlation |   sign_agreement_fraction |   top_100_gene_overlap |   raw_significant_genes |   deposited_significant_genes |   significant_gene_overlap |   materially_changed_genes | pathway_agreement                                    |
|:-------------------------|:-----------------------|----------------------:|-----------------------------:|----------------------------:|--------------------------:|-----------------------:|------------------------:|------------------------------:|---------------------------:|---------------------------:|:-----------------------------------------------------|
| adjacent_vs_healthy      | U0_unadjusted          |                 18490 |                     0.999986 |                    0.999942 |                  0.997188 |                     71 |                    1662 |                          1656 |                       1655 |                         60 | reported after raw enrichment; no mechanism inferred |
| tumor_vs_healthy         | U0_unadjusted          |                 18490 |                     0.999996 |                    0.999981 |                  0.99854  |                     59 |                    5003 |                          5003 |                       4993 |                         47 | reported after raw enrichment; no mechanism inferred |
| tumor_vs_adjacent_paired | P_patient_fixed_effect |                 18490 |                     0.999996 |                    0.999983 |                  0.997674 |                     99 |                    4502 |                          4503 |                       4496 |                         56 | reported after raw enrichment; no mechanism inferred |

Field-cancerization candidates additionally required sample-direction
consistency and deposited-matrix sign agreement. Concordance does not establish
causality, and conclusions that materially change are listed in
`results/tables/raw_vs_deposited_material_changes.csv`.
