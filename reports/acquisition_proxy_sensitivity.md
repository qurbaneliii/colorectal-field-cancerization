# Acquisition proxy sensitivity

Post hoc analysis added by the independent audit. It informs interpretation only.
No panel, hyperparameter, endpoint or threshold depends on it.

Healthy samples are colonoscopy biopsies. Adjacent-normal samples are surgical
margins. The tests below ask whether genes that respond to handling, or that mark
deeper layers of the bowel wall, carry the same signal as the Task B panel.
Task B panel genes on the handling-stress list: FOS.

## Marker scores by tissue

| marker_set      |   measured_genes |   mean_z_healthy |   mean_z_adjacent_normal |   mean_z_tumor |   auc_adjacent_normal_vs_healthy |   auc_tumor_vs_healthy |   auc_adjacent_normal_vs_tumor |
|:----------------|-----------------:|-----------------:|-------------------------:|---------------:|---------------------------------:|-----------------------:|-------------------------------:|
| handling_stress |               24 |           -0.76  |                    0.313 |          0.075 |                            0.991 |                  0.927 |                          0.642 |
| enteric_neural  |                8 |           -0.457 |                    0.824 |         -0.592 |                            0.989 |                  0.213 |                          0.975 |
| smooth_muscle   |                8 |           -0.469 |                    0.698 |         -0.459 |                            0.942 |                  0.443 |                          0.908 |

Tumors are surgical specimens too. A handling score raised in both surgical
tissues follows collection rather than adjacent mucosa alone. Tumor biology can
also raise these genes, so this is supporting evidence and not proof.

## Task B baselines

| predictor                                   |   genes |   roc_auc |   f1_macro |   sensitivity |   specificity |
|:--------------------------------------------|--------:|----------:|-----------:|--------------:|--------------:|
| single_gene:CLC                             |       1 |     0.972 |      0.925 |         0.939 |          0.92 |
| single_gene:DYNC1H1                         |       1 |     0.994 |      0.97  |         0.98  |          0.96 |
| single_gene:FOS                             |       1 |     0.986 |      0.955 |         0.959 |          0.96 |
| single_gene:VIP                             |       1 |     0.998 |      0.977 |         0.99  |          0.96 |
| single_gene:SNORA12                         |       1 |     0.982 |      0.94  |         0.949 |          0.94 |
| handling_stress_genes                       |      24 |     0.997 |      0.992 |         1     |          0.98 |
| sampling_depth_genes                        |      16 |     0.993 |      0.956 |         0.949 |          0.98 |
| random_5_gene_panels_median_of_200          |       5 |     0.842 |      0.756 |         0.76  |          0.8  |
| random_5_gene_panels_95th_percentile_of_200 |       5 |     0.975 |      0.917 |         0.918 |          0.96 |

## High-confidence signature

| model                            |   significant_genes |   high_confidence_retained |   median_absolute_effect |
|:---------------------------------|--------------------:|---------------------------:|-------------------------:|
| age_sex                          |                1579 |                        107 |                    1.276 |
| age_sex_plate                    |                1583 |                        107 |                    1.279 |
| age_sex_composition              |                1078 |                         77 |                    0.689 |
| age_sex_composition_depth        |                1106 |                         66 |                    0.61  |
| age_sex_composition_depth_stress |                1003 |                         62 |                    0.628 |

## Task C single genes

|   development_rank | gene_symbol   | direction     |   development_roc_auc |   external_roc_auc |
|-------------------:|:--------------|:--------------|----------------------:|-------------------:|
|                  1 | PACC1         | up_in_tumor   |                 1     |              0.696 |
|                  2 | NKRF          | up_in_tumor   |                 0.999 |              0.922 |
|                  3 | PPP2R3A       | down_in_tumor |                 0.999 |              0.948 |
|                  4 | WNT2          | up_in_tumor   |                 0.999 |              0.937 |
|                  5 | CEMIP         | up_in_tumor   |                 0.999 |              0.97  |
|                  6 | SMYD2         | up_in_tumor   |                 0.999 |              0.84  |
|                  7 | ENC1          | up_in_tumor   |                 0.998 |              0.983 |
|                  8 | CDH3          | up_in_tumor   |                 0.998 |              0.984 |
|                  9 | PPM1H         | up_in_tumor   |                 0.998 |              0.954 |
|                 10 | UGP2          | down_in_tumor |                 0.998 |              0.989 |

The plate model uses the array-plate barcode stored in the CEL headers. Plates
are balanced across tissue classes, so array batch does not explain the contrast.
It says nothing about collection method, which has no overlap between classes.

Muscle and nerve markers were chosen by the auditor after the panel was known.
Adjusting for them can also remove real biology.
