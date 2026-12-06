# Established single-array assay feasibility

Package catalogs and sources were examined against Bioconductor 3.21. Neither package was used to generate a comparative result in this study.

| Comparator | HG-U219 | HG-U133A | Execution decision |
|---|---|---|---|
| fRMA | A manufacturer probe package exists, while the 3.21 annotation catalog has no HG-U219 fRMA reference vector package | hgu133afrmavecs 1.5.0, GPL ≥2, is available | Cross-platform comparison BLOCKED by the lack of a comparable locked development reference and unaudited reference-training cohort overlap. An HG-U133A-only assay check would answer a different question. |
| SCAN.UPC 2.50.0, MIT | pd.hg.u219 3.12.0 and hgu219probe 2.18.0 are cataloged | pd.hg.u133a 3.12.0 and hgu133aprobe 2.18.0 are cataloged | NOT RUN. Source inspection verified the oligo CEL entry point and probe-sequence model. Exact SCAN package routing, sequence alignment to PM coordinates and finite output for both chip types still require real-CEL acceptance. |

SCAN estimates sequence-dependent nuisance effects per array. fRMA depends on chip-specific learned parameters. The current PM comparator uses development-fitted quantile grids and frozen annotation. The rank-only comparison holds probeset summarization fixed and removes the target interpolation. Joint RMA and the frozen PM method differ at both normalization and summarization.

[Bioconductor 3.21 annotation catalog](https://bioconductor.org/packages/3.21/data/annotation/src/contrib/PACKAGES.gz) · [SCAN.UPC source](https://bioconductor.org/packages/3.21/bioc/src/contrib/SCAN.UPC_2.50.0.tar.gz) · [fRMA](https://pmc.ncbi.nlm.nih.gov/articles/PMC2830579/) · [SCAN](https://pubmed.ncbi.nlm.nih.gov/22959562/)
