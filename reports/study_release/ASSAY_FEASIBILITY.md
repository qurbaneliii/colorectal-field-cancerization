# Established single-array assay feasibility

Package catalogs and sources were examined against Bioconductor 3.21. Neither package was used to generate a comparative result in this study.

| Comparator | HG-U219 | HG-U133A | Execution decision |
|---|---|---|---|
| fRMA | A manufacturer probe package exists, while the 3.21 annotation catalog has no HG-U219 fRMA reference vector package | hgu133afrmavecs 1.5.0, GPL ≥2, is available | Cross-platform comparison BLOCKED by the lack of a comparable locked development reference and unaudited reference-training cohort overlap. An HG-U133A-only assay check would answer a different question. |
| SCAN.UPC 2.50.0, MIT | pd.hg.u219 3.12.0 and hgu219probe 2.18.0 are cataloged | pd.hg.u133a 3.12.0 and hgu133aprobe 2.18.0 are cataloged | Sequence-coordinate preflight PASS. SCAN normalization NOT RUN. Both native designs package unique 25-mer PM sequences in the same coordinate order as their SQLite PM probes. Finite output and model comparability still require real-CEL acceptance. |

SCAN identifies PM probes with width 25 through the oligo pmSequence entry point. The package archive audit verified 548,517 HG-U219 and 247,965 HG-U133A sequences against their corresponding SQLite feature IDs. [Sequence evidence](scan_sequence_preflight.json)

SCAN estimates sequence-dependent nuisance effects per array. fRMA depends on chip-specific learned parameters. The current PM comparator uses development-fitted quantile grids and frozen annotation. The rank-only comparison holds probeset summarization fixed and removes the target interpolation. Joint RMA and the frozen PM method differ at both normalization and summarization.

[Bioconductor 3.21 annotation catalog](https://bioconductor.org/packages/3.21/data/annotation/src/contrib/PACKAGES.gz) · [SCAN.UPC source](https://bioconductor.org/packages/3.21/bioc/src/contrib/SCAN.UPC_2.50.0.tar.gz) · [fRMA](https://pmc.ncbi.nlm.nih.gov/articles/PMC2830579/) · [SCAN](https://pubmed.ncbi.nlm.nih.gov/22959562/)

## Independent Task B assay gate

The Ikuta methods specify TruSeq Stranded mRNA and paired-end NovaSeq 6000. Illumina's workflow enriches polyadenylated RNA using oligo-dT. The historical array feature SNORA12 (NCBI Gene 677800) is an H/ACA snoRNA. A gene name in an RNA-seq annotation does not establish quantification of the mature snoRNA, distinguish homologous loci or reproduce an array feature scale. The exact historical model remains **BLOCKED** because mature SNORA12 coverage, strand-aware quantification, compatible score scale and the ordered rank universe are unverified. It would be incorrect to report zero expression or drop the feature based on this kit description. A separate prelocked assay bridge would have to use development or bridge data outside the restricted confirmatory cohort. The public package registry and checked mappings support the two array panels only. [Ikuta methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11546198/) · [Illumina reference](https://www.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseq-stranded-mrna-workflow/truseq-stranded-mrna-workflow-reference-1000000040498-00.pdf) · [SNORA12](https://www.ncbi.nlm.nih.gov/gene/677800) · [Array mappings](panel_coverage.csv)

A December public-source refresh identified GSE84984, GSE292858 and HRA018980 as additional within-case or tumor–normal comparison material. Their source designs have no cancer-free arm and establish no eligible independent Task B donor count. The GSE84984 near-tumor surgical specimens also miss the distance and procedure gates. [GSE84984](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84984) · [GSE292858](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292858) · [HRA018980 study](https://doi.org/10.1007/s10142-026-02066-w)
