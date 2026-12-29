# Plan for CEL-HEADER-03 and IKUTA-DEG-03

Written on 29 December 2026 and committed before any CEL header was parsed and before the Ikuta
supplementary tables were opened. GSE44076 results were already known. The text of the Ikuta paper
had been read, including its numbers of differentially expressed genes, but no gene list.

## CEL-HEADER-03: is there an unexamined array-processing alias?

Earlier reports list scan date and batch as unavailable because GEO metadata omit them. The CEL files
may carry them. Read header fields only, from the pinned archive
`059abdaa76f731c9d1af116875bb60663fb875c296bbf01e353de48eeed0a030`.

1. Tabulate scan date and any plate or array barcode against tissue class for all 246 arrays.
2. For Task B, compute the rank of `[1, class, processing-group indicators]` and count processing
   groups that contain both classes.
3. Decision. If no processing group contains both classes, scanning is a further exact alias of
   class. If some do, the class contrast is estimable within those groups with respect to scanning
   only, and acquisition stays aliased.
4. If at least 10 donors of each class fall in mixed groups, compare class discrimination of the
   stored native out-of-fold score inside mixed groups. This uses existing scores and refits nothing.
5. Report what the fields are. Do not infer extraction, labelling or hybridisation batches from a
   scan date.

## IKUTA-DEG-03: do gene directions persist when both groups had endoscopic biopsies?

The paper states that all its specimens were collected endoscopically and frozen at once. Its
published tables compare normal mucosa of CRC patients with that of healthy controls by site and
stage. This is summary-level evidence. It cannot score, validate or calibrate any classifier.

1. Primary comparison. T2–4 CRC versus healthy, left-sided colorectum. Among genes listed there and
   tested in the GSE44076 age- and sex-adjusted adjacent-versus-healthy model, cross-tabulate signs.
   Report concordance, the concordance expected from the margins, and a two-sided Fisher exact test.
2. Secondary comparisons. The same table for right-sided colon, terminal ileum and Tis–T1 CRC,
   Holm-adjusted together. Sites are kept separate.
3. Field signature. Count the 101 high-confidence genes listed in the primary table and their sign
   agreement. No enrichment test: the published tables omit the tested gene universe.
4. Fixed genes. Report listing and direction for CLC, DYNC1H1, FOS, VIP, SNORA12, EGR1 and CCN1.
5. Reading. Concordance clearly above expectation supports some direction-consistent signal that
   does not need the biopsy-versus-resection contrast. Concordance at or below expectation counts
   against transport of the GSE44076 directions. Neither outcome identifies a cancer-specific effect:
   controls were colonoscopy patients at cancer centres, and age, sex, site and stage differ.
6. Absence from a published list is not evidence of no effect. The authors required an absolute log2
   fold change above 0.8 and FDR below 0.01, and removed genes associated with age or sex. Genes are
   correlated, so P values are descriptive.

## Amendment before the gene tables were read (29 December 2026)

The workbook (SHA-256 `9533e980cc8d384f2a262e84878039acf4a30836a1f9e5748bea32a6e8b3e910`) was obtained from
EMBL-EBI BioStudies, record S-EPMC11546198. Its sheet titles, column names and the patient and sample tables
(S2 and S3) were inspected. No row of the gene tables S6–S10 was displayed. Two additions follow from that
inspection and are therefore not blind:

7. Count healthy and CRC donors with RNA-seq from normal mucosa at each biopsy site, excluding near-tumour
   samples. Report the Hanley–McNeil interval width at AUC 0.70 for the largest eligible set and for the
   sigmoid site named in the earlier protocol. Repeat for CRC donors whose tumour lies elsewhere.
8. Cross-tabulate hospital with diagnosis among RNA-seq donors and test whether both are estimable.
   Only aggregate counts are stored in this repository.
