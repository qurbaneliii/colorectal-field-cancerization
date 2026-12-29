# Amendment to the IKUTA-DEG-03 plan

Written on 29 December 2026 before the gene tables were read. It extends
[HEADER_AND_DIRECTION_PLAN](HEADER_AND_DIRECTION_PLAN.md) and was first committed inside that file.

The workbook (SHA-256 `9533e980cc8d384f2a262e84878039acf4a30836a1f9e5748bea32a6e8b3e910`) was obtained from
EMBL-EBI BioStudies, record S-EPMC11546198. Its sheet titles, column names and the patient and sample tables
(S2 and S3) were inspected. No row of the gene tables S6–S10 was displayed. Two additions follow from that
inspection and are therefore not blind:

7. Count healthy and CRC donors with RNA-seq from normal mucosa at each biopsy site, excluding near-tumour
   samples. Report the Hanley–McNeil interval width at AUC 0.70 for the largest eligible set and for the
   sigmoid site named in the earlier protocol. Repeat for CRC donors whose tumour lies elsewhere.
8. Cross-tabulate hospital with diagnosis among RNA-seq donors and test whether both are estimable.
   Only aggregate counts are stored in this repository.
