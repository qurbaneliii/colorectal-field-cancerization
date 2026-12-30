# Details fixed before any CRC comparison was computed

The plan does not settle these points. They were chosen after reading the sample metadata, the matrix
layout and its overall value range, and before any expression value was compared between CRC groups.

1. "All included samples" means the 113 primary samples, for normalisation, probe choice and ranks.
2. Signal values below 1 are set to 1 before log2. The number is reported.
3. Genes are matched by Entrez ID, taken from the GSE44076 mapping table and the GEO annotation of GPL10558.
   A symbol is used only when the GSE44076 table has no ID. Probes assigned to several genes are dropped.
   This finds the same gene under a newer name. It is not a substitution.
4. Direction is the sign of the unadjusted GSE44076 adjacent-against-healthy difference (`u0_log2fc`).
   For a gene that is lower in adjacent tissue, one minus its percentile rank is used.
5. Percentile ranks are taken across all matched genes in a sample.
6. Random panels have as many genes as the measurable locked panel, are drawn from all matched genes, and are signed
   the same way.
7. The label permutation within batch uses 1,000 shuffles, seed 42. Its P value is one-sided (larger fraction).
8. Without the 17-year-old control, the normalised values are reused and that sample is left out.
9. Gate: XIST and RPS4Y1 must separate the two recorded sex codes. If not, the sample mapping is wrong and the
   analysis stops.
