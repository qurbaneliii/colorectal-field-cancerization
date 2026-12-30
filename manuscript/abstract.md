# Abstract

## Background

Normal-looking mucosa near a colorectal cancer is reported to carry a molecular "field" signal.
Many public comparisons take cancer-patient mucosa from surgical specimens and healthy mucosa from
colonoscopy biopsies, so disease and collection method cannot be told apart. We asked how much
of the signal remains when collection method and bowel position are taken into account.

## Methods

We reprocessed GSE44076 (50 healthy donors, 98 patients with paired adjacent mucosa and tumor) and
measured how well collection-related genes alone separate healthy from adjacent mucosa. We then
searched public archives for cohorts in which collection method could not explain the
comparison. Two rank-based signatures were tested in four such comparisons: the GSE44076 field
signature and a tumor-direction signature learned only from surgical samples. Code, inputs and
eight primary tests were fixed before scoring, but the study was not preregistered and followed an
earlier classification analysis of GSE44076.

## Results

In GSE44076 a five-gene panel separated the groups almost perfectly (macro-F1 1.000, or 0.850
after adjustment for cell composition and demographics), but 24 handling-stress genes
did nearly as well (macro-F1 0.992). We found no open cohort comparing mucosa from patients with
active cancer and healthy donors collected by the same recorded method. One of eight primary tests
met the fixed criteria: mucosa next to the tumor was shifted toward the tumor profile compared with mucosa at least
20 cm away in 22 of 23 patients (GSE97689; Holm-adjusted P <0.001). The shift had the same
direction in 27 of 32 rectal cancer patients (GSE90627), but near samples in both cohorts also expressed more lower-bowel genes. With
position held constant the shift was +0.023 (0.007 to 0.038) in GSE97689 and
-0.022 (-0.056 to 0.013) in GSE90627. A classifier for a related adenoma/polyp endpoint fell from a
cross-validated ROC-AUC of 0.860 to 0.613 (0.312-0.887) in a new cohort.
A secondary tumor classifier ranked samples well in GSE41258 (ROC-AUC 0.983), but its fixed threshold and
probabilities did not transfer: specificity 0.558 (29 of 52 normal samples), calibration slope 2.62 and intercept -2.07.

## Conclusions

Collection method and bowel position can each produce what looks like a field signal in public colorectal
data. A gradient toward the tumor profile remained in one cohort after adjustment but was not
independently confirmed. These data neither establish nor exclude field cancerization, and they do not
support a mucosal test for cancer. Studies need the same collection method and matched bowel
segments in both groups.
