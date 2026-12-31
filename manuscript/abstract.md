# Abstract

## Background

Normal-looking mucosa near a colorectal cancer is reported to carry a molecular "field" signal. Many public
comparisons take cancer-patient mucosa from surgical specimens and healthy mucosa from biopsies, so
disease and collection method cannot be told apart. We asked how much of the signal remains when
collection method and bowel position are considered.

## Methods

We reanalyzed GSE44076 (50 healthy donors, 98 patients) and measured how well collection-related genes
alone separate healthy from adjacent mucosa. We then tested two rank-based signatures in four public
comparisons that collection method could not explain. Eight primary tests were fixed before scoring, but the
study was not preregistered.

## Results

In GSE44076 a five-gene panel separated the groups almost perfectly (macro-F1 1.000, or 0.850
after adjustment for cell composition and demographics), but 24 handling-stress genes did
nearly as well (0.992). In GSE161023 the panel gave a ROC-AUC of 0.476
(0.261 to 0.709) with only seven controls without colorectal cancer, which is inconclusive. One of eight primary tests met
its criteria: mucosa next to the tumor was shifted toward the tumor profile in 22 of 23 patients
(GSE97689). With bowel position held constant the shift was +0.023 (0.007 to 0.038) there, but
-0.022 (-0.056 to 0.013) in GSE90627. A secondary tumor classifier ranked samples well in GSE41258
(ROC-AUC 0.983), but its fixed threshold and probabilities did not transfer: specificity 0.558 (29 of 52 normal samples), calibration slope 2.62 and intercept -2.07.

## Conclusions

Collection method and bowel position can each produce what looks like a field signal. A gradient toward
the tumor profile remained in one cohort but was not independently confirmed. These data neither
establish nor exclude field cancerization and do not support a mucosal test for cancer. Studies need the
same collection method and matched bowel segments in both groups.
