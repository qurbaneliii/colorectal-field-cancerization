# Results

## Disease and collection method are inseparable in GSE44076

After adjustment for age and sex, 1,580 genes differed between adjacent and healthy
mucosa, and 107 met the Tier 1 criteria. The nested classification policy reached macro-F1
1.000, with correct calls for 98/98 (exact 95% CI 0.963-1.000) of
adjacent and 50/50 (exact 95% CI 0.929-1.000) of healthy samples. These intervals treat the fitted models as fixed. They do not cover confounding by collection method or transport to a new cohort. With the final
panel held fixed, macro-F1 fell to 0.850 after adjustment for estimated cell composition, age, sex and location. The final panel was CLC, DYNC1H1, FOS, VIP, SNORA12.

Genes related to collection did almost as well (Figure 1). The 24 stress genes alone gave macro-F1 0.992, ROC-AUC 0.997;
the 16 depth genes gave macro-F1 0.956, ROC-AUC 0.993; and VIP, which enteric neurons express, gave
macro-F1 0.977, ROC-AUC 0.998 by itself. FOS belongs to that stress set and is one of the five panel genes. Random five-gene panels had
a median macro-F1 of 0.756, and one in twenty reached 0.917. Age, sex and location gave 0.626. The stress score
was also higher in tumor, another surgical tissue, than in healthy mucosa (ROC-AUC 0.927).

Of the Tier 1 genes, 77 of 107 remained significant after adjustment for estimated cell composition, and 66 after
depth markers were added. A panel chosen without stress or cell-type marker genes still gave macro-F1
1.000. Collection-related genes are therefore enough to separate the groups but not the only genes that do. Because every
healthy sample was a biopsy and every adjacent sample was surgical, the separation
cannot be attributed to field cancerization.

Neither whole-cohort normalization nor array plate explains the separation. With each array normalized against training donors only,
ROC-AUC was 1.000 for selected genes and 0.997 for stress genes alone. It fell to
0.887 (0.830-0.939) after each gene was regressed on cell-type scores. With each of the 3 array
plates held out in turn, the lowest ROC-AUC was 1.000.

In GSE161023 right-colon mucosa the panel signal was not shown: ROC-AUC 0.476 (95% bootstrap interval 0.261-0.709) for 106 patients with
and 7 without colorectal cancer. With 7 controls and an unverified collection method, this is
neither validation nor evidence that a field effect is absent.

## No open cohort allows the matched comparison

None of the open cohorts we identified compared normal mucosa from patients with active colorectal cancer and from
healthy donors collected by the same recorded method. GSE161023 may contain such samples, but its public record does not
give collection method or detailed diagnosis for each sample. JGAD000785 has endoscopic biopsies from both
groups [7], but access is controlled and we did not request it. We therefore trained no classifier of
cancer-patient versus healthy mucosa in the second stage. Table 1 lists the cohorts used.

The published gene lists of that study allow only a check of direction. For advanced cancer against healthy donors in the left colorectum,
229 listed genes were also measured in GSE44076, and 69% changed in the same direction, against 65% expected
by chance (P = 0.056). None of the 107 Tier 1 genes was listed. The lists contain only large differences, so this is inconclusive.

**Table 1. Cohorts used and how their samples were collected.**

| Cohort | Comparison | Donors | Collection, cases / controls | Role |
|---|---|---|---|---|
| GSE44076 | CRC-adjacent vs healthy | 98 / 50 | Surgery / colonoscopy | First stage; confounded |
| GSE161023, right colon | CRC vs no CRC | 106 / 7 | Not recorded per sample | Exploratory check |
| GSE97689 | Next to tumor vs at least 20 cm away | 23 pairs | Not stated; same patient | Primary |
| GSE315715, adenoma arm | Adenoma-adjacent vs healthy | 8 / 10 | Colonoscopy / colonoscopy | Primary; not cancer |
| GSE76987, right colon | Polyp patients vs polyp-free | 15 / 10 | Colonoscopy / colonoscopy | Primary; not cancer |
| GSE23194 and GSE23011 | Previous CRC vs asymptomatic | 9 / 16 | Endoscopy / endoscopy | Primary; after resection |
| GSE90627 | 1 cm from tumor vs resection end | 32 pairs | Surgery / surgery | Secondary; used before |
| GSE315715, CRC arm | CRC-adjacent vs healthy | 6 / 10 | Surgery / colonoscopy | Shows confounding only |
| GSE20916 | CRC-patient normal vs healthy | 16 / 7 | Surgery / colonoscopy | Shows confounding only |
| GSE41258 | Tumor vs normal colon | 190 patients | Surgery / surgery | Tumor benchmark |
| GSE106582 | Tumor vs mucosa | 126 patients | Surgery / surgery | Tumor benchmark |

CRC, colorectal cancer.

## Unmatched collection gives large and inconsistent differences

In two further cohorts with surgical cases and colonoscopy controls, the same scores behaved erratically
(Figure 2). In GSE315715 the stress genes separated 6 cancer patients from 10 healthy donors
completely (ROC-AUC 1.000, exact 95% interval 0.541-1.000). The five-gene panel gave 0.933 there but 0.491 in GSE20916 [23, 24].
The tumor-direction signature was reversed in the first cohort (0.167) and strongly positive in the second
(0.911). In GSE315715 the 95th percentile for random sets of 24 genes was 0.950, so a high value
is weak evidence for any particular gene set. These groups are small and age also differed (ROC-AUC of age alone 0.833 and 0.817).

The stress genes are not a pure marker of surgery. They were also higher in adenoma-adjacent than in healthy mucosa
when both were colonoscopy biopsies (ROC-AUC 0.825, 95% interval 0.600-0.975).

## Seven of eight primary tests did not show a field signal

**Table 2. The eight primary tests.**

| Comparison | Signature | Donors | Effect (95% interval) | P | Holm P | Result |
|---|---|---|---|---|---|---|
| Next to tumor vs at least 20 cm, GSE97689 | Tumor direction | 23 pairs | Shift +0.033 (0.023 to 0.043) | <0.001 | <0.001 | **Supported** |
| Next to tumor vs at least 20 cm, GSE97689 | Tier 1 | 23 pairs | Shift +0.006 (-0.007 to 0.018) | 0.394 | 1.000 | Not shown |
| Adenoma-adjacent vs healthy, GSE315715 | Tumor direction | 8 / 10 | ROC-AUC 0.738 (0.463-0.950) | 0.105 | 0.527 | Not shown |
| Adenoma-adjacent vs healthy, GSE315715 | Tier 1 | 8 / 10 | ROC-AUC 0.825 (0.588-1.000) | 0.023 | 0.160 | Not shown |
| Polyp patients vs polyp-free, GSE76987 | Tumor direction | 15 / 10 | ROC-AUC 0.667 (0.420-0.880) | 0.181 | 0.726 | Not shown |
| Polyp patients vs polyp-free, GSE76987 | Tier 1 | 15 / 10 | ROC-AUC 0.720 (0.486-0.933) | 0.073 | 0.440 | Not shown |
| Previous CRC vs asymptomatic, GSE23194 and GSE23011 | Tumor direction | 9 / 16 | ROC-AUC 0.566 (0.263-0.842) | 0.659 | 1.000 | Not shown |
| Previous CRC vs asymptomatic, GSE23194 and GSE23011 | Tier 1 | 9 / 16 | ROC-AUC 0.553 (0.289-0.789) | 0.740 | 1.000 | Not shown |

Shift is the mean near-minus-far difference in percentile units from 0 to 1.

The Tier 1 field signature was not shown in any primary comparison (Table 2). Its highest value was in adenoma-adjacent mucosa, where
age alone gave ROC-AUC 0.806 and the age-adjusted difference had P = 0.121. With 8 to 16 donors per group
these comparisons could reliably detect only large effects, so moderate ones remain possible.

## Mucosa next to the tumor is shifted toward the tumor profile

The tumor-direction signature was supported in GSE97689. The score was higher next to the tumor than at least 20 cm away in
22 of 23 patients (mean shift +0.033, 95% interval 0.023 to 0.043; Holm P <0.001). The shift remained after adjustment for stromal, immune and crypt-base
markers (+0.025, P <0.001). In GSE90627 the shift from the resection end to 1 cm was +0.035
(0.022 to 0.050) and was positive in 27 of 32 patients (Figure 3A). The Tier 1 signature did not shift clearly in GSE97689 but rose in GSE90627
(+0.022, P = 0.006), where only 71% of its genes were measured.

Across 9,467 genes the two cohorts agreed on what changes near the tumor (rank correlation 0.69, P <0.001).
Of 50 Hallmark pathways, bile acid metabolism and Notch signaling were lower near the tumor in both
cohorts at FDR <0.05.

## Bowel position explains part of the gradient

Lower-bowel genes were higher in the near samples of both cohorts (shift +0.102 in GSE97689 and
+0.257 in GSE90627, both P <0.001). The near and far samples therefore differed in position along the
bowel as well as in distance from the tumor. Patients with a larger position difference also had a larger tumor-direction shift (Figure 3B).

With position held constant, the shift in GSE97689 fell from +0.033 to +0.023 (0.007 to 0.038; P = 0.006). In GSE90627 it was
-0.022 (-0.056 to 0.013; P = 0.206), so the apparent replication disappeared.
The Tier 1 shift in GSE90627 also disappeared (-0.006; P = 0.778). Almost every patient in GSE90627 had a large position
difference, and that estimate relies on extrapolation.

Stress genes were also higher near the tumor in GSE97689 (+0.023, P = 0.001). Adjusting for them alone reduced the shift only slightly in
either cohort (+0.029 and +0.028). Adjusting for stress and position together left +0.020
(0.002 to 0.037; P = 0.027) in GSE97689 and -0.022 (-0.056 to 0.011) in GSE90627 (Figure 3C).

Other checks supported caution about position but did not point to sample errors or stray tumor cells as the
main cause. In 10 polyp-free people the tumor-direction score was lower in the left than in the right colon in all 10
(P = 0.003), so normal segments differ in this score. In GSE90627 the score also rose
from the resection end to 5 cm (+0.015) and from 5 cm to 1 cm (+0.021), as either distance or position would predict. After the tumor profile was removed gene by gene, GSE90627 still correlated with GSE97689 (0.56, P <0.001).
Sex-linked genes were consistent within every patient in both cohorts.

## High cross-validated performance did not transfer

For the adenoma/polyp endpoint, the selected model had a cross-validated ROC-AUC of 0.860 (permutation P = 0.010)
but only 0.613 (0.312-0.887) in the new cohort, where it called no case positive at its fixed threshold (Table 3).
Ridge regression on pathway scores did better in the new cohort, but the selection rule had not chosen it. Preferring it now would
mean choosing a model by its test result, so we treat it as a hypothesis.

**Table 3. Adenoma/polyp classifiers: training cohort versus new cohort.**

| Model | Cross-validated ROC-AUC, GSE76987 | External ROC-AUC (95% interval), GSE315715 | Sensitivity | Specificity | Brier score |
|---|---|---|---|---|---|
| Linear SVM, genes (selected) | 0.860 | 0.613 (0.312-0.887) | 0.000 | 1.000 | 0.251 |
| Elastic Net, genes | 0.832 | 0.500 (0.225-0.775) | 0.000 | 1.000 | 0.247 |
| Ridge, Hallmark scores | 0.742 | 0.912 (0.738-1.000) | 0.375 | 1.000 | 0.245 |
| Age alone | - | 0.806 | - | - | - |

Only the selected model counts as the result. Predicting the prevalence for everyone gives a Brier score of 0.247.

## Tumor detection is a different and easier question

Task C was secondary. In GSE41258 the locked two-gene model's ROC-AUC was 0.983 (0.957–1.000), with
macro-F1 0.828, balanced accuracy 0.779, sensitivity 1.000
and specificity 0.558 (29/52; 95% CI 0.417–0.692) at the GSE44076-locked threshold of 0.41, which is the primary result.
The probabilities were also miscalibrated, with slope 2.62 and intercept -2.07 (ideal values 1 and 0).
Ranking therefore transferred, but the operating point did not. In GSE106582 (77 tumor and
117 mucosa samples) the tumor-direction score gave ROC-AUC 0.983 (0.959-0.998), sensitivity 0.961
and specificity 0.957. The score and cohort differ, so the second result does not improve on the first.
Two sensitivity analyses of GSE41258 do not replace the primary result. A threshold of 0.5 gave specificity 0.712. Normalizing each
array alone, with an L2-penalized model of the same two genes at the locked threshold, gave
0.885 (0.792-0.962). The operating point therefore depends on processing and model as well as on the genes. Both cohorts show that tumor tissue is easy to
recognize. Neither concerns normal-looking mucosa, and GSE41258 cannot
independently validate healthy-versus-adjacent differences.
