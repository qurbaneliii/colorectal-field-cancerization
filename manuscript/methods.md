# Methods

## Study design and order of events

This is a retrospective secondary analysis of public, de-identified expression data. The work
had two stages, and the order matters for interpretation.

The first stage developed classifiers in GSE44076. Task B (healthy versus adjacent-normal) was its
primary endpoint, Task C was secondary (tumor versus adjacent-normal) and a three-class Task A was
supporting. This analysis was not preregistered. The near-perfect Task B result and its confounding were
known before the second stage was designed.

The second stage tested whether a field signal remains when collection method cannot explain it. Before
any new cohort was compared between groups, the protocol, code, settings, sample lists and SHA-256
hashes of all inputs were committed to the public repository. The analysis stops if any of them
changes. This fixes the plan but is not independent registration. Checks added after
the results were seen are called post hoc throughout.

## GSE44076 and the first-stage analysis

GSE44076 contains 246 HG-U219 arrays: mucosa from 50 healthy donors, and adjacent mucosa and
tumor from 98 patients [2]. Healthy samples were colonoscopy biopsies. Samples called adjacent came from surgical
margins at least 10 cm from the tumor. Raw CEL files were processed by robust multi-array average [8]. Adjacent and
healthy mucosa were compared with limma [9], adjusted for age and sex, with Benjamini-Hochberg control of the
false discovery rate (FDR) [10]. Tier 1 field genes needed strong adjusted evidence and consistency across several
sensitivity analyses. Elastic Net classifiers [11] were evaluated by donor-grouped nested cross-validation, with
gene selection and tuning inside the training folds [12, 13], using scikit-learn [14]. Array normalization used the whole cohort.
Full details are in the supplementary methods.

Because whole-cohort normalization could leak information between folds, a later sensitivity analysis processed each
CEL file alone and normalized it against a reference built from the training donors of each fold. Models trained on stress
genes only, and on expression after regression on ten cell-type scores, were evaluated in the same folds. Array plates were read from
the CEL headers and each plate was held out in turn.

To measure how much collection method could contribute, the same outer folds were used to classify
healthy versus adjacent mucosa from 24 immediate-early and stress genes [15], from 16 markers of smooth muscle and
enteric nerve that indicate sampling depth, from single panel genes, and from 200 random five-gene panels.

## Check of the locked panel in GSE161023

GSE161023 contains array profiles of normal mucosa from patients with and without
colorectal cancer [6]. The five-gene panel was scored without refitting in right-colon samples. The public
record does not give the collection method for each sample, so matching was assumed. The non-cancer
group is defined only by the absence of colorectal cancer and may include people with adenoma,
other benign disease or previous cancer. Left-colon samples were not scored, for the same reason.

## Search for eligible cohorts

We searched GEO, ArrayExpress/BioStudies and ENA/SRA project records on 29 December 2026, using study descriptions and
sample metadata only. Of 8,046 separate GEO records returned, 2,024 series designs were screened by
script after filtering for human expression data. The ArrayExpress results of the broad query were screened only in part
(1,500 of 4,401). Papers and sample records were read for the shortlist. The registry lists 39
entries with their collection method, site, donors, overlap and reason for inclusion or exclusion.

A comparison could support a claim only if cases and controls came from one study, the collection
method was recorded and identical in both groups, no donor was in both groups unless the comparison was
paired, and each group had at least four donors. Collection method was never inferred from group or
bowel side. A paired comparison whose method was not stated could be scored but was labeled unverified. Two
comparisons that fail the method rule were scored only to show what the confounding does (Table 1).

## Signatures and scores

Two signatures were tested.

- **Tier 1 field signature:** the 107 genes from GSE44076 adjacent versus healthy mucosa. Its source comparison is confounded by collection method.
- **Tumor-direction signature:** the 100 most increased and 100 most decreased genes in GSE44076 tumor versus adjacent mucosa (FDR <0.05 and at least twofold change). Both groups were surgical, so a difference between surgery and biopsy cannot have created it.

Each sample was scored on its own. Genes were ranked within the sample, and the score is the mean
percentile of the signature genes, reversed for genes expected to decrease. Nothing was fitted to
an external cohort. Genes were matched by Entrez identifier, and the brightest probe was used where several
measured one gene. Coverage below 80% of a signature was flagged. The five-gene panel, the stress genes and the depth genes
were scored in the same way as secondary results.

## Primary tests

The primary family was eight two-sided tests: two signatures in four comparisons, with Holm
adjustment. The comparisons were mucosa next to the tumor versus at least 20 cm away in the
same patient (GSE97689 [16]), adenoma-adjacent versus healthy colon mucosa (GSE315715 [17]), uninvolved mucosa of polyp
patients versus polyp-free controls (GSE76987 [18]), and mucosa after curative resection of colorectal cancer versus
asymptomatic controls (GSE23194 and GSE23011, combined within study). Only the first concerns mucosa from patients
with active cancer.

Unpaired comparisons used ROC-AUC, a donor bootstrap interval (an exact interval when separation was complete) and label permutation. Paired
comparisons used the mean within-patient difference, after averaging the two crypt fractions in GSE97689, with a patient bootstrap and sign-flip test
(10,000 draws each). A result was called supported only if the adjusted P value was below 0.05, the direction was as
expected, the interval excluded no effect and the value exceeded the 95th percentile of 1,000
random signatures of the same size. Otherwise it was called not shown, which does not mean absent. GSE90627, with samples 1 cm and
5 cm from a rectal tumor and at the proximal resection end [3], was secondary because the five-gene panel had
already been scored in it.

Genome-wide agreement between contrasts was measured by rank correlation with sign-flip or
permutation nulls that keep gene correlation. Fifty Hallmark pathways [19] were tested with FDR control.

## Post hoc checks of the within-patient gradient

After the primary results were seen we examined other explanations. Genes that mark the lower
bowel (HOXB13, HOXD8 to HOXD13 and PRAC1, where measured) gave each patient a near-minus-far difference in position. The
tumor-direction difference was regressed on it, and the intercept estimates the shift expected with no
difference in position. The same was done for the stress genes, and for both together. We also compared left and
right colon in polyp-free people, compared successive distances in GSE90627, removed the tumor
profile gene by gene to test for stray tumor cells, and checked sample identity with sex-linked genes.

## Classifier for a related endpoint

Because no cohort allowed a cancer-versus-healthy classifier, we tested whether cross-validated performance transfers for a
different endpoint, mucosa from people with adenomas or polyps. Three models were
trained in GSE76987 (15 versus 10 donors): ridge regression on Hallmark scores, Elastic Net on genes and a linear
support vector machine on genes. The one with the highest mean ROC-AUC in 20 repeats of five-fold nested cross-validation was selected.
GSE315715 colon samples (8 versus 10) were then scored once at the threshold fixed in training.

## Tumor-detection benchmarks

Tumor versus normal mucosa is a separate question and was kept as a technical benchmark. A two-gene
model and threshold fixed in GSE44076 were evaluated in GSE41258 [20] (233 arrays from 190 patients). GSE41258 had been analyzed in an
earlier version of this work, so this is not a first look. The tumor-direction score, with its
threshold fixed in GSE44076, was applied to GSE106582, which had not been used before.

## Statistical analysis

The unit of analysis was the donor or patient. Where a patient gave both tumor and normal samples (GSE41258 and GSE106582), each
sample was scored and patients were resampled as clusters. The primary tests were two-sided with a significance level of 0.05 after
Holm adjustment. Gene and pathway analyses controlled the FDR. All other P values are descriptive and not adjusted for the
number of tests. Permutation tests of classifiers counted shuffled runs that scored at least as high as the
observed one. Intervals are 95% percentile bootstrap intervals over donors or patients, with two exceptions: those called exact are Clopper-Pearson
intervals, and those of regression-adjusted shifts are least-squares intervals from the t distribution.
All eligible public samples were used, and no sample size was calculated in advance. The locked environment uses Python 3.12 with
scikit-learn 1.8.0 and SciPy 1.17.1, and R 4.5.1 with limma 3.64.3, oligo 1.71.7 and affy 1.86.0.

## Reproducibility and reporting

Software versions are locked, seeds and settings are in configuration files, and result values in the
text are read from stored result tables when the manuscript is built. Search counts and
cohort descriptions come from the registry. Reporting follows TRIPOD+AI where it applies to a study that proposes no model for use [21, 22].
