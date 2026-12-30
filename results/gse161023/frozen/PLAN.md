# GSE161023: analysis plan, written before any expression value was opened

Date: 2026-12-29 (Asia/Baku). Only the series page and sample metadata had been read.

## Question
Does the GSE44076 Task B signal appear when normal mucosa from CRC and cancer-free
patients was collected the same way?

## Samples
- Primary: site = RIGHT, CRC status 1 (n = 106) against status 0 (n = 7). Status NA excluded.
- Basis for "same method": the authors' preprint (10.1101/2022.08.30.505238, a related
  424-patient set) reports that proximal samples were all stripped mucosa from resections.
  This is NOT a deposited field for these 481 samples. Until the authors confirm it, the
  result is labelled "method assumed".
- LEFT (216 against 130) is not analysed until per-sample sampling method is available.
  If it arrives: compare within biopsy and within resection, never across.

## Processing
- Non-normalised matrix: log2, then quantile normalisation over all included samples,
  without using labels.
- Probe-to-gene mapping from GPL10558. One probe per gene: highest mean across all samples.
- Report which panel and signature genes are absent. Do not substitute genes.

## Primary analysis
- Score: for each sample, mean within-sample percentile rank of the measurable genes of the
  locked panel (CLC, DYNC1H1, FOS, VIP, SNORA12), each signed by its GSE44076 direction.
  No refitting and no threshold.
- Statistic: ROC AUC with a stratified bootstrap 95% interval (2,000 resamples, seed 42),
  and its position among 1,000 random panels of the same size.

## Secondary analyses
1. Of the measurable genes among the 107 Tier 1 genes, the fraction with the same direction
   as GSE44076, from a linear model with age, sex and batch. Null: labels permuted within batch.
2. The same score for the 24 handling-stress genes.
3. Primary analysis without the 17-year-old control.

## How the result will be read
- "Signal seen under matched collection (preliminary)": the interval lies above 0.5 AND the
  AUC is above the 95th percentile of random panels.
- Anything else: "not shown". It is not evidence that there is no field effect.
- With 7 against 106, only an AUC of about 0.72 or higher can be told apart from chance.
- Whatever the outcome, it is reported.

## Known limits
Seven controls, who had surgery for reasons not recorded in the metadata; a different
array platform; variable delay before RNA preservation; distance from tumor not deposited.
