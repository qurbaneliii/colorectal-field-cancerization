# Unresolved limitations

Code cannot repair any of these.

| ID | Limitation | What it blocks | What would resolve it |
|---|---|---|---|
| L01 | In GSE44076 every healthy sample is a colonoscopy biopsy and every adjacent sample a surgical margin | Any claim that Task B detects field cancerization | Samples collected the same way in patients and controls, with recorded distance from tumor and ischemia time |
| L02 | The locked threshold (0.41) gives specificity 0.558 on GSE41258: 23 of 52 normal samples are called tumor | Use of the Task C score as a classifier on another platform | A new cohort for recalibration. GSE41258 must not be used for tuning |
| L03 | GSE41258 results were seen before the final external rules were set (A02) | Calling the external test untouched | A cohort not used in this project |
| L04 | The only independent check of Task B, in GSE161023, had 7 controls and assumed matched collection. The signal was not shown (AUC 0.476, 0.261-0.709), which is inconclusive | Generalization of Task B, and any claim that a field effect is absent | Per-sample collection method from the GSE161023 authors, which would also allow the 346 left-colon samples to be used, or approved access to JGAD000785 |
| L05 | RMA was run on each whole cohort before splitting | Performance estimates for a single new array | A frozen-reference pipeline. Phase III tests this for fixed panels only |
| L06 | The Task C threshold and transport model use a panel and hyperparameters chosen on all GSE44076 samples | An unconditional internal estimate at 0.41 | Repeat panel and threshold selection inside each outer fold |
| L07 | FOXQ1 is not on GPL96 | External evidence for the three-gene model | A platform that measures all three genes |
| L08 | Two GEO TAR files no longer match the historical hashes (issue 5). CEL contents could be checked only against the current-GEO pins | Byte-level proof that the original inputs were used | The original archives, or a statement from the authors or GEO |
| L09 | RNA extraction batch, ischemia time and bowel preparation are not recorded | Separating handling from biology | Metadata from the GSE44076 authors |
| L10 | Muscle, nerve and stress scores come from the same arrays as the outcome | Reading the adjusted gene counts as causal | Histology or single-cell data from matched samples |
| L11 | Permutation p values keep the observed-label splits and hyperparameters | Reading them as tests of the whole selection procedure | The audit ran a smaller test that repeats tuning (see 03); the published p values are unchanged |

> **Update, 31 December 2026, L11.** Resolved for Tasks B and C. The [full nested permutation test](../../results/nested_permutation/README.md)
> repeated folds, tuning, ranking and panel-size selection 1,000 times per task and gave p = 0.000999 for each. L11 still
> applies to Task A and to the older fixed-setting p values. In Task B the label is also the collection method (L01), so a
> small p value does not validate it.

## Decisions for the owner

> **Update, 31 December 2026.** Decision 2 is done: the owner approved a new title and framing on 30 December 2026.
> Decisions 3 and 4 are still open.

1. **A17, re-hybridised arrays.** The authors of GSE41258 approve GSM1012495 and GSM1012653, but the
   `_ez` rule drops them and their originals. Including them adds one correct tumor call and one
   false positive (specificity 29/53 against 29/52). **Decided 2026-12-29: the owner keeps both arrays
   excluded.** The external cohort stays at 233 arrays, and specificity stays at 29/52.
2. **Title and framing.** The title still says "field associations". Consider naming the collection
   difference in the title or the first line of the abstract.
3. **Author, funding and conflict fields** were not edited. Please confirm them.
4. **Ethics statement.** The manuscript has none. It was not written for you.
