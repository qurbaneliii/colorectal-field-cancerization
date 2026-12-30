# Phase IV results

Run 2026-12-29 under `03_ANALYSIS_PROTOCOL.md`. The freeze was recorded at 12:56:37 UTC and pushed in commit `28a3483`
before scoring. Tables are in `results/phase_iv/`.

## Summary

1. **No eligible cohort exists for Task B prediction**, so no Task B classifier was trained and no Task B AUC is claimed.
2. **One of eight primary tests passed.** Mucosa next to the tumour is shifted towards the tumour profile compared with
   mucosa at least 20 cm away in the same patient (22 of 23 patients).
3. **That gradient is partly bowel position.** In the second cohort it disappears after adjusting for position. The
   apparent replication is therefore not independent evidence of field cancerization.
4. **The historical Tier 1 signature was not supported** in any primary test.
5. **Handling genes alone separate surgical from colonoscopy samples perfectly** (AUC 1.000) in a new cohort.

## Primary tests

| Comparison | Signature | Donors | Estimate (95% interval) | Holm P | Verdict |
|---|---|---|---|---|---|
| Next to tumour vs >=20 cm, GSE97689 | Tumour direction | 23 pairs | +0.033 (0.023 to 0.043), 22 of 23 rise | 0.001 | **Supported** |
| Next to tumour vs >=20 cm, GSE97689 | Tier 1 | 23 pairs | +0.006 (-0.007 to 0.018) | 1.00 | Not shown |
| Adenoma-adjacent vs healthy, GSE315715 | Tumour direction | 8 / 10 | AUC 0.738 (0.463-0.950) | 0.53 | Not shown |
| Adenoma-adjacent vs healthy, GSE315715 | Tier 1 | 8 / 10 | AUC 0.825 (0.588-1.000) | 0.16 | Not shown |
| Polyp patients vs polyp-free, GSE76987 | Tumour direction | 15 / 10 | AUC 0.667 (0.420-0.880) | 0.73 | Not shown |
| Polyp patients vs polyp-free, GSE76987 | Tier 1 | 15 / 10 | AUC 0.720 (0.486-0.933) | 0.44 | Not shown |
| Previous CRC vs asymptomatic, pooled | Tumour direction | 9 / 16 | AUC 0.566 (0.263-0.842) | 1.00 | Not shown |
| Previous CRC vs asymptomatic, pooled | Tier 1 | 9 / 16 | AUC 0.553 (0.289-0.789) | 1.00 | Not shown |

Shifts are in mean percentile units (0 to 1). "Not shown" is not "absent": these groups are small.
In GSE315715 **age alone gives AUC 0.806**. After age adjustment the Tier 1 difference has P = 0.12.

## The within-patient gradient

| Check | GSE97689, 23 patients | GSE90627, 32 rectal patients (seen before) |
|---|---|---|
| Tumour-direction shift, near minus far | +0.033 | +0.035, 27 of 32 rise |
| Adjusted for stromal, immune and crypt-base genes | P < 0.001 | P < 0.001 |
| Signature learnt in GSE97689 | not scored there | +0.101, 30 of 32 rise |

Across 9,467 genes the two cohorts agree with a rank correlation of 0.69 (P = 0.001).

Checks made **after** seeing the results (`results/phase_iv/posthoc/`):

- **Position.** Genes that mark the lower bowel (HOXB13, HOXD8-13, PRAC1) are higher in the near samples of both cohorts. Near
  and far samples therefore differ in place as well as in distance from the tumour. With that difference held at zero:

  | Cohort | Tumour-direction shift, adjusted (95% interval) | P |
  |---|---|---|
  | GSE97689 | +0.023 (0.007 to 0.038) | 0.006 |
  | GSE90627 | -0.022 (-0.056 to 0.013) | 0.21 |

  In GSE90627 almost every patient has a large position difference, so that adjustment extrapolates and is imprecise.
  The marker genes measure position imperfectly, so the GSE97689 estimate may still contain some of it.
- **Handling.** Stress genes also rise next to the tumour (GSE97689 +0.023, P = 0.001). Adjusting for them alone leaves the
  tumour-direction shift at +0.029 and +0.028. Adjusting for stress and position together leaves +0.020 (0.002 to 0.037,
  P = 0.027) in GSE97689 and -0.022 (-0.056 to 0.011) in GSE90627. This check was added while writing the manuscript.
- **Normal bowel varies too.** In 10 polyp-free people the tumour-direction score was lower in the left than the right colon
  in all 10. Any site mismatch can therefore move this score.
- **Beyond 1 cm.** In GSE90627 the score also differs between 5 cm and the resection end (+0.015, P = 0.004).
- **Tumour cells in the sample.** Removing the tumour profile gene by gene leaves a correlation of 0.56 with GSE97689
  (P = 0.001). Stray tumour cells alone do not explain the shared pattern, but position could.
- **Sample identity.** Sex-linked genes agree within all patients in every paired cohort. In GSE106582 they do not fully
  match the recorded sex (AUC 0.948), so a few records or samples there may be wrong.

Pathways: bile acid metabolism and Notch signalling fall near the tumour in both cohorts (FDR < 0.05). GSE97689 had only
these two of 50; GSE90627 had 20, including higher inflammatory signalling. The same position caveat applies.

## What the confounding does

The same scores, in comparisons where every case is surgical and every control is a colonoscopy biopsy:

| Score | GSE315715 CRC arm (6 / 10) | GSE20916 (16 / 7) | GSE315715 adenoma arm, method matched (8 / 10) |
|---|---|---|---|
| Handling-stress genes | **1.000** | 0.830 | 0.825 |
| Historical five-gene panel | 0.933 | 0.491 | 0.787 |
| Tumour direction | 0.167 | 0.911 | 0.738 |

A high AUC in this setting says nothing about disease. The authors behind GSE161023 independently report that sampling
method and sampling under anaesthetic change expression in normal bowel mucosa, with 851 genes linked to anaesthesia
([preprint abstract](https://doi.org/10.1101/2022.08.30.505238)).

## Classifier for the separate adenoma/polyp endpoint

Trained in GSE76987 (15 / 10), tested once in GSE315715 (8 / 10).

| Model | Nested CV AUC | External AUC (95% interval) | Counts? |
|---|---|---|---|
| **Linear SVM, genes** | **0.860** | **0.613 (0.312-0.887)** | **Yes, selected by the frozen rule** |
| Elastic net, genes | 0.832 | 0.500 (0.225-0.775) | No |
| Ridge, Hallmark pathways | 0.742 | 0.912 (0.738-1.000) | No |

- **The result is 0.613, a failed transfer.** At its locked threshold the selected model called no case positive
  (sensitivity 0, specificity 1, balanced accuracy 0.50). Average precision was 0.688 with prevalence 0.444.
  Its Brier score, 0.251, is no better than guessing the prevalence (0.247).
- The ridge value was seen only after testing. Choosing it now would be choosing a model on its test score. It is a
  hypothesis for a new cohort, and age alone reaches 0.806 in the same test.
- Internal cross-validation was high (permutation P = 0.01) and still did not transfer. The two GSE76987 groups may
  have been enrolled at different times, judging by their patient numbers.

## Task C, separate technical benchmark

GSE106582, not used before: 77 tumour and 117 mucosa samples from 126 patients, all surgical.

| Score, threshold fixed in GSE44076 | AUC | Sensitivity | Specificity |
|---|---|---|---|
| Tumour-direction rank score, 198 of 200 genes | 0.983 (0.959-0.998) | 0.961 (0.913-1.000) | 0.957 (0.915-0.991) |
| CEMIP and ETV4 only | 0.985 (0.969-0.997) | 0.922 (0.859-0.975) | 0.957 (0.917-0.991) |

This detects tumour tissue. It is not early detection or field detection, and it does not change the locked GSE41258 result.

## Before and after

| Result | Donors | Before | After | Comparable? |
|---|---|---|---|---|
| Task B internal, GSE44076 | 148 | AUC 1.000 | Unchanged | Not interpretable as disease |
| Task B five genes, GSE161023 right | 106 / 7 | AUC 0.476 | Unchanged, not rescored | Benchmark only |
| Task B, active CRC vs healthy, matched method | none available | - | **No result possible** | - |
| Adenoma/polyp classifier, external | 8 / 10 | - | AUC 0.613 (0.312-0.887) | No: different disease |
| Field gradient within patients | 23 pairs | - | 22 of 23 rise; position not excluded | No: not an AUC |
| Task C, GSE41258 | 190 | AUC 0.983, specificity 0.558 | Unchanged | Benchmark |
| Task C, GSE106582 | 126 | - | AUC 0.983, specificity 0.957 | Same question, other cohort, score and threshold |

**The Task B AUC was not recovered.** The new Task C value is not an improvement of the old one: the cohort and score differ.

## Deviations and failed attempts

- Nothing in the frozen code, settings or data changed after the freeze. All checks after it are labelled post hoc.
- The protocol said sex would be a classifier baseline; it reached AUC 0.575.
- GSE90627 fell below the 80% coverage limit because its deposited matrix is filtered: Tier 1 71%, stress genes 75%,
  five-gene panel 60%, depth genes 56%. Its stress adjustment is therefore less certain.
- In the frozen `dataset_registry.csv`, links in rows that group several cohorts or name an arm do not open directly.
  `02_DATASET_REGISTRY.md` has working links.
- Wiley and bioRxiv answer with a bot check, so the GSE161023 supplement could not be read. Its left colon stays blocked.
- E-MTAB-8803 was not run: three pairs cannot reach P < 0.05.
- The full GSE97689 paper is paywalled, so its collection method and bowel sites are unverified.
- Dependency note: `statsmodels.api` cannot be imported with the pinned SciPy. The one function the pipeline uses still works.
