# Go / no-go decision

2026-12-29. Based on `04_EXPERIMENT_RESULTS.md`.

| Direction | Decision | Reason |
|---|---|---|
| Task B prediction from normal mucosa | **NO-GO** | No open cohort can separate disease from collection method |
| Historical five-gene panel | **Retired** as a predictor | Kept unchanged as a negative benchmark |
| Mechanistic field-effect study | **Conditional GO** | Gradient found in one cohort; position is not excluded and breaks the replication |
| Adenoma/polyp classifier | **NO-GO** | Selected model gave external AUC 0.613 (0.312-0.887) |
| Task C, tumour versus normal tissue | **Keep as a benchmark** | Strong, but tumour detection is not field detection |

**Stricter than the frozen rule.** The rule would allow a GO for the mechanistic study, because the signature was supported in
GSE97689 and had the same direction in GSE90627. A check made afterwards showed that bowel position could explain the second
result. I therefore downgraded it to conditional.

## Recommended direction

Change the paper's main story from prediction to this question: **how much of the reported field signal in normal colorectal
mucosa survives when collection method and bowel position are controlled?** The evidence already here supports that story:

1. A perfect internal AUC that did not carry over.
2. Handling genes that separate surgery from colonoscopy perfectly in a new cohort.
3. A gradient towards the tumour profile within patients, part of which is anatomy.
4. A model with cross-validated AUC 0.86 that fell to 0.61 in a new cohort.

## What may and may not be said

| Can be said | Cannot be said |
|---|---|
| Mucosa next to the tumour is shifted towards the tumour profile in 22 of 23 patients | This proves field cancerization, or shows progression over time |
| Collection method and position are strong confounders in this field | There is no field effect |
| Task B prediction cannot be tested with open data | The panel detects or screens for cancer |

## What would change the decision

1. **Per-sample collection method and diagnosis for GSE161023.** This could unlock up to 130 left-colon non-CRC samples. The
   request below is ready but has **not been sent**.
2. **Access to JGAD000785.** All samples are endoscopic biopsies: 17 healthy and 55 CRC patients. Only you can apply. The
   small control group limits it: at 17 against 53 the standard error of an AUC near 0.5 is about 0.08.
3. **Recorded bowel segment for GSE97689**, or a new cohort with near and far samples from the same segment.

## Unsent request to the GSE161023 authors

> Dear authors,
>
> We are re-analysing GSE161023 to study normal mucosa in people with and without colorectal cancer. Could you share, for each
> GSM sample ID:
>
> 1. collection method (resection stripping, rectal biopsy or other)
> 2. whether it was taken under general anaesthetic, and the time to RNA preservation
> 3. source cohort (SOCCS or SCOVIDS) and diagnosis group (healthy, previous CRC, adenoma, other benign, current CRC)
> 4. exact bowel site, distance from the tumour and any treatment before sampling
>
> De-identified categories are enough. If sharing needs an agreement, please tell us how to apply.
