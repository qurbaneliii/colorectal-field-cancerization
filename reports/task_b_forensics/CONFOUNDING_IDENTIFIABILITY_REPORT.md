# Task B identifiability

Updated 29 December 2026.

**Verdict.** GSE44076 can estimate one quantity: the difference between surgical normal mucosa of cancer
patients and colonoscopic mucosa of healthy donors. It cannot divide that difference between cancer and
collection. Status: **NOT IDENTIFIABLE**. The array laboratory batch, a separate concern, is balanced.

## The exact alias

| | Colonoscopy biopsy | Surgical margin, at least 10 cm from tumour |
|---|---:|---:|
| Healthy donor | 50 | **0** |
| CRC patient, normal mucosa | **0** | 98 |

In a model with an intercept, CRC status and surgical collection, the last two columns are identical. The
rank is 2 of 3 and the null vector is `[0, 1, -1]`. Any amount can be moved from the "cancer" coefficient to
the "surgery" coefficient without changing a fitted value
([design output](../../results/TASK-B-DESIGN-02/design.json),
[source study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4023701/)).

What differs with collection, and so stays inside the contrast: anaesthesia and surgery, devascularisation
before removal, time to freezing, full resection against pinch biopsy and therefore tissue layers
sampled, bowel preparation, and distance and site. The control donors also came to colonoscopy for
screening or symptoms, while all patients had stage II microsatellite-stable tumours.

## Causal diagram

```mermaid
flowchart LR
  R[Recruitment route] --> Y[CRC status]
  R --> A[Collection: surgery or biopsy]
  Y -->|deterministic in GSE44076| A
  D[Age, sex, site] --> Y
  D --> E
  Y --> F[Field change or reaction to tumour]
  F --> E[Bulk expression]
  A --> H[Ischaemia, handling, tissue depth]
  H --> C[Cell composition]
  F --> C
  C --> E
  H --> E
  P[Hybridisation plate and scan] -->|balanced by class| E
  E --> S[Model score]
```

The effect of interest runs through *field change*. The path through *collection* is open and cannot be
blocked, because collection never varies within a class. Cell composition lies on both paths, so adjusting
for it may remove the effect of interest along with the nuisance.

## Array batch: balanced, not an alias

Earlier reports said that batch and scan date were unavailable. That is true of the GEO metadata but not
of the CEL files. Their headers record plate, hybridisation time, scan time and scanner for all 246 arrays
([CEL-HEADER-03](../../results/CEL-HEADER-03/run.json)). The reading rules were committed first.

| Plate (last digits) | Hybridised | Scanned (UTC) | Healthy | CRC-associated normal | Tumour |
|---|---|---|---:|---:|---:|
| …2011023 | 3 Aug 2010 | 4 Aug 2010 | 16 | 33 | 33 |
| …2811037 | 4 Aug 2010 | 5 Aug 2010 | 17 | 31 | 31 |
| …2811038 | 3 Aug 2010 | 4 Aug 2010 | 17 | 34 | 34 |

Every plate and date holds both classes, one scanner identifier was used, and all 98 tumour–normal pairs share a
plate. The existing score has AUC 1.000 within each plate. A model trained on two plates also has AUC
1.000 on the third ([TASK-B-GAP-03](../../results/TASK-B-GAP-03/plate_heldout.csv)). Hybridisation and scan batch is
**REFUTED UNDER TESTED CONDITIONS** as the explanation. RNA extraction and labelling batches are still
not recorded.

## Registration numbers

Donor codes run from 2001 to 2100 for patients and from 2101 to 2150 for healthy donors. The code alone
separates the classes. This is an administrative identifier, not a recorded batch or date. It is
consistent with the groups being registered separately and proves no more than that. No drift with code
was found within either class (12 tests, all Holm-adjusted P = 1).

## What cannot repair the design

Batch correction, residualisation, matching, domain adaptation and neural networks all need some
observations in which class and collection differ. There are none. A method given `batch = collection`
would delete the class contrast together with the nuisance. Matching on age, sex and side leaves 44 pairs
in which every pair still compares surgery with biopsy.

| Question | Gate |
|---|---|
| Association between the score and the observed two-group label | PASS |
| Effect of array plate or scan date on the contrast | PASS (balanced and estimable) |
| Separate effect of CRC status | FAIL (not identifiable) |
| Separate effect of collection | FAIL (not identifiable) |
| Field cancerization as a cause of the difference | BLOCKED (needs new data) |

The missing evidence is normal mucosa taken **in the same way** from patients and controls, at comparable
sites, with donor-level records of hospital and batch. The nearest candidate is assessed in
[IKUTA_ACCESS_AND_FEASIBILITY](IKUTA_ACCESS_AND_FEASIBILITY.md).
