# Phase IV analysis protocol

Written 2026-12-29, before any Phase IV cohort was compared between groups. The time and SHA-256 hashes of this file,
the code, the settings, the sample manifest and every input are in `results/phase_iv/FREEZE.json`. The analysis stops
if any of them changes. Later changes go into `04_EXPERIMENT_RESULTS.md` as deviations.

## 1. What is and is not being asked

- **Task B prediction (active CRC versus healthy, normal mucosa) is not identified** with public data. No open cohort has
  both groups collected by the same recorded method. No Task B classifier is trained, and none may be claimed.
- The historical five-gene panel stays unchanged as a negative benchmark.
- What can be tested: whether the field signal survives when collection method cannot explain it.

## 2. Gate, applied to sample metadata only

A comparison may be scored only if all of these hold:

1. Cases and controls come from one study.
2. The collection method is recorded and identical in both groups. It is never inferred from group or side.
3. No donor is in both groups, unless the comparison is paired within patients.
4. Each group has at least 4 donors.

A paired comparison whose method is not stated may be scored, but is labelled `PAIRED_UNVERIFIED`.
Two comparisons that fail rule 2 are scored **only to show what the confounding does**. They support no claim.

## 3. Comparisons

| Comparison | Cohort | Donors | Role |
|---|---|---|---|
| Next to tumour vs at least 20 cm away, crypt fractions | GSE97689 | 23 pairs | Primary |
| Adenoma-adjacent vs healthy, colon only | GSE315715 | 8 / 10 | Primary, adenoma endpoint |
| Uninvolved mucosa of polyp patients vs polyp-free, right colon | GSE76987 | 15 / 10 | Primary, polyp endpoint |
| Previous CRC vs asymptomatic, pooled within study | GSE23194 + GSE23011 | 9 / 16 | Primary, previous-CRC endpoint |
| 1 cm vs resection end | GSE90627 | 32 pairs | Secondary: panel scores were seen before |
| CRC-adjacent (surgery) vs healthy (colonoscopy) | GSE315715, GSE20916 | 6 / 10, 16 / 7 | Demonstration of the confounding |

GSE315715 has no rectal controls, so its primary comparison uses colon only. All sites is a sensitivity analysis.
GSE161023 is not scored: its right side is already opened and its left side is blocked by the missing collection method.

## 4. Scores

Each score uses ranks within one sample, so nothing is fitted to an external cohort. It is the mean percentile of the
signature genes, reversed for genes expected to fall. Genes are matched by Entrez ID. Where several probes measure a
gene, the brightest is used, chosen without labels. Coverage below 80% is flagged.

- **Tier 1 field signature:** the 107 locked GSE44076 genes. Its source comparison is confounded.
- **Tumour-direction signature:** the 100 most raised and 100 most lowered genes in GSE44076 tumour versus adjacent
  tissue (FDR < 0.05, at least two-fold). Both groups were surgical, so collection method cannot create it.
- **Secondary:** the five-gene panel, stress genes, sampling-depth genes, both signatures without those handling genes,
  and a distance signature learnt in GSE97689 (50 up, 50 down) that is only scored in other cohorts.

## 5. Tests

- **Primary family: 8 tests** (two signatures x four primary comparisons), two-sided, Holm-adjusted.
- Unpaired: ROC AUC, donor bootstrap interval, label permutation. Paired: mean difference, patient bootstrap, sign flip.
  Previous-CRC studies are combined by weighting within-study AUCs.
- **"Supported" needs all of:** Holm P < 0.05, the expected direction, an interval excluding no effect, and a value
  above the 95th percentile of 1,000 random signatures. Anything else is reported as "not shown".
- Sensitivity: adjustment for stromal, immune and crypt-base markers; adjustment for age where recorded; handling genes
  removed; sporadic polyps only.
- Exploratory: genome-wide agreement between contrasts, with sign-flip or label-permutation nulls that keep gene
  correlation, and 50 Hallmark pathways, both with FDR control.

**Expected precision.** With 8 versus 10 donors the standard error of a null AUC is about 0.14, so only an AUC near 0.85
or more would be found reliably. With 15 versus 10 it is about 0.12. A null result will not show that an effect is absent.

## 6. Classifier for the separate adenoma/polyp endpoint

- Trained in GSE76987 right colon. GSE315715 colon is the sealed test, scored once.
- Candidates: ridge on Hallmark scores, elastic net on genes, linear SVM on genes. Gene filter, scaling, tuning,
  calibration and threshold use training donors only.
- Selection by mean AUC in 20 x 5-fold nested cross-validation. All three test results are reported, but only the
  selected model counts.
- Age and sex alone are reported as baselines, because age differs between the GSE315715 groups.
- This is **not** a CRC, Task B or screening model.

## 7. Task C, separate benchmark

The tumour-direction score is applied to GSE106582 (77 tumour, 117 mucosa, 126 patients), which this project has not used.
The threshold is fixed in GSE44076. GSE41258 is not used to choose anything. Patients are the bootstrap unit.

## 8. Decision rules

- **Task B prediction: GO** only with an eligible CRC-versus-healthy cohort and an external interval above 0.5. Without
  such a cohort the answer is NO-GO whatever the other results show.
- **Mechanistic field-effect study: GO** if a primary signature is supported in GSE97689 and has the same direction in
  GSE90627. If only one holds, it is a conditional GO that needs a new cohort. If neither holds, NO-GO.
