# Baseline AUC audit

Checked 2026-12-29. `main` is `876f52c`, PR #12 is `d384629` and PR #11 is `61262fb`. All are unchanged by this work.
This branch starts from PR #12. PR #11 is not included and overlaps with it in `Makefile` and one workflow file.

## Recomputed from saved predictions

| Result | Donors | Positive / negative | AUC | Published | Sensitivity | Specificity |
|---|---|---|---|---|---|---|
| Task B internal, GSE44076 nested panel | 148 | 98 / 50 | 1.000 | 1.000 | 1.000 | 1.000 |
| Task B locked panel, GSE161023 right colon | 113 | 106 / 7 | 0.476 | 0.476 | not defined | not defined |
| Task C external, GSE41258 at locked 0.41 | 190 | 181 / 52 tissue samples | 0.983 | 0.983 | 1.000 | 0.558 |

All three match. The positive class is adjacent-normal, CRC patient and tumour, in that order. No sign or label error
explains the low GSE161023 value: flipping the score would give 0.524. No threshold was locked for that panel.

The Task B predictions come from the hosted run file, which is not in Git. Its hash is in
`results/phase_iv/baseline_auc_audit.csv`. The script is `experiments/phase_iv/baseline_audit.py`.

## Why these numbers cannot be compared with each other

| Result | What it can mean |
|---|---|
| GSE44076, 1.000 | Healthy samples are colonoscopy biopsies and adjacent samples are surgical. Disease and method are the same label, so the AUC cannot be assigned to disease |
| GSE4107, 0.98-0.99 | The same confounding. At the 0.50 threshold sensitivity was 0 |
| GSE161023 right, 0.476 | Exploratory, already opened, 7 controls, method assumed. Not proof that there is no field effect |
| GSE41258, 0.983 | A different question: tumour tissue versus normal colon |

**GSE161023 wording.** GEO's label means "no CRC", not "healthy". The published paper classifies only 66 of 481 subjects as
healthy and also lists previous-CRC, adenoma and other benign diagnoses. The seven right-colon controls may include such
patients. The frozen files are unchanged; this caveat applies wherever they say "cancer-free".
