# Biological interpretation

Updated 29 December 2026. This version corrects the coefficient-sign statement of 6 December.

**Verdict.** GSE44076 contains a large, reproducible expression difference between the two groups. The data
do not show what caused it. The five-gene panel is a compact label for that difference, not a set of
cancer-field genes.

## Evidence matrix

| Explanation | Status | For | Against or missing |
|---|---|---|---|
| Expression differs between the two groups | CONFIRMED | 565 of 18,490 genes have a single-gene AUC of at least 0.90. All five panel genes keep their direction in every fold that selects them | Same cohort only |
| Tissue handling or surgical stress contributes | SUPPORTED | FOS, EGR1 and CCN1 (immediate-early genes) recur in every fold. Stress genes alone give AUC 0.997. An independent delay signature gives AUC 0.630 and correlates with the score within patients (0.44) | Removing all listed stress genes leaves AUC at 1.000, so it is not the only contributor. Handling times are not recorded |
| Cell composition or sampling depth contributes | SUPPORTED | Ten cell-marker scores alone give AUC 0.986. Adjusting for them lowers the score to 0.887 | Marker scores are RNA proxies. Tissue depth is not recorded, and composition may also change with disease |
| Array plate or scan batch | REFUTED UNDER TESTED CONDITIONS | – | Balanced across plates. AUC 1.000 within and across plates |
| Overfitting or leakage inside the cohort | REFUTED UNDER TESTED CONDITIONS | – | See [the leakage audit](DATA_LEAKAGE_AUDIT.md) |
| Field cancerization | NOT IDENTIFIABLE | The pattern is compatible with it | No control sampled the same way. No premalignant or time-ordered samples. The 101 field genes are absent from the main published comparison in which both groups were biopsied |
| Reaction of nearby mucosa to an existing tumour | NOT IDENTIFIABLE | The source authors prefer this reading | Same alias |
| Usefulness for screening or diagnosis | BLOCKED | – | No acquisition-matched cohort. At the locked cutoff GSE4107 had no positive calls |

## The five panel genes

Fold changes are log2, CRC-associated normal minus healthy, adjusted for age and sex. The biological notes
describe general gene function. They do not explain the difference seen here.

| Gene | Change | Selected in archived folds | What it may reflect | Status as a field marker |
|---|---:|---:|---|---|
| CLC | −3.69 | 15/15 | Galectin-10, abundant in eosinophils. A change in eosinophil content or tissue layer is plausible | NOT IDENTIFIABLE |
| VIP | +4.50 | 14/15 | Neuropeptide of enteric nerves. Deeper surgical tissue would contain more nerve tissue | NOT IDENTIFIABLE |
| FOS | +3.54 | 12/15 | Immediate-early gene induced within minutes by stress and manipulation. Listed as **lower** in patients (−5.10) in right-colon biopsies of the Ikuta study | NOT IDENTIFIABLE, handling is a leading alternative |
| DYNC1H1 | +0.75 | 7/15 | Widely expressed motor protein. Small change, selected in half of the folds | NOT IDENTIFIABLE |
| SNORA12 | −2.12 | 4/15 | Small nucleolar RNA. Array signal may reflect its host transcript or cross-hybridisation | INCONCLUSIVE, unstable and never selected by the corrected pipeline |

**Correction.** The previous version said that model coefficients differ in sign from the individual gene
shifts. They do not. The archived model was written for the class `healthy`, which reverses every sign.
Expressed for the cancer-associated class, all five coefficients agree with the fold changes in every fold
where the full-gene model keeps the gene
([signs by fold](../../results/TASK-B-ARCHIVE-03/panel_fold_coefficient_signs.csv)). In the full-gene
model SNORA12 has a coefficient in 8 of 15 folds.

## How special is the panel?

Not very. Two hundred random five-gene panels had a median held-out AUC of 0.81, and 24% reached 0.90.
Panels drawn from outside the stress, composition and field-gene lists did almost as well (median 0.80,
20% reached 0.90). The chosen panel is better than random panels, as selection should ensure. A high score
is still weak evidence for the role of any gene in it
([random panels](../../results/TASK-B-GAP-03/random_panel_summary.csv)). The stability index of selected genes
is 0.73 for the corrected policy and 0.65 after composition adjustment.

## Evidence from other studies

- **Handling (exploratory).** A 20-gene delay signature from 14 surgical donors in GSE37175 gives AUC 0.630 in
  Task B. Its correlation with the model score is 0.044 in healthy donors and 0.439 in patients. Delay after
  removal is only one part of surgical collection.
- **Location within surgical specimens (exploratory).** In GSE90627, FOS rank was lower at the proximal margin
  than 1 cm from the tumour (difference −0.047, Holm P = 0.016, 32 donors). The combined gene score showed
  no difference (P = 0.118). CLC could not be measured. All samples were surgical, so this shows
  variation inside patients, not a difference from healthy people.
- **Endoscopic comparison (published summary data).** Ikuta et al. sampled both groups by endoscopy and
  report 259 differentially expressed genes in left colorectal mucosa of T2–4 patients against controls. So a
  difference can exist without the surgery contrast, but it is not the GSE44076 difference: none of the 101
  field genes is listed, and directions agree in 69% of shared genes against 65% expected (P = 0.056). FOS,
  EGR1 and JUN have the opposite sign in the right colon. Status: INCONCLUSIVE, leaning against transport.
  The groups differ in age and hospital, and only large effects were published
  ([details](IKUTA_ACCESS_AND_FEASIBILITY.md)). The authors cannot tell field change from reaction to the
  tumour.

## Not claimed

No new pathway analysis, adenoma comparison or single-cell analysis was run. GSE95132 samples are aberrant crypt
foci and cannot stand in for adenoma or healthy mucosa. The earlier enrichment results describe the same
confounded contrast and carry the same limits.
