# Planning precision for a new Task B cohort

Unit is one eligible pretreatment sigmoid specimen per donor. The confirmatory estimand is AUC for a locked score in the acquisition-matched cohort. The planning target is a full 95% interval width at or below 0.20. This is a methodological target for limiting uncertainty to roughly ±0.10 on the AUC scale. The target has no clinical operating-point interpretation.

For planning, use the Hanley–McNeil approximation with hypothetical AUCs and class allocations. With AUC A, case count P, control count N, Q1 = A/(2−A) and Q2 = 2A²/(1+A), variance is [A(1−A) + (P−1)(Q1−A²) + (N−1)(Q2−A²)]/(PN). The approximate full width is 3.92 times the standard error. The actual analysis uses the prespecified donor bootstrap.

| Assumed AUC | 1 case per control | 2 cases per control | 3 cases per control |
|---:|---:|---:|---:|
| 0.60 | 62 controls, 62 cases | 44 controls, 88 cases | 39 controls, 117 cases |
| 0.70 | 53 controls, 53 cases | 36 controls, 72 cases | 31 controls, 93 cases |
| 0.80 | 39 controls, 39 cases | 25 controls, 50 cases | 20 controls, 60 cases |

**Update, 29 December 2026.** Public Ikuta tables show 17 healthy and 53 CRC donors with a usable left-colorectum biopsy (width 0.265) but only 7 and 28 at the sigmoid (width 0.400). See [eligible donors](../../results/IKUTA-DEG-03/eligible_donors_by_site.csv).

The hypothetical 17-control, 55-case upper-bound allocation gives approximate width 0.263 at AUC 0.70, even if every source donor were eligible. These are published source totals. Biopsy site, confirmed normal histology, distance, pretreatment status, QC, overlap and technical requirements can reduce eligibility. Report outcomes once authorized and after locking the score. A wider interval supports exploratory estimation under this plan. Prevalence is the empirical case fraction of eligible donors and does not estimate clinical prevalence in a selected cohort. Check the number of outcome classes and fit information for calibration. If slope estimates separate or show poor precision, report the failure and retain descriptive calibration and the prespecified discrimination result.

[Hanley and McNeil](https://doi.org/10.1148/radiology.143.1.7063747) · [External validation sample size](https://www.bmj.com/content/384/bmj-2023-074821) · [Ikuta source cohort](https://doi.org/10.1186/s12943-024-02159-9)
