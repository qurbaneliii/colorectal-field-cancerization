# Root-cause evidence matrix

Updated 29 December 2026. Statuses: `CONFIRMED`, `SUPPORTED`, `REFUTED UNDER TESTED CONDITIONS`,
`INCONCLUSIVE`, `NOT IDENTIFIABLE`, `BLOCKED`.

**Short answer.** The perfect score is not a plotting, labelling, leakage, overfitting or array-batch
artefact. It reflects a widespread expression difference between two groups that were also collected
differently. The share due to cancer cannot be determined from this cohort.

| ID | Possible cause of the perfect score | Status | Evidence |
|---|---|---|---|
| H01 | Wrong plotting, probabilities or class order | REFUTED UNDER TESTED CONDITIONS | 2,719 independent recalculations with no failure. A separate error was CONFIRMED: threshold metrics described healthy donors as positive. It does not affect AUC |
| H02 | Same donor in training and test | REFUTED UNDER TESTED CONDITIONS | 15 folds, disjoint donors, unique arrays |
| H03 | Genes selected with test-fold labels | REFUTED UNDER TESTED CONDITIONS | For the nested policies. CONFIRMED for later fixed-panel scenarios, whose panel used all donors |
| H04 | Joint normalisation | REFUTED UNDER TESTED CONDITIONS as the cause | Its use is confirmed. Allowing Task B test arrays into the reference changed probabilities by at most 0.0009 and no call |
| H05 | Different collection of the two classes | CONFIRMED as an exact alias. Effect size NOT IDENTIFIABLE | Rank 2 of 3 with two empty cells |
| H06 | Ischaemia and handling | SUPPORTED as a contributor | Stress genes alone 0.997. External delay signature 0.630. Not necessary: removing listed genes leaves 1.000 |
| H07 | Cell composition or tissue depth | SUPPORTED as a contributor | Markers alone 0.986. Adjusted score 0.887 |
| H08 | Age, sex and side | SUPPORTED as a minor contributor | Metadata alone 0.696. Matched pairs still 1.000 |
| H09 | Hybridisation plate or scan date | REFUTED UNDER TESTED CONDITIONS | Read from CEL headers. Balanced by class. AUC 1.000 within and across plates |
| H10 | RNA extraction or labelling batch | INCONCLUSIVE | Not recorded. The groups have separate registration-number blocks |
| H11 | Overfitting inside the cohort | REFUTED UNDER TESTED CONDITIONS | Training and held-out results are nearly equal. Shuffled labels fail. 565 genes reach AUC 0.90 alone |
| H12 | Cancer-specific field effect | NOT IDENTIFIABLE | No case and control share a collection method |
| H13 | Interaction of the above | NOT IDENTIFIABLE | Several correlated proxies under one alias |

| ID | Related finding | Status | Evidence |
|---|---|---|---|
| R1 | The locked cutoff fails in GSE4107 | CONFIRMED | AUC 0.992, but all 22 donors called healthy. The cohort was already exposed and shares the collection contrast |
| R2 | Bytes behind the tracked figure digest | INCONCLUSIVE | Numbers match two hosted bundles. The file itself was not found in any Git object |
| R3 | Performance under matched collection | BLOCKED | No accessible eligible cohort |
| R4 | GSE44076 directions persist when both groups are biopsied | INCONCLUSIVE, leaning against | Ikuta tables: 69% agreement against 65% expected (P = 0.056). None of 101 field genes in the primary list |

IDs were renumbered on 29 December: the former H09 (platform shift) and H12 (cutoff transport) are now R1, the
former H10 is H11, H11 is H12, H13 is R2 and H14 is H13.

[Design](CONFOUNDING_IDENTIFIABILITY_REPORT.md) · [Predictions](TASK_B_FORENSIC_AUDIT.md) ·
[Leakage and overfitting](DATA_LEAKAGE_AUDIT.md) · [Biology](BIOLOGICAL_INTERPRETATION.md) ·
[Transport](CALIBRATION_TRANSFER_REPORT.md)
