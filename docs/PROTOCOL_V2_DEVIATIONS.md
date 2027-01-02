# Changes to protocol v2

Frozen on 2 January 2027 at 13:43 UTC (commit `30284ff`). This freeze replaces the first one of 1 January 2027, 21:44 UTC (commit `0c5b855`).

**After the freeze of 2 January:** none.

## Why there are two freezes
**The registry changed from OSF to Zenodo before any data were opened, and the analysis did not change.** OSF did not work for the owner. The lock in `run.py` accepted only an OSF link, so a
frozen program had to change, and the owner asked for a new freeze before the registration. At that time neither `REGISTRATION.txt` nor `OPENED.json` existed.

| File | What changed |
|---|---|
| `experiments/protocol_v2/run.py` | The lock and its error message. It accepts one complete line `https://doi.org/10.5281/zenodo.NUMBER` and nothing else |
| `docs/PROTOCOL_V2.md` | Zenodo instead of OSF (section 14), and the corrections of wording from the notes below: format test (first paragraph, section 13), work of 6 December 2026 (section 7), 14 patients in GSE37175 (section 10) |
| `experiments/protocol_v2/config.yaml` | The first comment line, which still said "DRAFT: not frozen" |

- The other 46 frozen files and all 20 data files have the same hashes as before. No analysis code, gene, sample, margin, seed, setting or decision rule changed.
- The simulation and the synthetic dry run were calculated again with the new files. Their four result tables are byte-identical.
- The first freeze is kept as `results/protocol_v2/FREEZE_2027-01-01.json` (SHA-256 `7fc569527cb6b84dd99a140c46cd6dfb94f7d9c7d25ff34ed82b60f79ab59b1c`, added in commit `4c77796`). It is not used any more.

## Notes on the frozen files
These are corrections of wording, not deviations. They were written about the first freeze. **The files of the second freeze contain them, with one exception:** the sentence "statement" inside
FREEZE.json is written by `freeze.py`, which did not change. It still says that only headers, row names, sample records and runs on random numbers were used. The second note below completes it.

- **First analysis of GSE90627 and GSE37175: 6 December 2026**, in the exploratory Task B work (`results/SPATIAL-B-02`, `results/HANDLE-B-02`,
  [reports/task_b_forensics](../reports/task_b_forensics)), not 29 December. An earlier version of OSF_REGISTRATION.md gave the wrong date for GSE90627. No frozen file gives a
  wrong date: the Phase IV protocol says that panel scores of GSE90627 "were seen before". Section 7 of PROTOCOL_V2.md does not mention the work of 6 December. Its results for
  GSE90627: FOS ranked higher at 1 cm than at the proximal end (0.047, 95% CI 0.021 to 0.072, Holm P = 0.016), and so did a score of the four measured panel genes (0.025, 0.005 to
  0.044, Holm P = 0.12).
- **"No expression value was read"** (FREEZE.json, PROTOCOL_V2.md) needs one addition. To test the programs on the real file formats, a script made temporary copies of the files of GSE66407,
  SRP068609, GSE319878 and TCGA with random numbers in place of the expression values. No real value was shown or analyzed.
  **Correction:** an earlier version of this note also said that no real value was stored. That was wrong for the raw arrays. In the copies of 43 arrays of GSE66407 only the intensities were
  replaced; the other measurements of each array cell (standard deviation and number of pixels) and the file headers stayed in. No program used them. The copies existed for 33 minutes and
  were deleted on the same day. The scripts, their output and the full account are in [reports/protocol_v2_format_test](../reports/protocol_v2_format_test/README.md).
- **GSE37175** has 15 patients, as section 10 of PROTOCOL_V2.md says, but only 14 of them have both the first and the last time. The program uses these 14.
- The lock in `run.py` accepts any link that starts with `https://osf.io/`, also a placeholder. A placeholder is never written to `REGISTRATION.txt`, and a test in
  `tests/test_protocol_v2.py` fails if the stored link is one. It must pass before the programs run.
- The first comment line of `config.yaml` still says "DRAFT: not frozen". It is out of date and changes no setting.

Rule: every change after the freeze gets one line before its result is read. The planned analysis is still run and reported.

| Date | Section | Change | Reason | What was known at that time |
|---|---|---|---|---|
| 2 January 2027 | 7, 10, 13, 14 | Zenodo instead of OSF, corrections of wording, new freeze (see above) | OSF did not work for the owner | The same as at the first freeze. No data had been opened |

## Changes while drafting
Made on synthetic data and records only, before any expression value of a new dataset was opened.

| Change | Reason |
|---|---|
| A second scale check with real tumor and normal samples | The first check cannot see an array that compresses real differences |
| "Not explained" is checked before "partly explained" | Otherwise a small healthy difference could turn a residual above half of the shift into "partly explained" |
| Random genes are the 200 nearest in average expression, not a class of equal width | In a synthetic test the classes left part of the effect of expression in the result |
| The Holm family has a fixed size of ten | A test that cannot be run must not make the others easier to pass |
| Opposite results of the two healthy studies give "inconclusive" | The rule said nothing about this case |

Corrections that the owner asked for with the approval of 1 January 2027, and what came out of them:

| Change | Reason |
|---|---|
| Simulation with healthy differences of -0.010 and -0.019; summary, section 6 and STATE.md corrected | The summary called "inconclusive" the most likely outcome, but that holds only if position explains 0 to 100% |
| Every file that a program reads is bound, the Phase IV freeze and the package versions are checked, and a test fails for an unbound file | Inputs were missing from the lock |
| The GSE44076 anchor is divided by 1.019 | The score genes were selected on the same patients |
| One pipeline for the raw arrays of GSE66407 and GSE44076, as a fixed sensitivity analysis. An opposite outcome makes the overall outcome "inconclusive" | The two datasets were processed differently, and the anchor cannot show that |
| "They rarely get it" removed for stage I; the two counts of stage I and II recorded in F31 | The paper does not say how the stage was determined |
| Distance factor (distance - 1) / 21.5, now 0.56 instead of 0.60 | The near sample is 1 cm from the tumor |
| New outcome "over-explained" with its own sentence | A residual below zero must not be reported simply as "explained" |
| Rule for a reply of the GSE90627 authors | Its use must be fixed before the data are opened |
| Anesthesia list left out | Decision of the owner |
| Fewer than five people give "inconclusive" instead of an error | Found in a run on random numbers in the real file formats |
| Data files are compared by uncompressed content; the NCBI gene table is kept in the repository | GEO packs files again and NCBI changes the table daily, so the same files could not be fetched later |
| The programs need the link to the registration | So that no data are opened before it |
