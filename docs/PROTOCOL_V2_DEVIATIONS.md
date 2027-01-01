# Changes to protocol v2

Frozen on 1 January 2027 at 21:44 UTC (commit `0c5b855`).

**After the freeze:** none.

Note: the first comment line of the frozen `config.yaml` still says "DRAFT: not frozen". That comment is out of date and changes no setting. The file stays as it was
frozen.

Rule: every change after the freeze gets one line before its result is read. The planned analysis is still run and reported.

| Date | Section | Change | Reason | What was known at that time |
|---|---|---|---|---|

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
