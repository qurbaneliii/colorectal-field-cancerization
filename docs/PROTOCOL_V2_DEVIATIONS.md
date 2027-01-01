# Changes to protocol v2

**After the freeze:** none. The protocol is not frozen.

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
