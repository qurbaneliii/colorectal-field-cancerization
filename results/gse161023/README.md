# GSE161023: exploratory matched-collection check of Task B

Run on 2026-12-29, following the owner's plan in `frozen/PLAN.md`.

## Result: not shown (method assumed)

The GSE44076 Task B signal was **not shown** in right-colon normal mucosa from 106 CRC and 7 cancer-free patients.
By the plan's own rule, this is not evidence that there is no field effect.

| Analysis | ROC AUC | 95% interval | Random panels, 95th percentile |
|---|---|---|---|
| **Primary: locked five-gene panel** | **0.476** | 0.261-0.709 | 0.719 |
| Without the 17-year-old control (6 controls) | 0.388 | 0.220-0.575 | 0.712 |
| 24 handling-stress genes | 0.652 | 0.381-0.888 | 0.722 |

- The primary interval includes 0.5, and 61% of random panels scored at least as high. Neither condition in the plan is met.
- Tier 1 genes: 69 of 107 (64.5%) change in the same direction as in GSE44076. Shuffled labels give a median of
  54.2% and a 95th percentile of 76.6% (one-sided P = 0.28). This is not distinguishable from chance.
- All five panel genes, all 24 stress genes and all 107 Tier 1 genes were measurable.

| Panel gene | Direction in GSE44076 | AUC in that direction |
|---|---|---|
| DYNC1H1 | Higher in adjacent | 0.717 |
| FOS | Higher in adjacent | 0.633 |
| SNORA12 | Lower in adjacent | 0.617 |
| VIP | Higher in adjacent | 0.431 |
| CLC | Lower in adjacent | 0.368 |

## What it means

- The near-perfect separation in GSE44076 did not carry over to this comparison. That fits the concern that much of it
  came from how the samples were collected, but does not prove it. The array platform and the patients also differ.
- A moderate field effect remains possible. With seven controls the interval reaches 0.71.
- It cannot be used to claim that field cancerization is absent, or that the panel is validated.

## Checks

| Check | Result |
|---|---|
| Sample counts | 106 and 7, as planned. All 481 samples match a matrix column |
| Sample mapping | XIST and RPS4Y1 separate the recorded sexes perfectly |
| Panel probes | Each detected (P < 0.05) in at least 105 of 113 samples |
| Separate recalculation | Same AUCs from the saved scores. 0.477 without normalisation, ranking all probes |
| Same score in deposited GSE44076 data (**not in the plan**, added afterwards) | AUC 1.000, so the score itself works. These are the data that chose the panel |

## Limits

- **Collection method is assumed.** The preprint's abstract says mucosa was stripped from resected specimens or taken by
  rectal biopsy, which fits right-colon samples being resections. I could not open the full text, so the plan's statement
  that all proximal samples were stripped was not checked there. No per-sample field confirms it.
- The controls had surgery for unrecorded reasons, so they may not have healthy colons.
- Left-colon samples were not analysed, as planned.
- The plan states that it was written before expression values were opened. I can confirm only that details it left open
  were fixed and hashed before any CRC comparison was run (`frozen/EXECUTION_NOTES.md`, `frozen/FROZEN.txt`).

## Files

| File | Content |
|---|---|
| `frozen/` | Plan, execution notes, hashes, and the original script with its output, kept unchanged |
| `samples.csv` | GEO metadata of all 481 samples. `sex_code` 1 is female, inferred from XIST. Submitter contact details were left out |
| `results.json`, `scores.csv`, `tier1_directions.csv` | Output of `experiments/gse161023/run_analysis.py`, which reproduces the frozen output |

`FROZEN.txt` also lists `meta.csv`, a fuller metadata table that is not committed. The check on GSE44076
data was run once and is not part of the script. To repeat the analysis, run `make matched-collection`.
