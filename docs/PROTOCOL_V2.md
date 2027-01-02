# Protocol v2

Status: approved by the owner on 1 January 2027, with the corrections in [PROTOCOL_V2_DEVIATIONS.md](PROTOCOL_V2_DEVIATIONS.md). It is frozen
only if `results/protocol_v2/FREEZE.json` exists. No expression value of a new dataset was opened to write it. The file formats were tested on copies with random
numbers in place of the expression values (section 13). The programs refuse real data
without that file and without the link to the public registration. Title and thesis of the manuscript stay unchanged.

**In one sentence:** we estimate how much of the near-minus-far tumor shift in GSE90627 remains after subtracting the difference between healthy
rectum and healthy sigmoid, measured with the same score.

**This is estimation, not a test.** At the middle and high spread, "inconclusive" is the most likely outcome of the primary analysis if position explains 0 to
100% of the shift. If the score falls toward the rectum, as F1 suggests, "not explained" is the most likely outcome (section 6).

Code: [`experiments/protocol_v2`](../experiments/protocol_v2). Settings: [`config.yaml`](../experiments/protocol_v2/config.yaml). Simulated and synthetic
results: [`results/protocol_v2`](../results/protocol_v2).

## 1. What is estimated (A)
**Primary estimand.** Residual = mean near-minus-far shift in GSE90627 minus the mean healthy difference, rectum minus sigmoid, in GSE66407.
Both are differences in the tumor-direction score, with one value per person.

- Interval: 95%, two-sided, from both standard errors (Welch-Satterthwaite t). In simulations it holds the true value in 94.7 to 95.4% of
  studies, also with heavy tails ([`interval_coverage.csv`](../results/protocol_v2/interval_coverage.csv)).
- Secondary: percent explained = 100 x healthy difference / shift, with Fieller's interval. The ratio is unstable when the shift is small, so no
  conclusion rests on it.
- The shift in GSE90627 is known already: +0.0351 (standard error 0.0072, 32 patients, 171 genes). It is calculated again with the common genes of
  section 3, so it will change slightly. The stored value stays as it is.

## 2. Datasets (B)
Chosen from records and papers, before any expression value was opened.

| Role | Dataset | People without cancer | Tissue and platform | Reason |
|---|---|---|---|---|
| Near and far | GSE90627 | none; 32 patients with rectal cancer | Whole mucosa, Agilent array | The only open cohort with a near and a far sample, the tumor site and recorded distances |
| **Primary** healthy | GSE66407 | 14 with rectum and sigmoid | Whole mucosa biopsies, array HG-U219 | Same tissue layer as GSE90627, and an array like GSE90627 |
| Replication | SRP068609 | 17 with rectum (10 to 12 cm) and sigmoid (30 to 35 cm) | Separated epithelium, RNA-seq | Same contrast, and the only set with measured heights. Different tissue and method |
| Third scenario | GSE319878 | 57 with rectum and left colon | Whole mucosa, RNA-seq | The only large set for left colon |
| Described only | SRP068609, stroma | 14 | Separated stroma, RNA-seq | Shows whether a difference comes from the stroma |

- The studies differ in tissue and method, so **no common effect is assumed**. Each is reported alone, then as the plain average of the two, which
  describes these two studies only.
- Two studies cannot estimate heterogeneity. No heterogeneity variance is reported. The difference between the two studies is reported with its interval.
- GSE97689 has no recorded segment and no distance. H1 is not calculated there.
- In GSE319878 the code S may mean sigmoid (INFERRED). The paper calls these samples left colon.
- Not used: GSE193677 and GSE105074 (right colon, almost no sigmoid), GSE48634 (12 people with descending colon and rectum, far fewer than GSE319878),
  GSE76987 (used for F1). They are not opened, also not if the result is unwelcome.

## 3. One score on one set of genes (C)
- **Genes.** The signature has 200 genes. The common set holds the 162 genes (82 up, 80 down) that every platform measures, inside a common background of
  9,128 genes ([`genes.csv`](../experiments/protocol_v2/genes.csv)). It was built from annotation files only. The same genes count in every dataset. A gene
  that is missing in one dataset is dropped from all. If a dataset measures less than 95% of them, that analysis stops and is reported as not possible.
- **Score.** Genes are ranked within each sample inside the background. The score is the mean percentile, reversed for falling genes.
- **Are the units comparable?** Two checks, both relative to GSE90627:
  1. *Known change.* Every score gene is moved by 0.5 log2 in its own direction. The score must respond 0.80 to 1.25 times as strongly.
  2. *Real contrast.* Tumor minus normal mucosa on the same platform: GSE44076 for HG-U219, TCGA COAD and READ for RNA-seq. The ratio must lie between 0.67
     and 1.5. The first check cannot see an array that compresses real differences; the dry run shows that the second one can.
- **The HG-U219 anchor may be inflated.** The score genes were selected on tumor against adjacent mucosa in GSE44076, and the anchor comes from the same 98
  patients. To estimate this, the 200 genes were selected again in 500 random halves of these patients: the difference was 0.320 in the selecting half and 0.314 in the other, a factor of
  **1.019** ([`anchor_inflation.csv`](../results/protocol_v2/anchor_inflation.csv)). The GSE44076 anchor is divided by 1.019 before the check and before any
  rescaling. Both ratios are reported. The halves show only the part that comes from chance. Genes that suit this cohort, laboratory or platform
  favor both halves alike, so the true inflation can be larger.
- **The anchor tests the platform, not the processing.** GSE44076 was processed with RMA in R and the probe sets of the manufacturer. GSE66407 was processed with RMA in Affymetrix
  Power Tools and probe sets regrouped by Ensembl gene, together with arrays of patients with bowel inflammation.
- **Fixed sensitivity analysis for that.** The raw arrays of both are processed by one program ([`arrays.py`](../experiments/protocol_v2/arrays.py)): RMA, manufacturer probe sets, the same gene
  table, only the 43 and 196 arrays that are used here. The residual and both scale checks are calculated again. On the 246 arrays of GSE44076, which are open already, the program agrees with
  the authors' values (median difference 0.008 log2, correlation 0.99998). If the raw arrays and the deposited values give opposite outcomes, the overall outcome is
  "inconclusive" (section 6). Any other difference in the outcome is stated in the abstract.
- **The RNA-seq anchor is bulk tissue.** TCGA measured whole tumor and mucosa, while SRP068609 is separated epithelium. For SRP068609 the check covers the method,
  not this difference in tissue.
- **If a check fails:** the healthy difference is also rescaled by the ratio of the real contrast. The outcome counts only if both versions agree.
  Otherwise it is "inconclusive", and no percent is given.
- **Tipping points.** The primary analysis is repeated with the healthy difference multiplied by 0.5 to 2.
- Limit: the second check compares different patients, so a ratio near 1 supports comparable units but does not prove them.

## 4. Where was the far sample? (D)
The height of the tumor is unknown. The far samples lie 6 to 30 cm from the tumor (median 12). With a rectum of 15 cm:

| Tumor height above the anus | 0 cm | 3 cm | 5 cm | 8 cm | 10 cm or more |
|---|---|---|---|---|---|
| Patients whose far sample lies above the rectum, of 32 | 9 | 15 | 19 | 27 | 32 |

| Scenario | Expected healthy difference | Healthy data |
|---|---|---|
| Far sample in the rectum | Zero by assumption | None. Its outcome is a definition, not a finding |
| **Far sample in the sigmoid (primary)** | Rectum minus sigmoid | GSE66407; SRP068609 |
| Far sample in the left colon | Rectum minus left colon | GSE319878 |

All three are reported side by side. Sigmoid is primary because more than half of the far samples lie above the rectum once the tumors sit at 5 cm or higher. This choice uses
distances only. The heights themselves stay unknown, so the choice is an assumption.

Sensitivity analyses: (a) the healthy difference shrinks in proportion to distance, mean factor 0.56: (distance - 1 cm) / 21.5 cm, at most 1, because the near
sample lies 1 cm from the tumor and the two biopsies in SRP068609 are 21.5 cm apart; (b) only the nine patients whose far sample lies above 15 cm at any tumor height; (c) the shift against distance. An increase
with distance fits position and a field effect alike, so (c) cannot tell them apart.

No open dataset separates lower from upper rectum. The healthy rectum of SRP068609 is middle to upper rectum (10 to 12 cm). Near a low tumor the
true position effect could be larger or smaller than any estimate here.

## 5. One value per person (E)
1. Duplicate samples of the same person, visit and site are averaged.
2. The two sites are subtracted **within a visit**. A visit with one site only is left out.
3. The visits of a person are averaged. A person without a complete visit is left out.

SRP068609 is a crossover trial of lignan and placebo. Both sites of a visit share period and treatment, so these cancel in the difference if they
act alike on both sites. Two analyses check that: placebo visits only (17 people) and first visits only (17 people).
With fewer than five people a comparison gets no interval, and its outcome is "inconclusive".
RNA-seq samples with less than one million counted reads are left out before pairing. In GSE66407 person 6 has two rectal arrays (averaged), and the biopsy
numbers of person 53 are out of order (kept; one analysis without). Where sex genes disagree within a person, one analysis leaves that person out.

## 6. Decision rule (F)
Checked in this order, with 95% intervals. Margin: 0.0175.

| Outcome | Rule |
|---|---|
| Over-explained | The whole interval of the residual lies below zero: position predicts more than was observed. Never reported simply as "explained" |
| Not explained | The whole interval of the residual lies above the margin: more than half of the shift remains |
| Partly explained | The intervals of the residual and of the healthy difference both lie above zero |
| Explained | The whole interval of the residual lies below the margin: less than half remains |
| Inconclusive | Everything else |

"Explained" therefore means that position could account for more than half of the shift, not for all of it. "Over-explained" is a warning about the
comparison: the far samples may have been lower than assumed, the datasets may not be comparable, or something else lowers the score near the tumor.

**Why this margin.** It is half of the known shift, so it answers "most of it or not". It also matches the known difference between healthy left and right
colon (0.019), and it is 6% of the distance between tumor and normal mucosa (0.313). It was chosen with knowledge of the shift, but without
knowledge of any sigmoid-rectum difference. A third and two thirds of the shift are simulated as alternatives.

**How likely is each outcome?** 20,000 simulated studies per line, with the shift at its known value
([`decision_probabilities.csv`](../results/protocol_v2/decision_probabilities.csv)). The spread is unknown until the data are opened; the three values come from published studies
and our own data.

| Healthy data | Spread | True healthy difference (share of the shift) | Over-explained | Explained | Partly | Not explained | Inconclusive |
|---|---|---|---|---|---|---|---|
| GSE66407 (primary) | low | -0.019 (-54%) | 0% | 0% | 0% | **100%** | 0% |
| GSE66407 (primary) | low | -0.010 (-28%) | 0% | 0% | 0% | **99%** | 1% |
| GSE66407 (primary) | low | +0.000 (0%) | 0% | 0% | 3% | **56%** | 42% |
| GSE66407 (primary) | low | +0.018 (50%) | 0% | 0% | **52%** | 0% | 48% |
| GSE66407 (primary) | low | +0.035 (100%) | 0% | **55%** | 0% | 0% | 45% |
| GSE66407 (primary) | middle | -0.019 (-54%) | 0% | 0% | 0% | **98%** | 2% |
| GSE66407 (primary) | middle | -0.010 (-28%) | 0% | 0% | 0% | **83%** | 17% |
| GSE66407 (primary) | middle | +0.000 (0%) | 0% | 0% | 2% | 35% | **64%** |
| GSE66407 (primary) | middle | +0.018 (50%) | 0% | 0% | 8% | 0% | **91%** |
| GSE66407 (primary) | middle | +0.035 (100%) | 0% | 34% | 0% | 0% | **66%** |
| GSE66407 (primary) | high | -0.019 (-54%) | 0% | 0% | 0% | **80%** | 20% |
| GSE66407 (primary) | high | -0.010 (-28%) | 0% | 0% | 0% | **53%** | 47% |
| GSE66407 (primary) | high | +0.000 (0%) | 0% | 0% | 0% | 22% | **78%** |
| GSE66407 (primary) | high | +0.018 (50%) | 0% | 1% | 0% | 1% | **98%** |
| GSE66407 (primary) | high | +0.035 (100%) | 1% | 20% | 0% | 0% | **79%** |
| SRP068609 (replication) | low | -0.019 (-54%) | 0% | 0% | 0% | **100%** | 0% |
| SRP068609 (replication) | low | -0.010 (-28%) | 0% | 0% | 0% | **100%** | 0% |
| SRP068609 (replication) | low | +0.000 (0%) | 0% | 0% | 3% | **61%** | 36% |
| SRP068609 (replication) | low | +0.018 (50%) | 0% | 0% | **59%** | 0% | 41% |
| SRP068609 (replication) | low | +0.035 (100%) | 0% | **60%** | 0% | 0% | 40% |
| SRP068609 (replication) | middle | -0.019 (-54%) | 0% | 0% | 0% | **99%** | 1% |
| SRP068609 (replication) | middle | -0.010 (-28%) | 0% | 0% | 0% | **88%** | 12% |
| SRP068609 (replication) | middle | +0.000 (0%) | 0% | 0% | 2% | 39% | **59%** |
| SRP068609 (replication) | middle | +0.018 (50%) | 0% | 0% | 15% | 0% | **85%** |
| SRP068609 (replication) | middle | +0.035 (100%) | 0% | 38% | 0% | 0% | **62%** |
| SRP068609 (replication) | high | -0.019 (-54%) | 0% | 0% | 0% | **87%** | 13% |
| SRP068609 (replication) | high | -0.010 (-28%) | 0% | 0% | 0% | **61%** | 39% |
| SRP068609 (replication) | high | +0.000 (0%) | 0% | 0% | 0% | 24% | **76%** |
| SRP068609 (replication) | high | +0.018 (50%) | 0% | 1% | 0% | 1% | **98%** |
| SRP068609 (replication) | high | +0.035 (100%) | 1% | 23% | 0% | 0% | **76%** |
| GSE66407 and SRP068609, average | low | -0.019 (-54%) | 0% | 0% | 0% | **100%** | 0% |
| GSE66407 and SRP068609, average | low | -0.010 (-28%) | 0% | 0% | 0% | **100%** | 0% |
| GSE66407 and SRP068609, average | low | +0.000 (0%) | 0% | 0% | 3% | **74%** | 24% |
| GSE66407 and SRP068609, average | low | +0.018 (50%) | 0% | 0% | **74%** | 0% | 26% |
| GSE66407 and SRP068609, average | low | +0.035 (100%) | 0% | **73%** | 0% | 0% | 27% |
| GSE66407 and SRP068609, average | middle | -0.019 (-54%) | 0% | 0% | 0% | **100%** | 0% |
| GSE66407 and SRP068609, average | middle | -0.010 (-28%) | 0% | 0% | 0% | **98%** | 2% |
| GSE66407 and SRP068609, average | middle | +0.000 (0%) | 0% | 0% | 2% | **52%** | 45% |
| GSE66407 and SRP068609, average | middle | +0.018 (50%) | 0% | 0% | 45% | 0% | **55%** |
| GSE66407 and SRP068609, average | middle | +0.035 (100%) | 0% | **50%** | 0% | 0% | 50% |
| GSE66407 and SRP068609, average | high | -0.019 (-54%) | 0% | 0% | 0% | **98%** | 2% |
| GSE66407 and SRP068609, average | high | -0.010 (-28%) | 0% | 0% | 0% | **83%** | 17% |
| GSE66407 and SRP068609, average | high | +0.000 (0%) | 0% | 0% | 1% | 35% | **64%** |
| GSE66407 and SRP068609, average | high | +0.018 (50%) | 0% | 0% | 6% | 0% | **94%** |
| GSE66407 and SRP068609, average | high | +0.035 (100%) | 0% | 34% | 0% | 0% | **66%** |
| GSE319878 (left colon) | low | -0.019 (-54%) | 0% | 0% | 0% | **100%** | 0% |
| GSE319878 (left colon) | low | -0.010 (-28%) | 0% | 0% | 0% | **100%** | 0% |
| GSE319878 (left colon) | low | +0.000 (0%) | 0% | 0% | 2% | **87%** | 11% |
| GSE319878 (left colon) | low | +0.018 (50%) | 0% | 0% | **86%** | 0% | 14% |
| GSE319878 (left colon) | low | +0.035 (100%) | 0% | **86%** | 0% | 0% | 14% |
| GSE319878 (left colon) | middle | -0.019 (-54%) | 0% | 0% | 0% | **100%** | 0% |
| GSE319878 (left colon) | middle | -0.010 (-28%) | 0% | 0% | 0% | **100%** | 0% |
| GSE319878 (left colon) | middle | +0.000 (0%) | 0% | 0% | 2% | **66%** | 32% |
| GSE319878 (left colon) | middle | +0.018 (50%) | 0% | 0% | **66%** | 0% | 34% |
| GSE319878 (left colon) | middle | +0.035 (100%) | 0% | **65%** | 0% | 0% | 35% |
| GSE319878 (left colon) | high | -0.019 (-54%) | 0% | 0% | 0% | **100%** | 0% |
| GSE319878 (left colon) | high | -0.010 (-28%) | 0% | 0% | 0% | **96%** | 4% |
| GSE319878 (left colon) | high | +0.000 (0%) | 0% | 0% | 2% | 48% | **50%** |
| GSE319878 (left colon) | high | +0.018 (50%) | 0% | 0% | 36% | 0% | **64%** |
| GSE319878 (left colon) | high | +0.035 (100%) | 0% | 46% | 0% | 0% | **54%** |

The differences of -0.010 and -0.019 stand for a score that falls toward the rectum; -0.019 is the known difference between healthy left and right colon (F1).

- **Primary analysis, position explains 0 to 100%:** "inconclusive" is the most likely outcome at the middle and high spread, with 64 to 98%.
- **Primary analysis, score falls toward the rectum:** "not explained" is the most likely outcome at every spread. At the middle spread a true difference of
  -0.010 gives "not explained" in 83% of studies and -0.019 in 98%.
- H1 is therefore reported as an estimate with its interval. The label is added, but the abstract leads with the numbers.
- "Partly explained" is almost out of reach for the primary analysis unless the spread is low.
- The shift is known, so each outcome belongs to a range of the healthy difference
  ([`required_healthy_difference.csv`](../results/protocol_v2/required_healthy_difference.csv)). At the middle spread the primary analysis says "not explained" at -0.003 or
  less, "explained" only at +0.038 or more, **which is more than the shift itself**, and "over-explained" at +0.056 or more.

**When analyses disagree.** The primary result counts. If the second healthy study, or the analysis from raw arrays, says the opposite, the overall
outcome is "inconclusive". Opposite means "not explained" on one side and "explained" or "over-explained" on the other.

## 7. What we already know (G)
This protocol is not blind. The main cohorts were analyzed before, so **every test here is post hoc**.

- GSE90627 and GSE37175 were first analyzed on **6 December 2026**, in the exploratory Task B work (`results/SPATIAL-B-02`, `results/HANDLE-B-02`). In GSE90627, FOS
  ranked higher at 1 cm than at the proximal end (0.047, 95% CI 0.021 to 0.072, Holm P = 0.016), and so did a score of the four measured panel genes (0.025, 0.005 to 0.044, Holm P = 0.12).
- F1: the score is lower in healthy left than right colon (-0.019, 10 of 10 people). GSE315715: near adenomas the score tends to be lower in rectum than in
  colon (AUC 0.30, 0.06 to 0.59). Both suggest that the score **falls** toward the rectum, while it rises toward the tumor.
- **"Not explained" is therefore partly expected.** If the score falls toward the rectum by 0.010 or 0.019, the rule gives it in 83% or 98% of simulated
  studies at the middle spread. Such a result repeats what is known. It is **not** a confirmation of H3.
- F2: near and far labels and probes are correct. HOXD10 and HOXD13 rise toward the tumor, HOXB13 little, PRAC1 not at all.
- F3, F10, F12: the marker-adjusted shift depends on one patient in GSE97689 and is not resolved in GSE90627.
- Stress genes and genes of sampling depth also rise toward the tumor in GSE90627 (section 8).
- F13: from 5 cm to 1 cm the score rises by +0.021 while the markers hardly move. **Post hoc.** It is described only, and never as support for a field effect.
- Reference 5: 851 genes differ with anesthesia, 14 with the sampling method, and one with a delay of 45 to 90 minutes. A weak result for delay is thus
  partly expected too.
- F4: the delay signature of GSE37175 reaches only 0.630 in Task B. The gene statistics of adjacent against healthy mucosa (GSE44076) are known as well.
- SRP068609: a published table for 10 of its 17 people (Knight 2016) was read. HOXD9 to HOXD12 are 5 to 6 times higher in sigmoid than in rectum there.
  Otherwise we have seen no expression value and no score of GSE66407, SRP068609 or GSE319878.

The full list is in [PHASE2_SEARCH.md](PHASE2_SEARCH.md), "Results already known".

## 8. Other explanations for a residual (H)
Listed before the result is known. A residual would not choose between them, and would not prove field cancerization.

| Explanation | What the public records say | What we can do |
|---|---|---|
| **Neoadjuvant treatment** (F31) | The GEO record, the paper and its supplement of GSE90627 do not mention it. Radiotherapy is common before rectal surgery and would act most near the tumor | Describe the 12 stage I patients alone. This cannot exclude it: the paper does not say whether the stage is pathological or clinical. If it is pathological, tumors downstaged by treatment may be in this group. The stages are also uncertain: Table 1 counts 15 patients in stage I and II, the supplement 21. The owner asks the authors (section 11) |
| Stray tumor cells in the near sample | Near is 1 cm from the tumor. The score rises by 0.021 between 5 cm and 1 cm (F13), which stray cells, position or a field effect could all cause | Nothing decisive |
| Ischemia | Both samples come from one resection, so the delay is similar, but the blood supply may differ. **Stored:** stress genes rise toward the tumor as well, +0.036 (0.013 to 0.060), with 75% of them measured | Stated next to the residual |
| Inflammation around the tumor | Not recorded | Nothing decisive |
| Sampling depth | Not recorded; HOXD10 is higher in the crypt bottom. **Stored:** genes of sampling depth rise too, +0.036 (0.007 to 0.066), with 56% of them measured | Stated next to the residual; stroma of SRP068609, described |
| Position inside the rectum | No open data for the lower rectum | Stated as a limit |
| Different people, countries and methods | Healthy people and patients come from different studies | Two healthy studies; scale checks |

## 9. Position markers (I)
**The primary analysis uses no marker.** F2 shows that published directions of these genes conflict.

Secondary, for F2: the difference between healthy rectum and sigmoid for HOXB13, HOXD10, HOXD13 and PRAC1 in GSE66407 (tested), and in the other sets and
for HOXD8, HOXD9 and HOXD12 (described).

- **Detection floor.** Arrays: the 95th percentile of olfactory receptor genes, which mucosa does not express, in each array. RNA-seq: 10 reads. Values below the
  floor are set to it.
- Detected in at least half of the people at both sites: size and direction. At one site only: direction, and the size is a lower limit. At neither:
  "below the detection floor", without a number or a test.
- **PX3.** Every marker analysis of GSE97689 is shown with and without this patient. Neither version is called the correct one.
- For F3 we also show, for both tumor cohorts, leave-one-patient-out, leave-one-marker-out, HC3 and bootstrap intervals, a common slope, a correction for unreliable
  markers, and crypt top and bottom apart. These are intervals, without new tests.

## 10. Procurement, H2 (J), and the remaining analyses
- **Statistic.** Mean moderated t of adjacent against healthy mucosa in GSE44076 (stored), signed by the published direction of each gene. It is compared with
  10,000 random sets of genes with similar average expression. Genes are correlated, so the reported P value includes that correlation (CAMERA).
- **Delay:** the 50 most increased and 50 most decreased genes between the first and last time after resection in normal mucosa
  (GSE37175: 15 patients, of whom the 14 with both times are used). Reported whatever it shows.
- **Biopsy against resection:** ten genes with a published direction (PMC4294341, PMC4519187). Ten genes give little power, and the biopsy was already taken under
  anesthesia. A weak result is no evidence of absence.
- **Anesthesia is left out** (decision of the owner). The gene list of reference 5 cannot separate it from surgery: all 298 stripped samples come from surgery and all 126
  biopsies from the rectum, and the authors name site, method and cancer status as collinear (F29). The manuscript makes no claim on anesthesia.
- **Enrichment is not causation.** It shows that genes overlap, not that procurement caused the difference. Storage time (F30) cannot be tested.
- **Bias analysis.** How many times the measured delay effect would be needed to produce the GSE44076 difference, and the largest share of it that delay could match. The
  true procurement effect cannot be identified from these data.
- **Classifier (F6).** 200 permutations that repeat the choice among the three models, with five repeats for the real and every permuted data set. Fits that do not
  converge are counted.
- **Power.** The smallest healthy difference that each dataset could find with 80% power, from the observed spread.

## 11. Number of tests and changes (K)
- **One primary analysis:** the residual of section 1, scenario sigmoid, GSE66407.
- **Ten secondary tests** with Holm correction: three healthy differences, four markers in GSE66407, two gene sets, one classifier. A test that cannot be run counts as
  P = 1, so the family does not shrink.
- Everything else is described with intervals and without P values.
- Changes after the freeze go to [PROTOCOL_V2_DEVIATIONS.md](PROTOCOL_V2_DEVIATIONS.md) with date, reason and what was known. The planned result is always reported as well.
- **Files hashed at the freeze:** this protocol, everything in `experiments/protocol_v2`, the older programs it uses, every other repository file that a program reads, the list of package
  versions, and every downloaded data file before it is opened. A test fails if a program reads a file that is not on the list. The programs stop if a file is missing from the list, is not expected or has
  changed, if the Phase IV freeze no longer holds, or if a package has another version. Packed data files are compared by their content, because GEO packs them again from time to time.
- The first run on real data writes its time, the registration link and the hashes to `results/protocol_v2/OPENED.json`.

**Reply from the authors of GSE90627.** The owner asks them about treatment, tumor height and stage. We do not wait for a reply, and the primary analysis does not change either way.
- *Before the data are opened*, a reply may add **one** sensitivity analysis, the first of these that it allows:
  1. Treatment is given for each patient: the primary analysis with the patients who had no treatment before surgery.
  2. Otherwise, tumor height is given for each patient: the primary analysis with the patients whose far sample lies above 15 cm (height plus distance).

  With fewer than 10 patients the reply is described without this analysis. Information about the stage alone changes the text only. The reply goes into
  [`gse90627_reply.csv`](../experiments/protocol_v2/gse90627_reply.csv), which is empty at the freeze, and `freeze.py reply` records its hash once.
- *After the data are opened*, using a reply is a deviation and is logged as one.

## 12. Conclusion sentences written in advance (L)
Brackets are filled with the results. All five hold only if the distant samples came from the sigmoid, and the abstract says so. In every case the next sentence gives the replication, the average and the other two scenarios.

**Over-explained.** "The difference between healthy rectum and sigmoid was [x] (95% CI), larger than the near-tumor shift of [s], so that the residual was [r] (95% CI), below zero; if the distant samples came
from the sigmoid, bowel position predicts more than was observed, which gives no support for a tumor-related increase but also questions whether the two sets of samples are comparable."

**Explained.** "The score difference between healthy rectum and sigmoid was [x] (95% CI), so that [r] (95% CI) of the near-tumor shift of [s] remained; if the distant
samples came from the sigmoid, bowel position could account for more than half of this shift, and these data give no support for a tumor-related gradient of that size."

**Partly explained.** "Healthy rectum and sigmoid differed in the same direction by [x] (95% CI), and [r] (95% CI) of the near-tumor shift of [s] remained; if the distant samples came from the sigmoid, bowel position could
account for part of the shift, and the cause of the rest is unresolved."

**Not explained.** "The difference between healthy rectum and sigmoid was [x] (95% CI) and left [r] (95% CI) of the near-tumor shift of [s], more than half of it; if the distant samples came from the sigmoid, bowel position
does not account for most of the shift, which earlier data had suggested, and its cause remains unresolved, because treatment, stray tumor cells, ischemia, inflammation and position
inside the rectum were not measured."

**Inconclusive.** "The difference between healthy rectum and sigmoid was [x] (95% CI) and left [r] (95% CI) of the near-tumor shift of [s]; with [n] people without cancer this estimate is too
imprecise to say whether bowel position accounts for the shift."

If the analysis from raw arrays gives another outcome, this sentence follows: "The result depended on how the arrays were processed: from the raw arrays the residual was [r] (95% CI)."

If the healthy difference clearly has the opposite sign, the sentence for "not explained" starts with: "The score was lower, not higher, in healthy rectum than in sigmoid, [x] (95% CI), ..."

**Consequences for the thesis, decided by the owner at the gate of Phase 4:**
- Healthy difference clearly of the opposite sign: withdraw "position explains the gradient". The cause is unresolved, which is not proof of cancer.
- Explained: the position argument can stay, now with this evidence.
- Over-explained: the position argument is not strengthened. The likely reasons are named, and the comparison is called doubtful.
- Partly explained or inconclusive: say exactly that. The claims that the audit found unsupported are withdrawn in any case.

## 13. Tests on synthetic data
[`dry_run.py`](../experiments/protocol_v2/dry_run.py) writes files in the real formats with a known answer and runs the whole H1 program
([`synthetic_dry_run.csv`](../results/protocol_v2/synthetic_dry_run.csv)).

| Case | True residual | Estimate (95% CI) | Tumor check | Outcome | From raw arrays | Overall |
|---|---|---|---|---|---|---|
| Position explains nothing | +0.035 | +0.034 (+0.031 to +0.037) | 1.00 | not explained | not explained | not explained |
| Position explains half | +0.018 | +0.019 (+0.015 to +0.024) | 0.99 | partly explained | partly explained | partly explained |
| Position explains all | +0.000 | +0.001 (-0.002 to +0.005) | 1.01 | explained | explained | explained |
| Score falls toward the rectum | +0.057 | +0.058 (+0.054 to +0.062) | 1.02 | not explained | not explained | not explained |
| Position explains all, HG-U219 halves every change | +0.000 | +0.021 (+0.018 to +0.024) | 0.53 | inconclusive | inconclusive | inconclusive |
| All, with the middle published spread | +0.000 | -0.005 (-0.022 to +0.013) | 1.04 | explained | explained | explained |
| Position predicts more than the shift | -0.023 | -0.021 (-0.025 to -0.017) | 1.02 | over-explained | over-explained | over-explained |
| Position explains all; only the deposited GSE66407 values are compressed | +0.000 | +0.025 (+0.021 to +0.028) | 1.02 | not explained | explained | inconclusive |

The last case shows why the raw arrays are processed again: the deposited values alone would have given a wrong "not explained". The fifth case shows why the second scale check is needed: compression would have turned "explained" into "not explained". In the sixth case the spread is realistic; the
correct label is then partly luck, as section 6 shows.

The program for H2, robustness, bias and classifier also runs from start to end on synthetic files (`tests/test_protocol_v2.py`). It finds a planted delay effect of the
right size and calls no random set significant. There the stored statistics of GSE44076 were replaced by random numbers, so no real H2 result exists yet.

**Format test, 1 January 2027.** To test the programs on the real file formats, a script made temporary copies of the files of GSE66407, SRP068609, GSE319878 and TCGA with random numbers in
place of the expression values. In the copies of 43 raw arrays of GSE66407 only the intensities were replaced; the other measurements of each array cell (standard deviation and number of
pixels) and the file headers stayed in. No program used them, and no real value was shown or analyzed. The copies existed for 33 minutes and were deleted on the same day. The scripts, their output
and the full account are in [reports/protocol_v2_format_test](../reports/protocol_v2_format_test/README.md).

## 14. Public registration
The registration is deposited on Zenodo after the freeze and before any data are opened. It follows the questions of the OSF template "Secondary Data Preregistration". It says that the near-far
shift was known and that the analysis is post hoc. Only the owner can publish it. The programs need its DOI in `results/protocol_v2/REGISTRATION.txt`.
