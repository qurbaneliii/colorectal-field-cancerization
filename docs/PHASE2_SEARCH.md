# Phase 2: literature and data

1 January 2027, with a second search asked for by the owner on the same day. This phase read records and papers only. No expression
value was opened, and no signature, marker or group difference was calculated.

## Result
1. **Published evidence on the position markers conflicts.** Left against right colon is consistent. For sigmoid against rectum there
   is one direct measurement (HOXD9 to HOXD12 higher in **sigmoid**), and staining suggests HOXD13 is strongest in the **rectum**. For upper
   against lower rectum we found no measurement. F2 stays open in both directions.
2. **H1 can be estimated with open data, but probably not decided.** The healthy difference between sigmoid and rectum can be measured
   well (14 and 17 people). The residual cannot: its 95% interval is about +/-0.02, against an observed shift of 0.035. GSE90627
   alone sets a floor of +/-0.015 that no healthy dataset can lower. An earlier version of this report said that H1 "can be tested".
3. **H2 can be estimated only in part:** delay, and biopsy against resection. Nothing open measures anesthesia alone.
4. **H3 cannot be settled.** It can only be estimated for one rectal cohort, as what remains after H1.
5. **The novelty is weak to modest.** It is a quantitative check of a known problem.

## Marker direction
Fifteen results from twelve sources are in [`marker_evidence.csv`](../results/search_2027/marker_evidence.csv), with sites, people, tissue layer,
method, size, and how each source was read. Tissue that is not tumor only.

| Comparison | Genes | Higher in | People | Layer and method | Source |
|---|---|---|---|---|---|
| **Right against left colon** | HOXB13, HOXD11, HOXD12, HOXD13, PRAC1 | Left | 17 healthy | Mucosa, RNA-seq | Ikuta 2024, full text |
| | PRAC1 (about 10-fold) | Left | 481, most with cancer | Mucosa, arrays | PMID 33937989, abstract |
| | HOXB13 (7.2-fold) | Sigmoid or rectosigmoid, against cecum | 20 with cancer | Mucosa, arrays | PMC1774427, Table 1 |
| | HOXD13, HOXB13 | Distal colon and rectum | Not stated | Epithelium, staining of RNA | Marra 2021, full text |
| | HOXD10, HOXD11, HOXD13, HOXB13 | Rectum, against ascending colon | 8 and 6 healthy | Epithelium, single cells; **activity**, not expression | Preprint rs-7535904, full text |
| **Sigmoid against rectum** | HOXD9, HOXD10, HOXD11, HOXD12 (5.1 to 6.0-fold) | **Sigmoid** | 10 healthy | Epithelium and stroma, RNA-seq | Knight 2016, Table 3 |
| | HOXA3, HOXA5 (0.54 and 0.57) | Rectum | 10 healthy | As above | As above |
| | HOXD13 | **Rectum** "in particular", against distal colon | Not stated | Epithelium, staining of RNA | Marra 2021, full text |
| | HOXB13 | No substantial difference | 38 samples, cancer | Mucosa, PCR | PMC2361828, full text |
| | None | No gene between neighboring segments | 184 specimens | Mucosa, arrays | LaPointe 2008, abstract |
| **Upper against lower rectum** | HOXD12, HOXD13, HOXA11, HOXA13 | Not stated; differs by layer | Not stated | Layers apart, staining | Illig 2013, abstract |

**What this means for F2**
- The conflict is real but not head to head. No source measures HOXD13 or PRAC1 between healthy sigmoid and rectum with numbers.
- HOXD10 and HOXD13 both rise toward the tumor in our cohorts. If Knight et al. are right, lower bowel position predicts a *fall* of
  HOXD10. If Marra et al. are right, it predicts a *rise* of HOXD13. One marker average cannot stand for "position".
- The far samples of GSE90627 lie 6 to 30 cm higher and may come from above the sigmoid. Then the left-right pattern applies instead,
  and position could still explain the rise.
- **Depth matters too.** HOXD10 is higher in the crypt bottom than in the rest of the crypt (PMID 23980595, abstract). GSE97689 samples are
  crypt tops and bottoms, and a biopsy and a resection differ in depth.
- Against all RNA studies, one antibody study calls HOXA13, HOXB13 and HOXD13 silent in normal tissue (PMC6292169).

**Corrections to the second-hand notes**
- Knight et al.: the abstract says HOXA3 is higher in sigmoid, but Table 3 gives 0.54, which is lower. HOXD12 is in the table too.
- Preprint rs-7535904 compares activity calculated from target genes, not expression, and different people at each site.
- "HOXD13 in mucosa only in the caudal rectum" (Illig 2013) is not in the abstract. NOT RUN: the publisher refuses automated reading.
- LaPointe 2008: the 184 specimens are not in GSE9254, which holds 19. The gene names are in the full text, also NOT RUN.

## Data for H1 and their expected precision
Platform, access, overlap and limits of all 30 entries are in [`datasets.csv`](../results/search_2027/datasets.csv).

The spread of the score in these datasets is unknown. We assume three values that this study has already published for paired
differences: 0.016 (GSE76987), 0.027 (GSE90627, 1 cm against 5 cm) and 0.041 (GSE90627, near against far). "Separates" means that
the 95% interval is narrower than 0.03, so it cannot hold both zero and the full shift. All values are in
[`expected_precision.csv`](../results/search_2027/expected_precision.csv), written by `scripts/expected_precision.py`.

| Contrast | Dataset | People without cancer | 95% interval, +/- (low, middle, high spread) | Detectable with 80% power, middle | Separates 0 from 0.03 |
|---|---|---|---|---|---|
| Sigmoid, rectum | **GSE66407** (new) | 14 pairs | 0.0093, 0.0155, 0.0236 | 0.0217 | Only if the spread is low |
| Sigmoid, rectum | **SRP068609**, epithelium | 17 pairs | 0.0083, 0.0138, 0.0210 | 0.0194 | Low or middle spread |
| Sigmoid, rectum | **Both together** | 31 pairs | 0.0059, 0.0098, 0.0150 | 0.0139 | Yes, barely with high spread |
| Sigmoid, rectum | GSE9254 | 4 and 7, one site each | 0.0228, 0.0380, 0.0579 | 0.0529 | **No** |
| Left colon, rectum | **GSE319878** | 57 pairs | 0.0043, 0.0071, 0.0108 | 0.0101 | Yes |
| Left colon, rectum | GSE48634 | 12 pairs | 0.0102, 0.0170, 0.0259 | 0.0238 | Only if the spread is low |
| Right colon, rectum | GSE193677 (new) | 91 pairs | 0.0033, 0.0056, 0.0085 | 0.0080 | Yes |
| Right, left colon | GSE319878 | 57 pairs | 0.0043, 0.0071, 0.0108 | 0.0101 | Yes |
| Right, left colon | GSE139179 | 17 pairs | 0.0083, 0.0138, 0.0210 | 0.0194 | Low or middle spread |
| Right, left colon | GSE44076 healthy donors | 27 and 23, one site each | 0.0092, 0.0153, 0.0233 | 0.0218 | Only if the spread is low |
| Right, left colon | GSE76987 | 10 pairs | 0.0115, 0.0192, 0.0292 | 0.0267 | Already known (F1) |

- **GSE66407 is the closest match.** It has 14 controls with sigmoid and rectum, biopsies in RNAlater and raw arrays of the same type as
  GSE44076. The controls had normal endoscopy, and malignant disease was excluded.
- **GSE9254: verified.** 4 sigmoid and 7 rectum samples, one per person. It can show a direction at most.
- **GSE44076 healthy donors: 23 left and 27 right**, balanced over the three array plates (8 and 8, 7 and 10, 8 and 9). Our first report had the
  two numbers swapped; that is corrected. The cohort is not independent: the score was built from its tumors.
- **GSE76987 (F19): sequencing batch is ruled out as the cause of F1.** The run records name the original files. The right and left sample of each
  of the ten people have consecutive library numbers and were sequenced in the same flow cell and lane. The raw reads are open. The
  date of RNA extraction and the exact segment are not recorded.
- **SRP068609: 10 and 17 people are both right.** The samples come from a crossover trial with 42 people (PMC6669062); its 219 biopsy
  samples equal the 219 biopsy records. Knight et al. report a subset of 10. Rectal epithelium exists for 17, for 16 of them at both visits.
- **SRP068609 is not the lower rectum.** The trial took rectal biopsies at 10 to 12 cm and sigmoid biopsies at 30 to 35 cm from the anus
  (Methods of PMC6669062). That is middle to upper rectum. The 15 cm in Knight et al. is a remark on the rectum in general, seen only in a summary
  of that page, not the biopsy site. GSE66407 and GSE319878 record no height.
- **GSE319878: "left colon" may be the sigmoid.** The sample codes are C, S and R, while the phenotype file and the paper say right, left and rectum.
  INFERRED from the code only.

### Precision of the residual, which is what H1 asks
H1 is about the residual: the near-far shift of GSE90627 (0.035, standard error 0.0072, 32 patients) minus the healthy-segment difference. Both are
uncertain, so the interval is wider than in the table above. "Separates" now means that it cannot hold both zero and 0.035. Values are in
[`expected_residual_precision.csv`](../results/search_2027/expected_residual_precision.csv). The owner calculated the same half-widths
independently with the normal quantile; they agree within 0.001. The t intervals used here are up to 0.002 wider.

| Healthy contrast | Dataset | Pairs | Residual, +/- (low, middle, high spread) | Separates 0 from 0.035 |
|---|---|---|---|---|
| Known exactly | Floor set by GSE90627 | - | 0.0147, 0.0147, 0.0147 | Yes |
| Rectum against sigmoid | GSE66407 | 14 | 0.0169, 0.0206, 0.0269 | Only if the spread is low |
| Rectum against sigmoid | SRP068609, epithelium | 17 | 0.0165, 0.0196, 0.0249 | Only if the spread is low |
| Rectum against sigmoid | GSE66407 and SRP068609 together | 14 + 17 | 0.0157, 0.0174, 0.0206 | Low or middle spread, barely |
| Rectum against left colon | GSE319878 | 57 | 0.0152, 0.0162, 0.0180 | Low or middle spread |
| Rectum against left colon | GSE48634 | 12 | 0.0173, 0.0216, 0.0288 | Only if the spread is low |

Platform and tissue layer also differ between the healthy and the tumor data, which these intervals do not include.

### Other limits of these datasets
- **What no dataset can do.** GSE97689 does not record where its far samples come from, so H1 can only be bounded there. No open data
  compare upper and lower rectum. For one site per person the table assumes the same spread as for pairs.

## Data for H2 and shared donors
- **GSE37175: verified.** 15 patients, 88 arrays of normal mucosa at four times after surgery. It measures delay only, and its result is known (F4).
- **Other delay data:** GSE50746 (4 patients), and EGAD00001015661 (9 patients, 0 to 60 minutes, 44 genes change).
- **Biopsy against resection in the same patients:** gene tables of PMID 25526028 and 26222051 (50 patients). The biopsy was taken under
  anesthesia, so anesthesia is not part of that difference.
- **Reference 5, read in full:** 851 genes differ with anesthesia, 2,515 with site (above against below the splenic flexure) and 14 with the
  sampling method, all at FDR below 0.05. The lists are Supplementary Tables 6 and 8 and Table 6 of the paper. They were not opened.
- **Anesthesia cannot be separated cleanly there.** All 298 stripped samples come from surgery, all 126 biopsies from the rectum. Of 424 people,
  342 had anesthesia, so about 44 biopsies with it stand against 82 without (INFERRED). The paper itself calls site, method and cancer status
  collinear. Its list therefore stands for "anesthesia and everything that goes with surgery".
- **Evidence against a large effect of delay, same paper:** only one gene (TSC22D3) differs when RNA is preserved after 45 to 90 minutes, although
  gene groups for ischemia and cell death are enriched.
- **Storage time is one more difference in GSE44076 (F30).** The patients had surgery from 1996 to 2000. The healthy donors were
  invited prospectively, and all arrays were scanned in August 2010 (PMC9526730 and the raw files). No dataset here measures storage time.
- **Shared donors.** BarcUVa-Seq and GSE44076 both recruited at Bellvitge University Hospital. Shared *samples* are unlikely, because the
  BarcUVa protocols were approved in 2011 and 2015, after the GSE44076 arrays. Whether the same *person* is in both is unknown; no donor key is
  public. All 30 healthy donors of GSE20881 are in GSE11223, and GSE67106 uses donor numbers of GSE66407: each is counted once.

## What this study adds
How each study dealt with the two problems:

| Study | Collection method | Bowel segment | Result |
|---|---|---|---|
| Sanz-Pamplona 2014 (source of GSE44076) | Healthy by colonoscopy, adjacent from the resection margin; the difference is not discussed in the text we searched | Left and right recorded (2022 data paper); not discussed in the text we searched | Adjacent mucosa "activated" by the tumor |
| Aran 2017 (reference 4) | Healthy tissue from autopsies, adjacent from surgery; joint normalization | **Shows that the colon result changes** between sigmoid and transverse | Adjacent tissue lies between healthy and tumor |
| Dampier 2020 | Healthy by colonoscopy, adjacent mostly by surgery; unknown factors removed by surrogate variables; collection is not named as a limit | Not discussed as a cause; distance analysis inconclusive | 1,701 genes called a field effect, TNF, EGR1 and AREG among them |
| Reference 5, 2022 | **Measured:** 851 genes differ with anesthesia | **Measured:** 2,515 genes | Not applied to a tumor contrast; the authors say that cancer status cannot be studied there, because of collinearity |
| PMID 25526028, 26222051 | **Measured** in the same patients | Not the question | Biopsy and resection differ |
| Ikuta 2024 (reference 7) | **Matched:** endoscopic biopsies in patients and healthy people | **Compared within each side** | Still finds differences, mostly with advanced cancer |
| PMID 38062443, 2023 | All surgical | Right colon only, both sides of the tumor pooled | 12 of 770 genes differ at 1 cm |
| PMID 42891902, 2026 | All surgical | Not stated | No gene differs between 3-5 cm and 10 cm or more; a trend model finds some |
| PMID 42325264, 2026 | Healthy and adjacent tissue from different studies; batch correction, collection not named as a limit | GSE90627 by distance, without segment | Gene panels for "tumor-associated" normal tissue |

**Not new:** that site, delay and collection change expression; that adjacent and healthy mucosa differ; that the colon result depends on the
healthy site (Aran); that a batch tied to class misleads a classifier (Soneson 2014).

**Possibly new (INFERRED from the records found):**
1. Site and collection effects are measured in people without cancer **with the same fixed score** as the tumor contrast, with intervals.
2. The near-far gradient is compared with a prediction from healthy segments, not only adjusted with a few marker genes.
3. The position markers used for such adjustments are shown to have conflicting published directions.

**Assessment.** The novelty is weak to modest. No single part is new; the contribution is the joint, quantitative test. Ikuta 2024 has the better
design for the disease question, and its result limits ours: with matched collection, some difference between patients and healthy people
remains. A 2026 paper (PMID 42325264) still compares healthy and adjacent tissue from different studies without naming collection as a
limit. That is the best argument for publishing.

## Results already known
The protocol must disclose these, because they were seen before it was written.

| For | Result | Source |
|---|---|---|
| H1 | The tumor-direction score is lower in left than in right colon, -0.019, in 10 of 10 people | F1, GSE76987 |
| H1 | HOXD10 (+1.85 and +4.13 log2) and HOXD13 (+0.78 and +5.17) rise toward the tumor, HOXB13 little (+0.36 and +0.47), PRAC1 not at all; in GSE90627 most of the HOXD rise lies beyond 5 cm | F2, F14 |
| H1 | After adjustment for markers the shift is +0.023 in GSE97689 and not resolved in GSE90627; one patient carries much of the first | F3, F10, F12 |
| H1 | HOXD9 to HOXD12 are 5 to 6 times higher in healthy sigmoid than in rectum, HOXA3 and HOXA5 about half as high. The table lists 20 genes, none of them in the score; the paper counts 491 genes that differ | PMC5111881, Table 3 and text |
| H1 | Near adenomas the tumor-direction score tends to be lower in rectum than in colon: AUC 0.30 (0.06 to 0.59), 8 against 8 samples | GSE315715, `bowel_position.csv` |
| H1 | 219 probe sets differ between proximal and distal bowel, 115 between cecum and rectum, none between neighboring segments | PMID 18056783, abstract |
| H1 | 1,261 genes differ between proximal and distal mucosa (PRAC1 most), 2,515 in the later preprint, 4,430 between three segments in BarcUVa-Seq | References 6 and 5; PMID 33601062 |
| H2 | The delay signature of GSE37175 reaches only 0.630 in Task B; stress genes reach 0.825 when collection is matched | F4 |
| H2 | 851 genes differ with anesthesia, 14 with the sampling method, and only one with a delay of 45 to 90 minutes | Reference 5, full text |
| H2 | About 10% of genes change between 30 and 120 minutes after resection, 10 to 15% within 15 minutes in another study | PMID 24573535, 15211754 |
| H2 | CYR61, RGS1, DUSP1, DUOX2 and SLC6A14 are higher in resected normal mucosa than in the biopsy before surgery | PMID 26222051 |
| Near-far | Exploratory analysis of 6 December 2026, GSE90627: FOS ranks higher at 1 cm than at the proximal end (0.047, 95% CI 0.021 to 0.072), and so does a score of four panel genes (0.025, 0.005 to 0.044) | `results/SPATIAL-B-02`, added on 2 January 2027 |
| Near-far | From 5 cm to 1 cm the score rises by +0.021 while the position markers hardly move. Seen after the fact; no evidence for field cancerization | F13 |
| H3 | Nine genes are higher and three lower at 1 cm than farther away; both sides of the tumor pooled | PMID 38062443 |
| H3, against | No relation between altered expression and distance from the tumor in a small set of genes | PMID 15150130 |
| H3, against | No gene differs between mucosa at 3 to 5 cm and at 10 cm or more in a direct comparison | PMID 42891902 |

## Flow of records
| Source | Found | Included | Background | Excluded |
|---|---|---|---|---|
| PubMed, three queries | 1,267 | 23 | 28 | 1,216 |
| GEO, three queries | 364 | 18 | 8 | 338 |
| Other routes (reference lists, GEO links, owner) | 22 | 11 | 11 | 0 |
| Second search, nine queries | 663 | 31 | 27 | 605 |

First search: included papers: 7 on mucosa near tumors, 9 on procurement, 7 on bowel segments. Included series: 14, 2 and 2 for anatomy,
procurement, and near against far. Of the 663 records of the second search (PubMed 183, GEO 174, ArrayExpress 214, preprints 92), 106 had
been in the first; 7 of the 31 included ones are ArrayExpress copies of GEO series or the preprint of a paper already included.

Every record has a decision and a reason in [`pubmed_screening.csv`](../results/search_2027/pubmed_screening.csv),
[`geo_screening.csv`](../results/search_2027/geo_screening.csv), [`other_sources.csv`](../results/search_2027/other_sources.csv) and
[`second_screening.csv`](../results/search_2027/second_screening.csv). Queries, dates and counts are in
[`queries.csv`](../results/search_2027/queries.csv) and [`second_queries.csv`](../results/search_2027/second_queries.csv).

**Check of the first search.** A keyword rule was applied to all 1,267 abstracts and marked 148 papers. Of these, 23 were already
chosen. The other 125 were read again, and four of them became background. The rule missed 24 of the 51 papers that we kept, so it
is a weak check. One more paper was added when the reasons were checked. In a random sample of 60 exclusions, compared with the
abstracts, none was wrong; that still allows up to 5% (one-sided 95% limit). In GEO the rule marked 127 of 364 series. After
reading them again, 23 stay and 104 are excluded.

**Check of the second search.** A keyword rule for bowel sites, marker genes and healthy people was applied to the text of 603 of the 605
excluded records (two have no abstract). It marked 91. Reading them again changed no decision.

## Limits of this search
- **One reader.** No second person screened the records. Papers were excluded from the title when it settled the question.
- **Coded sites stay hidden.** The first GEO queries missed GSE319878, because GEO gives its sites only as sample codes, and they missed GSE66407
  and GSE193677. Other such series may exist. Embase was not searched.
- **Read only as abstracts:** LaPointe 2008, Illig 2013, Noble 2008, PMID 15008896 and 11340635. Full texts are NOT RUN.
- Knight 2016, PMC1774427 and PMC2361828 were read as web pages through a page reader. The tables were copied word for word; parts of the
  discussion were only summarized.
- "No shared donor" means that none is visible in the public records.
- Sealed cohort GSE161023: one command printed the public status and site label of a single sample. No outcome and no expression value
  was opened, and the counts were already in the frozen registry.
- GEO states no licence for its series. Terms for EGAD00001015661 were not read.
- **Matched cancer-against-healthy cohorts.** None of the 364 series of the first search adds an open cohort with the same collection in both
  groups (C3). The queries were not written for that question, so this supports the December registry but does not replace it.
- GSE319878 was listed in December among excluded cohorts, because that registry looked for cancer patients. All its donors are free of
  cancer. The December file stays unchanged.

**Repeat:** `python scripts/search_literature.py` runs the first queries again and keeps the decisions; `--second` does the same for the second
search; `--check` verifies the tables. New records after 1 January 2027 appear without a decision.

## Rules, fixed before screening
The queries are in [`scripts/search_literature.py`](../scripts/search_literature.py). They were widened twice, using only the
number of hits and whether eleven papers and six series that we already knew were found. No other record had been read by then.

**Papers.** A paper is included when all of these hold:
1. Human colorectal mucosa that is not tumor, and not only inflammatory bowel disease.
2. Expression measured across the genome, or a reanalysis of such data.
3. One of: (F) mucosa near a tumor against healthy mucosa or against mucosa farther away; (P) effect of ischemia,
   anesthesia, handling or sampling method; (S) difference between bowel segments.

"Background" marks a paper that fails one rule but supports a method or an interpretation, for example a study of many
tissues or of single marker genes. Everything else is excluded with a reason. A comparison of tumor with adjacent mucosa
alone is excluded, because the adjacent sample only serves as the control there.

**Series in GEO.** A series is included when it could serve one of three uses:

| Use | Needed |
|---|---|
| S, anatomy | Donors without cancer; at least two recorded segments taken by the same method; at least three donors for each segment |
| P, procurement | The same tissue under different delay, anesthesia or sampling method |
| F, near and far | At least two samples of normal mucosa from one patient at different recorded distances from the tumor |

Series with donors who have inflammatory bowel disease count for S only through their healthy donors.

**Datasets named by the owner** are evaluated whatever the search finds.

**Decisions** were made by one reader from title and, where the title did not settle it, from the abstract or the GEO record.
They were then compared with a keyword rule, and every disagreement was read again.

## Second search: rules, fixed before its records were read
Asked for by the owner after the first report. Queries are in `SECOND` of the same script. Only their number of hits was seen when
these rules were written, with one exception: 53 abstracts from an earlier form of the marker query had been read. Preprints come
from Europe PMC, array and sequencing studies also from ArrayExpress.

| Use | A record is included when |
|---|---|
| M, marker direction | It compares HOXD8 to HOXD13, HOXB13, PRAC1 or a HOXA gene between two sites of the human large bowel in tissue that is not tumor, by any method, and gives the direction |
| S, anatomy | As above, and the donors have no cancer |
| P and F | As in the first search |

Three comparisons are kept apart: right against left colon, sigmoid against rectum, and upper against lower rectum. "Background" means
that a record helps the interpretation but fails a rule. Tumor tissue, other species and cell lines never count as marker evidence.
Sources named by the owner are read whatever the search finds. A source that was read only as an abstract is marked so.
