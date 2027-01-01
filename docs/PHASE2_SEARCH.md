# Phase 2: literature and data

1 January 2027. This phase read records and papers only. No expression value was opened or analyzed.

## Result
1. **H1 can be tested with open data.** GSE319878 has right colon, left colon and rectum from the same 57 people without
   cancer. SRP068609 has sigmoid and rectum from 17 healthy people. Neither was used in this study before.
2. **H2 can be tested only in part.** Open data measure delay after resection, and one pair of papers compares a biopsy before
   surgery with the resected tissue of the same patients. No open dataset measures anesthesia alone. The gene lists of
   reference 5 would, but its site refuses automated reading.
3. **The novelty is modest.** That bowel site and handling change expression is already published, also for this comparison.
   What we did not find is a study that measures both in people without cancer and with the same score as the tumor contrast.

## Flow of records
| Source | Found | Included | Background | Excluded |
|---|---|---|---|---|
| PubMed, three queries | 1,267 | 23 | 28 | 1,216 |
| GEO, three queries | 364 | 18 | 8 | 338 |
| Other routes (reference lists, GEO links, owner) | 22 | 11 | 11 | 0 |

Included papers: 7 on mucosa near tumors, 9 on procurement, 7 on bowel segments. Included series: 14, 2 and 2 for anatomy,
procurement, and near against far. Every record has a decision and a reason in
[`pubmed_screening.csv`](../results/search_2027/pubmed_screening.csv),
[`geo_screening.csv`](../results/search_2027/geo_screening.csv) and
[`other_sources.csv`](../results/search_2027/other_sources.csv). Queries, dates and counts are in
[`queries.csv`](../results/search_2027/queries.csv).

**Check of the decisions.** A keyword rule was applied to all 1,267 abstracts and marked 148 papers. Of these, 23 were already
chosen. The other 125 were read again, and four of them became background. The rule missed 24 of the 51 papers that we kept, so it
is a weak check. One more paper was added when the reasons were checked. In a random sample of 60 exclusions, compared with the
abstracts, none was wrong; that still allows up to 5% (one-sided 95% limit). In GEO the rule marked 127 of 364 series. After
reading them again, 23 stay and 104 are excluded.

## Datasets
Collection method, platform, access, overlap and limits of all 26 entries are in
[`datasets.csv`](../results/search_2027/datasets.csv). The ones that matter most:

| Question | Dataset | People | Use in Phase 4 |
|---|---|---|---|
| H1 | **GSE319878** (new) | 57, all with right colon, left colon and rectum | Main set for left colon against rectum |
| H1 | **SRP068609** | 17 in epithelium, 14 in stroma, sigmoid and rectum | Closest match to a rectal tumor with its far sample in the sigmoid |
| H1 | **GSE48634** (new) | 26; 12 with ascending, descending and rectum | Repeat on arrays |
| H1 | GSE105074, GSE139179, GSE11223 (new) | 13, 17 and 13 with paired sites | Ascending against rectum or sigmoid |
| H1 | GSE76987 | 10, right and left | Result already known (F1) |
| H1 | GSE9254 | 19 samples over five segments | Too small for more than a check of direction |
| H1 | GSE44076 healthy donors | 23 right, 27 left | Not independent: it is the cohort to be explained |
| H1 | BarcUVa-Seq | 445, one site each | Controlled access; no sigmoid or rectum. Not needed |
| H2 | Gene tables of PMID 25526028 and 26222051 (new) | 50 patients | Biopsy under anesthesia against resection, same patients |
| H2 | GSE37175 | 15 patients, delay only | Result already known (F4) |
| H2 | GSE50746 (new) | 4 patients, delay only | Small repeat |
| H2 | Gene lists of reference 5 | 424 patients | Needed for anesthesia; not yet readable |
| H3 | GSE90627, GSE97689 | 32 and 23 patients | Already analyzed. No new open cohort was found |

- **Right against left is the wrong contrast for a rectal tumor.** In GSE90627 the near sample is rectum, and the far sample lies 6
  to 30 cm higher. Healthy sigmoid or left colon against rectum is the matching comparison.
- **GSE319878 was listed in December among excluded cohorts** ("Lynch or risk cohorts, some organoids"), because that registry looked
  for cancer patients. All its donors are free of cancer. The December file stays unchanged.
- **Segments of GSE76987 (F19).** The paper defines right as cecum to splenic flexure and left as the rest. It names no finer segment
  and no batch. Our reading of the sample codes as ascending and sigmoid stays unconfirmed.
- **Shared donors.** All 30 healthy donors of GSE20881 are also in GSE11223. BarcUVa-Seq and GSE44076 recruited at the same hospital,
  and no public key shows whether donors are shared.
- **Matched cancer-against-healthy cohorts.** None of the 364 series adds an open cohort with the same collection in both groups
  (C3). The queries were not written for that question, so this supports the December registry but does not replace it.

## What this study adds
| Study | What it already shows | What it leaves open |
|---|---|---|
| Aran 2017 (reference 4) | Adjacent tissue lies between healthy and tumor. **The colon result changes with the site of the healthy tissue**: sigmoid and transverse give different pictures. Immediate-early genes are raised in many organs; in colon only in the second dataset, which the authors also relate to site | Healthy tissue comes from autopsies. The size of the site effect is not measured against a distance gradient |
| Dampier 2020 | 462 healthy against 61 adjacent samples; 1,701 genes; called a field effect. The signature holds TNF signaling, EGR1 and AREG | Healthy samples are colonoscopy biopsies, adjacent ones mostly surgical. The paper names batch effects as a limit, but not anesthesia, ischemia, biopsy against surgery or bowel segment. Its distance analysis was inconclusive |
| Reference 5 (preprint) | In 424 patients, 851 genes differ with anesthesia and 2,515 with bowel site | Does not apply this to a tumor contrast, as far as the abstract shows |
| PMID 25526028, 26222051 | The same patients differ between a biopsy before surgery and the resected tissue | Not applied to adjacent against healthy mucosa |
| Soneson 2014 | If batch and class coincide, cross-validation is too optimistic and batch removal does not repair it | General method, no bowel data |
| PMID 38062443 | In right-colon cancer, 12 genes differ at 1 cm from farther tissue, with samples taken on both sides of the tumor | Panel of 770 genes, 27 patients; the two sides are pooled |

**Not new:** that bowel site, delay and collection change expression; that adjacent mucosa differs from healthy mucosa; that a batch
linked to class misleads a classifier.

**Possibly new (INFERRED, from the records found here):**
1. Site and collection effects are measured in people without cancer **with the same fixed score** that is used for the tumor contrast,
   so their direction and size can be compared with an interval.
2. The near-far gradient is compared with a prediction from healthy segments, not only adjusted with a few marker genes.
3. A classifier that looks perfect is shown to rest on a design in which disease and collection are the same variable.

**Assessment.** This is a quantitative check of a known problem, not a discovery. If healthy segments predict the opposite sign, as F1
suggests, the second point becomes a negative result: position would not explain the gradient, and its cause would stay open.

## Results already known
The protocol must disclose these, because they were seen before it was written.

| For | Result | Source |
|---|---|---|
| H1 | The tumor-direction score is lower in left than in right colon, -0.019, in 10 of 10 people | F1, GSE76987 |
| H1 | HOXD10 (+1.85 and +4.13 log2) and HOXD13 (+0.78 and +5.17) rise toward the tumor, HOXB13 little (+0.36 and +0.47), PRAC1 not at all; in GSE90627 most of the HOXD rise lies beyond 5 cm | F2, F14 |
| H1 | After adjustment for markers the shift is +0.023 in GSE97689 and not resolved in GSE90627; one patient carries much of the first | F3, F10, F12 |
| H1 | HOXA3, HOXD9, HOXD10 and HOXD11 are higher in healthy sigmoid than in rectum | PMID 27401218, abstract |
| H1 | 219 probe sets differ between proximal and distal bowel, 115 between cecum and rectum, none between neighboring segments | PMID 18056783, abstract |
| H1 | 1,261 genes differ between proximal and distal mucosa (PRAC1 most), 2,515 in the later preprint, 4,430 between three segments in BarcUVa-Seq | References 6 and 5; PMID 33601062 |
| H2 | The delay signature of GSE37175 reaches only 0.630 in Task B; stress genes reach 0.825 when collection is matched | F4 |
| H2 | About 10% of genes change between 30 and 120 minutes after resection, 10 to 15% within 15 minutes in another study | PMID 24573535, 15211754 |
| H2 | CYR61, RGS1, DUSP1, DUOX2 and SLC6A14 are higher in resected normal mucosa than in the biopsy before surgery | PMID 26222051 |
| H3 | From 5 cm to 1 cm the score rises by +0.021 while the position markers hardly move | F13 |
| H3 | Nine genes are higher and three lower at 1 cm than farther away; both sides of the tumor pooled | PMID 38062443 |
| H3, against | No relation between altered expression and distance from the tumor in a small set of genes | PMID 15150130 |
| H3, against | No gene differs between mucosa at 3 to 5 cm and at 10 cm or more in a direct comparison | PMID 42891902 |

## Limits of this search
- **One reader.** No second person screened the records. Papers were excluded from the title when it settled the question.
- **The GEO queries missed GSE319878**, the best anatomy dataset, because GEO gives its sites only as sample codes. It was found through
  its paper. Other series with coded sites may be missing. The queries were not changed after screening began.
- Only PubMed and GEO were searched, not ArrayExpress, Embase or preprint servers. Reference lists of 17 key papers were read.
- Reference 5 was read as an abstract. The full text and the supplement are NOT RUN. Table 3 of PMC5111881 is NOT RUN.
- "No shared donor" means that none is visible in the public records.
- Sealed cohort GSE161023: one command printed the public status and site label of a single sample. No outcome and no expression value
  was opened, and the counts were already in the frozen registry.
- GEO states no licence for its series. Terms for EGAD00001015661 were not read.

**Repeat:** `python scripts/search_literature.py` runs the queries again and keeps the decisions;
`python scripts/search_literature.py --check` verifies the tables. New records after 1 January 2027 appear without a decision.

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
these rules were written. Preprints come from Europe PMC, array and sequencing studies also from ArrayExpress.

| Use | A record is included when |
|---|---|
| M, marker direction | It compares HOXD8 to HOXD13, HOXB13, PRAC1 or a HOXA gene between two sites of the human large bowel in tissue that is not tumor, by any method, and gives the direction |
| S, anatomy | As above, and the donors have no cancer |
| P and F | As in the first search |

Three comparisons are kept apart: right against left colon, sigmoid against rectum, and upper against lower rectum. "Background" means
that a record helps the interpretation but fails a rule. Tumor tissue, other species and cell lines never count as marker evidence.
Sources named by the owner are read whatever the search finds. A source that was read only as an abstract is marked so.
