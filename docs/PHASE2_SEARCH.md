# Phase 2: literature and data

Started 1 January 2027. This phase reads records and papers only. No expression value is analyzed.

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
