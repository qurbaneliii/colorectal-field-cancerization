# Cohort audit (Phase 1A)

2 January 2027. Written for the audit in the owner's master brief (`docs/MASTER_BRIEF.md`,
[pull request 30](https://github.com/qurbaneliii/colorectal-field-cancerization/pull/30)).
**Metadata only.** No expression value was downloaded or opened, and no model was run or changed.
All roles are proposals. The reviewer has not checked them, and the owner has approved nothing here.

## Result
1. **Position can be learned from open data, but mostly as right colon against rectum.** GSE319878 (57 people, three sites each) and
   GSE193677 (91 people with both) carry that contrast. Sigmoid and rectum from the same person exist in only 33 people: 17 in SRP068609,
   14 in GSE66407 and 2 in GSE193677. The 3 in GSE67106 are among the 14.
2. **The cancer side is the weak point.** None of the cancer cohorts we read is usable and also states a clear segment for the normal sample
   itself. GSE41258, GSE44076 and TCGA give the segment or side of the tumor [INFERRED for the first two]. GSE20916 lists a segment for 17
   normal samples, but has no person key and does not say whose segment it is. GSE161023 gives left or right only, and left is closed.
3. **Some control numbers in the brief are too high for a position model.** GSE66407 has 28 controls, but only 16 gave a colorectal sample.
   GSE20881 adds nobody to GSE11223, and its donor numbers are unreliable. GSE179285 cannot be used for position.
4. **"Adjacent" in GSE44076 means distant mucosa.** Numbers do not change, but several statements need other words (see below).
5. **The best sets are reserved.** GSE66407, SRP068609, GSE319878 and TCGA belong to the frozen Protocol v2. Opening them for another
   direction uses up the reserve plan. That is a decision for Gate 2.

## How to read the tables
- A statement without a label is **VERIFIED**: read on 2 January 2027 in the record or paper named in the last column of the same row.
- **[INFERRED]** marks a conclusion that the source does not state. **NOT RUN** marks what is unknown or was not checked.
- "Stored" is a result of earlier work in this repository, not calculated again. "Earlier reading" is a source read in Phase 2 or before.
- *Control* means recorded as healthy, normal or control. *Patient* means normal mucosa of a person with a lesion or an earlier cancer.
  "All" also counts tumors, people with bowel disease and other samples.
- "Values closed" means that the check needs expression data, which stay closed until Gate 2.

## One line per cohort
The full table with every field follows [below](#every-field).

<!-- generated: summary -->
| Cohort | Scope | People | Proposed role | Reason |
| --- | --- | --- | --- | --- |
| GSE44076 | project | control 50; patient 98; all 148 | Training; biological application | Training for the 50 healthy people, biological application for the patients. Already analyzed, so never an external test. One site per healthy person, only left or right |
| GSE41258 | project | patient 53; all 274 | Biological application | Patients only, already used. Useful because the tumor segment is recorded |
| GSE161023 | project | NOT RUN: no person key | Unusable for now | Left outcomes stay closed by rule. Right has 7 controls. No collection method per person |
| GSE4107 | project | control 10; patient 12; all 22 | Unusable | No bowel segment, and every patient sample is surgical while every control is a biopsy |
| GSE106582 | project | patient 117; all 126 | Unusable | Neither segment nor distance is recorded, so the mucosa cannot be placed |
| GSE90627 | project | patient 32; all 32 | Biological application | Only open set with the distance of every sample; already analyzed |
| GSE97689 | project | patient 23; all 23 | Biological application | Distance is known only as two classes and the segment is missing; already analyzed |
| GSE37175 | project | patient 15; all 15 | Biological application | Measures delay after resection only; already analyzed |
| GSE76987 | project | control 10; patient 19; all 41 | Training | Ten people with both sides, but already analyzed (F1) |
| GSE315715 | project | control 10; patient 23; all 33 | Biological application | All controls are 'colon' without a segment, so no use for position; already analyzed |
| GSE23194 | project | control 12; patient 5; all 17 | Unusable | One bowel segment, women only, already analyzed |
| GSE23011 | project | control 4; patient 4; all 12 | Unusable | Four people per group, one segment, already analyzed |
| GSE20916 | project | NOT RUN: no person key | Unusable | No person key, and 7 healthy people over five segments |
| GSE66407 | reserved for Protocol v2 | control 28; all 109 | External test | Most complete set of segments among people with normal endoscopy; same array type as GSE44076. Only 16 of the 28 controls have a colorectal sample; the other 12 gave only ileum or duodenum. Using it ends its role in the reserve plan |
| SRP068609 | reserved for Protocol v2 | control 42; all 42 | External test | Sigmoid and rectum from one person with epithelium and stroma apart; only two sites and young people |
| GSE319878 | reserved for Protocol v2 | control 57; all 57 | Training | Three sites in every person, the most balanced open set. Using it ends its role in the reserve plan |
| TCGA-COAD | reserved for Protocol v2 | patient 41; all 458 | Biological application | Normal tissue of 41 patients; distance and own segment unknown |
| TCGA-READ | reserved for Protocol v2 | patient 10; all 167 | Biological application | Normal tissue of only 10 patients; distance unknown |
| GSE193677 | candidate (brief) | control 243; all 1162 | Training | By far the most people. Sites are uneven: 225 rectum, 84 cecum, 18 right, 6 left, 5 transverse, 2 sigmoid |
| GSE11223 | candidate (brief) | control 30; all 93 | External test | Three colon segments, no rectum. Use only the uninflamed controls |
| GSE20881 | candidate (brief) | control 30; all 78 | Unusable | Adds no healthy person, and its donor numbers contradict GSE11223 |
| GSE48634 | candidate (brief) | control 27; all 63 | External test | Ascending, descending and rectum with clear donor codes |
| GSE139179 | candidate (brief) | control 19; all 37 | External test | Ascending and sigmoid from 17 of 19 people; no rectum |
| GSE105074 | candidate (brief) | control 17; all 35 | External test | Ascending and rectum from 13 of 17 people, 11 after the authors' exclusions. They removed samples whose site genes did not fit, which favors a clean result |
| GSE179285 | candidate (brief) | control 12; all 140 | Unusable | Second site is 'ascending/descending', so position is lost; controls may have infectious colitis |
| E-MTAB-9658 | candidate (brief) | control 12; all 32 | External test | Cecum and rectum from 9 of 12 people; small |
| E-MTAB-5464 | candidate (Phase 2) | control 11; all 32 | Unusable | Children, purified epithelium, five pairs |
| GSE9254 | candidate (Phase 2) | patient 19; all 19 | Unusable | Not healthy people: tissue from surgical specimens, 'as far from pathology as possible'. Corrects Phase 2 |
| GSE55258 | candidate (Phase 2) | control 6; all 6 | Unusable | Five people with two sites |
| GSE65114 | candidate (Phase 2) | control 3; all 7 | Unusable | Three people |
| GSE111889 | candidate (Phase 2) | NOT RUN: no person key | Unusable | No person key in the record, and 6 control samples outside rectum and ileum |
| GSE185224 | candidate (Phase 2) | control 3; all 3 | Unusable | Three organ donors, regions pooled in one library |
| GSE282122 | candidate (Phase 2) | control 3; all 41 | Unusable | Three healthy people, single cells |
| GSE50746 | candidate (Phase 2) | patient 4; all 7 | Unusable | Four patients with normal mucosa; delay only |
| GSE67106 | candidate (Phase 2) | control 12; all 45 | Unusable | Same people as GSE66407 on a smaller array; serves as a source of their sex |
| GSE46513 | candidate (Phase 2) | NOT RUN: no person key | Unusable | Two controls, no person key |
| E-MTAB-8803 | candidate (Phase 2) | patient 3; all 3 | Unusable | Three patients |
| BarcUVa-Seq | candidate (Phase 2) | NOT RUN: no record opened | Unusable | Controlled access; needs an application by the owner |
| JGAD000785 | candidate (Phase 2) | NOT RUN: no record opened | Unusable | Controlled access; needs an application by the owner. Only known design with equal collection in patients and healthy people |
| HRA018980 | candidate (Phase 2) | NOT RUN: no record opened | Unusable | Controlled access; the close published work PMID 42891902 |
| EGAD00001015661 | candidate (Phase 2) | NOT RUN: no record opened | Unusable | Gene panel, nine patients, access terms unknown |
| Right-colon margins | candidate (Phase 2) | NOT RUN: no record opened | Unusable | No public data; 770 genes only |
<!-- end: summary -->

## People who can teach position
Control people only. Right colon is cecum, ascending or "right"; left colon is descending, sigmoid or "left". The S samples of GSE319878 count
as left [INFERRED]. Transverse colon is left out. Cohorts without any pair are not listed.

<!-- generated: pairs -->
| Cohort | Control people | With a colorectal sample | Right and left colon | Right colon and rectum | Left colon and rectum | Of these, sigmoid and rectum |
| --- | --- | --- | --- | --- | --- | --- |
| GSE76987 | 10 | 10 | 10 | 0 | 0 | 0 |
| GSE66407 | 28 | 16 | 14 | 13 | 15 | 14 |
| SRP068609 | 42 | 42 | 0 | 0 | 17 | 17 |
| GSE319878 | 57 | 57 | 57 | 57 | 57 | 0 |
| GSE193677 | 243 | 236 | 3 | 91 | 6 | 2 |
| GSE11223 | 30 | 30 | 17 | 0 | 0 | 0 |
| GSE20881 | 30 | 30 | 12 | 0 | 0 | 0 |
| GSE48634 | 27 | 27 | 13 | 12 | 16 | 0 |
| GSE139179 | 19 | 19 | 17 | 0 | 0 | 0 |
| GSE105074 | 17 | 17 | 0 | 13 | 0 | 0 |
| E-MTAB-9658 | 12 | 12 | 0 | 9 | 0 | 0 |
| E-MTAB-5464 | 11 | 11 | 5 | 0 | 0 | 0 |
| GSE55258 | 6 | 5 | 5 | 0 | 0 | 0 |
| GSE65114 | 3 | 3 | 3 | 3 | 3 | 0 |
| GSE282122 | 3 | 3 | 3 | 3 | 3 | 0 |
| GSE67106 | 12 | 10 | 0 | 0 | 4 | 3 |
<!-- end: pairs -->

## Questions of the brief
| Question | Answer | Status |
|---|---|---|
| Do GSE48634 and GSE105074 share donors? | Unlikely. One recruited in London, the other in Reykjavik (PMC4531309, PMC6327231). Their codes (P and HC) come from different lists and prove nothing | INFERRED. A test on the values is NOT RUN |
| Are controls in bowel disease studies truly healthy? | Mostly not in the strict sense. They had a reason for the endoscopy: symptoms (GSE48634, GSE11223), screening (most of GSE193677), surveillance (GSE139179), either (E-MTAB-9658), other complaints (GSE66407). GSE105074 gives no reason | VERIFIED |
| Are some controls inflamed? | GSE11223: the abstract counts 8 of 31 controls with inflamed biopsies; the record flags 4 arrays of 3 people. GSE193677: the highest histology score of the person is above 0 for 9 of 461 control samples and missing for 362. GSE179285: controls "with or without infectious colitis" | VERIFIED |
| Are the sites even? | Only in GSE319878. GSE193677 has 225 rectal samples and 2 sigmoid ones | VERIFIED |
| Do GSE11223 and GSE20881 have the same donors? | Yes: same 30 numbers, same birth dates, same 73 control arrays. But 70 of the 73 arrays carry another person in GSE20881 | VERIFIED. That GSE11223 is the correct one is INFERRED |
| Is there a cancer cohort with recorded position? | GSE41258: seven segments for 45 of 54 normal arrays. GSE44076: left or right. TCGA: tumor site for 39 of 41 and 9 of 10 normal samples. All three describe the tumor, not the normal sample [INFERRED for the first two]. A new search is NOT RUN | VERIFIED for the fields |
| Do the array types match? | GSE193677 and GSE319878 are RNA-seq. GSE44076 and GSE41258 are Affymetrix arrays. GSE66407 is the only candidate on the array type of GSE44076 (HG-U219) | VERIFIED |

## Distance from the tumor, and the word "adjacent"
| Cohort | What the source says | Word in this project |
|---|---|---|
| GSE44076 | Sample source: "Normal **distant** colon mucosa cells". Title of the series: "paired normal **adjacent** mucosa". Papers: a minimum of 10 cm (PMC4023701, PMC4182786, PMC6203735), "usually" 10 cm (PMC4023701, limitations), **about 5-10 cm** (PMC4162553) | Adjacent |
| GSE90627 | Near 1 cm, middle 5 cm, far end 6 to 30 cm. The titles call all three "adjacent" | Near, and far for the resection end |
| GSE97689 | "Next to the tumor", and at least 20 cm away | Near and far |
| GSE41258 | Nothing in the record. The mirror GSE68468: "margins of the resection" | Normal or adjacent |
| GSE315715 | About 5 cm | Adjacent |
| GSE37175 | At least 20 cm | Normal mucosa |
| GSE50746 | More than 10 cm from the margin of the tumor | Not used |
| E-MTAB-8803 | Under 2 cm and over 10 cm | Not used |
| GSE9254 | "As far from pathology as possible" | Called healthy in Phase 2, which was wrong |
| GSE4107, GSE106582, TCGA | No distance (NOT RUN) | Adjacent or normal |

**Does this change a claim?**
- **No number changes,** because the sample groups stay the same. INFERRED: nothing was calculated again.
- **The meaning of Task B and the Tier 1 signature changes.** They compare *distant* mucosa of patients with healthy mucosa. They say nothing
  about tissue next to a tumor. INFERRED from the distances. In 10 of 32 patients of GSE90627 the "far" sample lies closer to the tumor (6 to 8 cm) than the 10 cm stated
  for GSE44076.
- **The tumor-direction signature compares tumor with distant mucosa.** It was built without any sample from next to a tumor, so the near-far
  tests in GSE90627 and GSE97689 use a contrast that the signature has not seen. INFERRED. The manuscript could say so.
- **"At least 10 cm" is stated too firmly** in `manuscript/manuscript.md:104`, `manuscript/methods.md:23` and
  `manuscript/task-b-forensics.md:19`, because one paper on the same patients says about 5-10 cm. Registered as F33.
- Proposed words: "distant normal mucosa of patients" for GSE44076, and "near" or "far" with the distance wherever one is known.
  The manuscript is not changed here. That needs a decision on the direction first.

## Corrections to earlier statements
| Statement | Where | What the sources say |
|---|---|---|
| GSE48634 has 26 controls | Brief; record text; paper | 27 control codes in the samples. P63 has no rectal sample, so 26 is the number of rectal samples |
| GSE66407 offers 28 people | Brief | 28 controls, of whom 16 gave a colorectal sample. The record text says 109 donors, and 53 + 25 + 28 = 106: persons 69, 75 and 105 have no diagnosis |
| GSE66407 has no sex | Record | True, but GSE67106 gives the sex of 42 of its 109 people, 10 of them controls |
| GSE11223 has 30 healthy donors | Brief | 30 controls in the record, 31 in the abstract, 23 of them called normal |
| GSE9254 is healthy reference tissue | Phase 2 table | Tissue from surgical specimens (F35) |
| GSE23194 and GSE23011 have no recorded segment | Registry of December 2026 | The extraction protocol names the right colon |
| The storage time of the healthy samples of GSE44076 is unknown | F30 | Biopsies taken from February to May 2010, arrays scanned in August 2010 (PMC4162553; stored scan times). The papers disagree on the patients: recruited from 1996 to 2000 (PMC6203735) or to 2007 (PMC4162553) |
| GSE44076 patients were at least 10 cm away | Brief; manuscript | See the section above (F33) |

The frozen registry `reports/phase_iv/dataset_registry.csv` and the Phase 2 tables stay as they are.

## Every field
One row per cohort. People, samples, IDs, age and sex are counted from the sample records by
[`scripts/audit_cohort_metadata.py`](../scripts/audit_cohort_metadata.py); the other fields are in
[`cohorts.csv`](../results/cohort_audit/cohorts.csv), which is easier to read in a spreadsheet.

<!-- generated: cohorts -->
| Cohort | Scope | Role so far | Proposed role | Reason | People | Samples | Sample IDs | How people were counted | Label source | Tissue | Distance from tumor | Bowel segment | Collection method | Treatment and health status | Age (min-median-max) | Sex | Platform | Batch | Duplicates | People shared with other series | Sex check | Outliers | Missing | Access | Sources |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE44076 | project | Discovery of both signatures; all values analyzed | Training; biological application | Training for the 50 healthy people, biological application for the patients. Already analyzed, so never an external test. One site per healthy person, only left or right | control 50; patient 98; all 148 | control 50; patient 98; all 246 | GSM1077598 to GSM1077843 | Field 'individual id'. 50 + 98; each patient gave one normal and one tumor array | Source name and 'sample type' | Full mucosa; frozen | Healthy: none. Patients: sources differ. 'At least 10 cm' (PMC4023701, PMC4182786, PMC6203735), 'usually' so (PMC4023701, Discussion), 'about 5-10 cm' (PMC4162553). No value per patient | Left or right only. For patients it is the side of the tumor [INFERRED from Table 1 of PMC4162553] | Healthy: colonoscopy biopsies, February to May 2010. Patients: proximal resection margin | Radical surgery; no chemotherapy before surgery (PMC4162553) | control 25-63-88; patient 43-71-87 | control 27 M / 23 F / 0 missing; patient 71 M / 27 F / 0 missing | Affymetrix HG-U219 (GPL13667) | Three plates, balanced over the groups (stored table) | None: one array per person and tissue | Same arrays in GSE166427; same people in GSE131013 (methylation). BarcUVa-Seq recruited at the same hospital: NOT RUN, no public key | NOT RUN: no stored result for this cohort | 0 of 246 flagged (stored rule, `GSE44076_raw_cel_qc_diagnostics.csv`) | Distance and storage time per sample, anesthesia, reason for the colonoscopy | Open (GEO) | GSE44076.gsm/self; GSE166427.gsm; PMC4023701; PMC4182786; PMC4162553; PMC6203735 |
| GSE41258 | project | Task C external test; values analyzed | Biological application | Patients only, already used. Useful because the tumor segment is recorded | patient 53; all 274 | patient 54; all 390 | GSM1012278 to GSM1012667 | Field 'patient id'. 54 normal colon arrays from 53 people; 52 arrays from 52 people pass the stored inclusion rule | Field 'tissue' | Normal colon; frozen | NOT RUN: no value in the record. The mirror GSE68468 says 'margins of the resection' | Seven segments; 9 of 54 normal arrays without one. Tumor site [INFERRED] | Surgical specimens, 1992-2004 | NOT RUN: not in the record | patient 19-65-85 | patient 23 M / 21 F / 9 missing | Affymetrix HG-U133A (GPL96) | 63 scan dates in mixed date formats | 8 replicate candidates, all outside the normal arrays used (stored) | Same 390 arrays as GSE68468 (raw file names) | One mismatch among 233 arrays, GSM1012605 (stored, F25) | 0 of 390 flagged (stored rule) | Distance, treatment; age and sex for 9 normal arrays | Open (GEO) | GSE41258.gsm/self; GSE68468.gsm/self; `data/metadata/gse41258_samples.csv` |
| GSE161023 | project | Right colon scored once (106 and 7); left colon closed | Unusable for now | Left outcomes stay closed by rule. Right has 7 controls. No collection method per person | NOT RUN: no person key | control 7; patient 106; all 481 | GSM4888088 to GSM4888571 | NOT RUN: no person key is stored and the record was not reopened, because it carries the closed left outcomes. December registry: 481 subjects | Binary CRC status; what 'non-CRC' means is not stated | Normal mucosa | NOT RUN: not in the record | Left or right | Stripped from specimens or rectal biopsy; not stated per sample (preprint, earlier reading) | NOT RUN: not in the record | control 17-72-77; patient 32-71-89 | control 4 M / 3 F / 0 missing; patient 45 M / 61 F / 0 missing | Illumina HT-12 v4 (GPL10558) | Field 'batch': 18 levels left, 12 right | NOT RUN: no person key | GSE157982 and references 5 and 6 come from the same Edinburgh program (F24): NOT RUN | Right only: agrees (stored). The sex field itself was inferred from expression | NOT RUN | Procedure, distance, diagnosis of the controls; sex and age of 22 samples (19 left, 3 right); outcome of 3 right samples | Open (GEO) | `results/gse161023/samples.csv` (left outcome column dropped on reading); `dataset_registry.csv` |
| GSE4107 | project | Scored earlier (Task B) | Unusable | No bowel segment, and every patient sample is surgical while every control is a biopsy | control 10; patient 12; all 22 | control 10; patient 12; all 22 | GSM93789 to GSM93954 | Code at the start of the title: 12 patients, 10 controls | Title and source name | Mucosa | NOT RUN: not in the record | NOT RUN: not in the record | Patients: surgery, archived within 30 minutes. Controls: colonoscopy biopsies, snap-frozen | NOT RUN: not in the record | control 27-41.5-48; patient 22-44-49 | control 5 M / 5 F / 0 missing; patient 5 M / 7 F / 0 missing | Affymetrix U133 Plus 2.0 (GPL570) | NOT RUN: not in the record | None seen | Same hospital as GSE97689 (F24); codes cannot be compared: NOT RUN. Reused in GSE64985 and GSE119087 | NOT RUN | NOT RUN | Segment, distance, treatment | Open (GEO) | GSE4107.gsm/self; abstract PMID 17317818 |
| GSE106582 | project | Tumor against mucosa; values analyzed | Unusable | Neither segment nor distance is recorded, so the mucosa cannot be placed | patient 117; all 126 | patient 117; all 194 | GSM2843099 to GSM2843292 | Field 'patientid': 126 people; 68 gave both tissues, 49 only mucosa, 9 only tumor | Field 'tissue' | Mucosa; fresh-frozen | NOT RUN: not in the record | NOT RUN: not in the record | Surgical specimens, Heidelberg | NOT RUN: not in the record | patient 22-64-87 | patient 78 M / 39 F / 0 missing | Illumina HT-12 v4 (GPL10558) | NOT RUN: not in the record | None: one array per person and tissue | All 126 are in GSE101764 (methylation) | 13 samples disagree with the recorded sex (stored, PHASE1_AUDIT row 16) | NOT RUN | Segment, distance, treatment | Open (GEO) | GSE106582.gsm/self; GSE101764.gsm |
| GSE90627 | project | Near against far; values analyzed | Biological application | Only open set with the distance of every sample; already analyzed | patient 32; all 32 | patient 96; all 128 | GSM2409506 to GSM2409633 | Number in the title: 32 patients, four samples each (1 cm, 5 cm, resection end, tumor) | Title and source name | Histologically normal mucosa; snap-frozen | 1 cm, 5 cm and the resection end at 6 to 30 cm (per patient in `gse90627_distances.csv`) | Rectal cancer. Segment of the far sample and tumor height: NOT RUN: not in the record | Surgical specimens, 2014-2015 | NOT RUN: radiotherapy before surgery is not mentioned anywhere (F31) | patient 27-61-79 | patient 19 M / 13 F / 0 missing | Agilent (GPL17077) | NOT RUN: not in the record | None: one array per person and position | None known; no other series of these arrays in the record | Agrees within every patient (stored) | NOT RUN as a stored rule | Tumor height, treatment, batch | Open (GEO) | GSE90627.gsm/self; PMC5617410; stored distances |
| GSE97689 | project | Near against far; values analyzed | Biological application | Distance is known only as two classes and the segment is missing; already analyzed | patient 23; all 23 | patient 92; all 92 | GSM2575473 to GSM2575564 | Number after 'px' in the title: 23 patients, four samples each (two places, crypt top and bottom) | Title and source name | Crypt tops and bottoms | 'Next to the tumor' against at least 20 cm away (abstract); no value per patient | NOT RUN: not in the record | NOT RUN: not stated; paper not open | NOT RUN: not in the record | patient NOT RUN: not in the record | patient 0 M / 0 F / 23 missing | Affymetrix HuGene 1.0 ST (GPL6244) | NOT RUN: not in the record | None: one array per person, place and fraction | Same hospital as GSE4107 (F24); codes cannot be compared: NOT RUN | Agrees within every patient (stored); the record has no sex | Arrays of patient 5 are weak (stored, F18) | Segment, exact distance, age, sex, treatment, procedure. Labels slip in GSM2575518 (F18) | Open (GEO) | GSE97689.gsm/self; abstract PMID 29885515 |
| GSE37175 | project | Handling-delay signature; values analyzed | Biological application | Measures delay after resection only; already analyzed | patient 15; all 15 | patient 88; all 88 | GSM912936 to GSM913023 | Field 'patient': 15 people; 88 of 90 arrays (one missing at T1, one at T3); T0 in triplicate | Title | Normal mucosa, stripped | At least 20 cm from the tumor and away from the margins (PMC3538764) | NOT RUN per sample. The paper lists the tumor site of 15 numbered cases, not linked to the codes | Surgical specimens at under 20, 60, 180 and 360 minutes | NOT RUN: not in the record | patient NOT RUN: not in the record | patient 0 M / 0 F / 15 missing | Illumina HT-12 v3 (GPL6947) | NOT RUN: not in the record | Triplicates at T0 by design | Subseries of GSE37182 | NOT RUN: no sex in the record | NOT RUN | Segment, sex and age per sample; RNA quality is recorded (2.4 or lower occurs) | Open (GEO) | GSE37175.gsm/self; PMC3538764 |
| GSE76987 | project | Healthy left against right; values analyzed | Training | Ten people with both sides, but already analyzed (F1) | control 10; patient 19; all 41 | control 20; patient 21; all 86 | GSM2042058 to GSM2042143 | Leading number of the library code in the description, for example 71NA and 71NS [INFERRED]. 10 controls with both sides | Field 'tissue' | Mucosal biopsies | Controls: none. Uninvolved mucosa of polyp patients: NOT RUN: not in the record | Right (cecum to splenic flexure) or left (beyond it) | Colonoscopy biopsies, RNAlater, 2008-2013 | Family cancer syndromes, bowel disease and resections excluded (PMC4941619) | control NOT RUN: not in the record; patient NOT RUN: not in the record | control 0 M / 0 F / 10 missing; patient 0 M / 0 F / 19 missing | RNA-seq, HiSeq 2000 (GPL11154) | Both sides of each control share flow cell and lane (stored, F19); extraction date: NOT RUN: not in the record | Several polyps of one person; none among the controls | GSE46513: same center and design, no person key: NOT RUN | NOT RUN: no sex in the record | NOT RUN | Age, sex and exact segment | Open (GEO) | GSE76987.gsm/self; PMC4941619; PMC3922809 |
| GSE315715 | project | Adenoma-adjacent against healthy; values analyzed | Biological application | All controls are 'colon' without a segment, so no use for position; already analyzed | control 10; patient 23; all 33 | control 10; patient 23; all 56 | GSM9435610 to GSM9435665 | Word and number in the title: 7 cancer, 16 adenoma, 10 controls. 'Control 03' and 'Control 003' differ in sex and age, so they are two people | Title and field 'group' | Mucosa | About 5 cm from the lesion, in the record and the paper | Colon or rectum only; controls all colon | Controls and adenomas: screening colonoscopy. Cancers: surgery (PMC13813600) | NOT RUN: not in the record | control 40-55-61; patient 39-61-86 | control 6 M / 4 F / 0 missing; patient 17 M / 6 F / 0 missing | RNA-seq, NovaSeq 6000 (GPL24676) | NOT RUN: not in the record | None seen | None seen | NOT RUN as a stored result | NOT RUN | Segment, treatment, batch | Open (GEO) | GSE315715.gsm/self; PMC13813600 |
| GSE23194 | project | Earlier cancer against healthy; values analyzed | Unusable | One bowel segment, women only, already analyzed | control 12; patient 5; all 17 | control 12; patient 5; all 17 | GSM570810 to GSM570826 | Label in the title: 12 NOR, 5 MCRC | Title and field 'disease state' | Five pooled pinch biopsies per person | None: patients had their resection 1 to 15 years earlier | Right colon, from the extraction protocol. The December registry says 'not recorded' | Endoscopic biopsies; the protocol also names 'surgical samples' | Curative resection in the 5 patients; rest: NOT RUN: not in the record | control NOT RUN: not in the record; patient NOT RUN: not in the record | control 0 M / 12 F / 0 missing; patient 0 M / 5 F / 0 missing | Affymetrix U133 Plus 2.0 (GPL570) | NOT RUN: not in the record | None seen | Same program as GSE23011. No shared label, but the same person is not excluded: NOT RUN | NOT RUN | NOT RUN | Age | Open (GEO) | GSE23194.gsm/self |
| GSE23011 | project | Earlier cancer against healthy; values analyzed | Unusable | Four people per group, one segment, already analyzed | control 4; patient 4; all 12 | control 4; patient 4; all 12 | GSM567762 to GSM567773 | Label in the title: 4 NOR, 4 M-CRC, 4 HNPCC carriers | Title and field 'disease status' | Five pooled pinch biopsies per person | None: patients had their resection 1 to 19 years earlier (design text; 1 to 15 in the summary) | Right colon, from the extraction protocol | Endoscopic biopsies; the protocol also names 'surgical samples' | Curative resection in 4 patients; rest: NOT RUN: not in the record | control NOT RUN: not in the record; patient NOT RUN: not in the record | control 0 M / 4 F / 0 missing; patient 0 M / 4 F / 0 missing | Illumina Ref-8 v3 (GPL6883) | NOT RUN: not in the record | None seen | Same program as GSE23194: NOT RUN | NOT RUN | NOT RUN | Age | Open (GEO) | GSE23011.gsm/self |
| GSE20916 | project | Demonstration of confounding; values analyzed | Unusable | No person key, and 7 healthy people over five segments | NOT RUN: no person key | control 7; patient 37; all 145 | GSM523242 to GSM523386 | NOT RUN: no person key in the record. The paper names 7 healthy people; the stored audit assigns all 40 microdissected arrays to one patient | Fields 'tissue', 'malignacy' and 'protocol' | Full-thickness sections; microdissected mucosa and crypts | 14 normal samples at least 5 cm away, 3 directly next to the tumor (PMC2948500); not marked in the record | Recorded for 105 of 145 arrays | Patients: surgery, full thickness. Healthy: screening colonoscopy | NOT RUN: not in the record | control 50-55-62; patient 38-65-78 | control 2 M / 5 F / 0 missing; patient 6 M / 31 F / 0 missing | Affymetrix U133 Plus 2.0 (GPL570) | Two extraction kits (40 micro, 105 macro) | NOT RUN: no person key | Reused in GSE119087 | NOT RUN | NOT RUN | Person, distance per sample; segment and age of the micro arrays | Open (GEO) | GSE20916.gsm/self; PMC2948500 |
| GSE66407 | reserved for Protocol v2 | Closed: primary healthy data of Protocol v2 | External test | Most complete set of segments among people with normal endoscopy; same array type as GSE44076. Only 16 of the 28 controls have a colorectal sample; the other 12 gave only ileum or duodenum. Using it ends its role in the reserve plan | control 28; all 109 | control 99; all 368 | GSM1621586 to GSM1621953 | Field 'patient': 109 people = 53 UC, 25 CD, 28 controls, 3 without diagnosis (69, 75, 105). The record text gives 109 and the first three numbers | Field 'diagnosis' | Mucosal biopsies | None: people without cancer | Six colorectal segments. Height of the rectal biopsies: NOT RUN: not in the record | Endoscopic biopsies, RNAlater, refrigerator, then -80 C | Controls sent for other complaints; normal endoscopy; malignant disease excluded | control 18-54-85 | control 0 M / 0 F / 28 missing | Affymetrix HG-U219 (GPL19833) | NOT RUN: not in the record; scan dates sit in the closed raw files | Controls 6 (rectum) and 9 (descending) gave two biopsies of one site | 42 of the 45 people of GSE67106, 10 of them controls (number, diagnosis and age agree) | NOT RUN: no sex here. GSE67106 gives it for 42 people | NOT RUN: values closed | Sex, batch, rectal height; 5 samples without diagnosis | Open (GEO) | GSE66407.gsm/self; GSE67106.gsm; PMC4437449 |
| SRP068609 | reserved for Protocol v2 | Closed: secondary data of Protocol v2 | External test | Sigmoid and rectum from one person with epithelium and stroma apart; only two sites and young people | control 42; all 42 | control 219; all 219 | SRR3107943 to SRR7779455 | Field 'isolate': 42 people in 219 biopsy records; rectal epithelium from 17 | Title and fields | Epithelium and stroma separated | None: people without cancer | Sigmoid 30-35 cm and rectum 10-12 cm from the anus (PMC6669062, earlier reading) | Endoscopic biopsies in a crossover trial | Lignan or placebo, two visits: pair sites within a visit | control 20-29.95-45.8 | control 20 M / 22 F / 0 missing | RNA-seq, HiSeq 2500 | NOT RUN: not in the record | Person 6155 has two runs for one stroma sample | Ten people are the set of Knight 2016 (earlier reading) | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Segment and layer fields are empty in 78 of 219 records and were read from the title | Open (SRA) | SRP068609.xml; PMC6669062 |
| GSE319878 | reserved for Protocol v2 | Closed: secondary data of Protocol v2 | Training | Three sites in every person, the most balanced open set. Using it ends its role in the reserve plan | control 57; all 57 | control 171; all 171 | GSM9528376 to GSM9528546 | Number in the title: 57 people, three samples each. Three titles lack the letter of the site (GSM titles P4364_S2, P44592, P48162) [INFERRED] | Title; the record calls all samples normal | Mucosal biopsies | None: people without cancer or earlier adenoma (PMC13249093, earlier reading) | Codes C, S and R = right, left, rectum; S may be sigmoid [INFERRED] | Colonoscopy biopsies, snap-frozen, 2012-2018 | NOT RUN: not in the record | control NOT RUN: not in the record | control 0 M / 0 F / 57 missing | RNA-seq, NovaSeq X (GPL34281) | 17 codes G2 to G18 in the title, probably extraction batches [INFERRED] | None: 57 of each site | None seen | NOT RUN: no sex in the sample records | NOT RUN: values closed | Age, sex and ancestry per sample (a separate phenotype file exists; not opened) | Open (GEO) | GSE319878.gsm/self; PMC13249093 |
| TCGA-COAD | reserved for Protocol v2 | Closed: anchor set of Protocol v2 | Biological application | Normal tissue of 41 patients; distance and own segment unknown | patient 41; all 458 | patient 41; all 546 | TCGA-3L-AA1B-01A-11R-A37K-07 to TCGA-WS-AB45-01A-11R-A41B-07 | Case ID: 458 people; 41 normal samples from 41 people, all with a tumor sample | Sample type 11 | 'Solid tissue normal', bulk | NOT RUN: not in the record | Site of the tumor only; 2 of 41 missing | Surgical specimens, several hospitals | Treatment before surgery: 1 of the 41 yes, 40 no | patient 40-74-90 | patient 20 M / 21 F / 0 missing | RNA-seq, HiSeq (all normals); tumors also on GA | Plate and hospital codes; 20 of 41 from AA, 14 from A6 | None among the normals; tumor aliquots repeat | No case in TCGA-READ | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Distance, ischemia, segment of the normal sample | Open tier (recount3) | COAD.MD.gz |
| TCGA-READ | reserved for Protocol v2 | Closed: anchor set of Protocol v2 | Biological application | Normal tissue of only 10 patients; distance unknown | patient 10; all 167 | patient 10; all 177 | TCGA-AF-2687-01A-02R-1736-07 to TCGA-G5-6641-01A-11R-A32Z-07 | Case ID: 167 people; 10 normal samples from 10 people, 9 with a tumor sample | Sample type 11 | 'Solid tissue normal', bulk | NOT RUN: not in the record | Site of the tumor only; 1 of 10 missing | Surgical specimens, several hospitals | Treatment before surgery: none of the 10 | patient 41-59.5-90 | patient 3 M / 7 F / 0 missing | RNA-seq, HiSeq (all normals); tumors also on GA | Plate and hospital codes | None among the normals | No case in TCGA-COAD | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Distance, ischemia, segment of the normal sample | Open tier (recount3) | READ.MD.gz |
| GSE193677 | candidate (brief) | Closed | Training | By far the most people. Sites are uneven: 225 rectum, 84 cecum, 18 right, 6 left, 5 transverse, 2 sigmoid | control 243; all 1162 | control 461; all 2490 | GSM5976499 to GSM5978988 | Number after 'reGRID' in the title: 243 controls | Field 'ibd_disease' | Mucosal biopsies, frozen | None: people without bowel disease; cancer status NOT RUN: not in the record | Six colorectal segments and ileum | Endoscopic biopsies, 2013-2016 | Controls were 'mainly' in cancer screening (PMC9107072) | control 21-54-82 | control 127 M / 116 F / 0 missing | RNA-seq, HiSeq 2500 (GPL16791) | Random batches (PMC10014487), not in the record | None among the controls: one sample per person and site | None seen | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Batch, findings at colonoscopy. Histology score missing for 362 of 461 control samples and above 0 in 9. The raw file of GSM5978409 (control) is lost | Open (GEO) | GSE193677.gsm/self; PMC10014487; PMC9107072 |
| GSE11223 | candidate (brief) | Closed | External test | Three colon segments, no rectum. Use only the uninflamed controls | control 30; all 93 | control 73; all 202 | GSM282855 to GSM283056 | Field 'patient': 30 controls. The abstract counts 31: 23 normal and 8 with inflamed biopsies without bowel disease | Field 'disease' (Normal) | Mucosal biopsies | None: people without bowel disease | Ascending, descending, sigmoid, ileum | Endoscopic biopsies, Edinburgh | NOT healthy volunteers: most had symptoms. 4 arrays of 3 controls are 'inflamed' (persons 127, 134, 136) | control 17-41-76 | control 0 M / 0 F / 30 missing | Agilent two-color (GPL1708) | Five run dates; controls and patients in all five | Control 105 has two sigmoid arrays | All 73 control arrays are in GSE20881 again. Edinburgh, as GSE161023: NOT RUN | NOT RUN: no sex in the record | NOT RUN: values closed | Sex, rectum. One impossible birth year (1060) | Open (GEO) | GSE11223.gsm/self; abstract PMID 18523026 |
| GSE20881 | candidate (brief) | Closed | Unusable | Adds no healthy person, and its donor numbers contradict GSE11223 | control 30; all 78 | control 73; all 172 | GSM522094 to GSM522265 | Field 'patient': 30 controls, but 70 of 73 control arrays carry another person than in GSE11223 | Field 'disease' (healthy) | Mucosal biopsies | None: people without bowel disease | Ascending, descending, sigmoid, ileum | Endoscopic biopsies, Edinburgh | As GSE11223 | control 17-41-76 | control 0 M / 0 F / 30 missing | Agilent two-color (GPL1708) | NOT RUN: not in the record | 18 of 30 controls seem to have several arrays of one site, a sign of wrong numbers | Same 30 controls and 73 arrays as GSE11223; no shared patient with bowel disease | NOT RUN: no sex in the record | NOT RUN: values closed | Sex, rectum, correct donor numbers | Open (GEO) | GSE20881.gsm/self; abstract PMID 20848455 |
| GSE48634 | candidate (brief) | Closed | External test | Ascending, descending and rectum with clear donor codes | control 27; all 63 | control 69; all 171 | GSM1182596 to GSM1182766 | Code P and number in the title: 27 controls, not 26 as in the record text and the paper. P63 has no rectal sample | Field 'disease state' | Mucosal biopsies | None: people without bowel disease | Ascending, descending, rectum, ileum | Colonoscopy biopsies, RNAlater, London | Controls had symptoms; normal endoscopy and histology (PMC4531309) | control NOT RUN: not in the record | control 15 M / 12 F / 0 missing | Illumina HT-12 v4 (GPL10558) | Authors corrected for chip; the chip is not in the record | None: one array per person and site | GSE105074: same laboratory, but London against Reykjavik (PMC4531309, PMC6327231). No common person [INFERRED]; proof from values: NOT RUN | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Age, chip | Open (GEO) | GSE48634.gsm/self; PMC4531309 |
| GSE139179 | candidate (brief) | Closed | External test | Ascending and sigmoid from 17 of 19 people; no rectum | control 19; all 37 | control 51; all 158 | GSM4132966 to GSM4133151 | Field 'patient id': 19 controls | Field 'disease state' (healthy) | Mucosal biopsies | None: people without cancer findings | Ascending, sigmoid, ileum | Endoscopic biopsies, Terrassa (Spain) | Controls in cancer surveillance without pathological findings (PMC7870068) | control 27.29-52.84-69.45 | control 10 M / 9 F / 0 missing | RNA-seq, HiSeq 4000 (GPL20301) | NOT RUN: not in the record | None among the controls | None seen | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Batch | Open (GEO) | GSE139179.gsm/self; PMC7870068 |
| GSE105074 | candidate (brief) | Closed | External test | Ascending and rectum from 13 of 17 people, 11 after the authors' exclusions. They removed samples whose site genes did not fit, which favors a clean result | control 17; all 35 | control 30; all 57 | GSM2817496 to GSM2817552 | Field 'patient id': 17 controls | Field 'patient id' (HC or UC) | Mucosal biopsies | None: people without bowel disease | Ascending, rectum | Colonoscopy biopsies, Reykjavik | Controls matched by sex and age; reason for colonoscopy NOT RUN: not in the record | control NOT RUN: not in the record | control 6 M / 11 F / 0 missing | Illumina HT-12 v4 (GPL10558) | Six chips in the description | None: one array per person and site | GSE48634: see there | NOT RUN: values closed; sex recorded | Authors left out GSM2817503 and GSM2817519 (controls) and three patient samples; the text calls the two controls 'cases' | Age, reason for colonoscopy | Open (GEO) | GSE105074.gsm/self; PMC6327231 |
| GSE179285 | candidate (brief) | Closed | Unusable | Second site is 'ascending/descending', so position is lost; controls may have infectious colitis | control 12; all 140 | control 31; all 254 | GSM5413223 to GSM5413476 | Number in the title: 12 controls | Field 'diagnosis' | Mucosal biopsies | None: people without bowel disease | Sigmoid, ascending/descending, ileum | Endoscopic biopsies, RNAlater, several centers | Controls 'with or without infectious colitis' (record summary) | control NOT RUN: not in the record | control 0 M / 0 F / 12 missing | Agilent two-color (GPL6480) | Field 'batch': controls in 4 of 9 levels | None among the controls | None seen | NOT RUN: sex is 'not determined' for all 12 | NOT RUN: values closed | Sex, age, exact segment. The summary announces 21 and 25 control samples; the series has 11 and 12 | Open (GEO) | GSE179285.gsm/self; PMC8525869 |
| E-MTAB-9658 | candidate (brief) | Closed | External test | Cecum and rectum from 9 of 12 people; small | control 12; all 32 | control 32; all 82 | AG001 to AG095 | Field 'individual': 12 controls | Field 'disease' (normal) | Mucosal biopsies | None: people without bowel disease | Cecum, rectum, ileum | Colonoscopy biopsies, RNAlater; recruiting hospital NOT RUN | Controls in cancer screening or with abdominal complaints; normal colon and histology (record) | control 27-49-84 | control 9 M / 3 F / 0 missing | RNA-seq, NovaSeq 6000 | NOT RUN: not in the record | None among the controls | None seen | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Batch | Open (ArrayExpress) | E-MTAB-9658.sdrf; protocol text in the BioStudies record |
| E-MTAB-5464 | candidate (Phase 2) | Closed | Unusable | Children, purified epithelium, five pairs | control 11; all 32 | control 27; all 79 | E00630 to E00734 | Field 'individual': 11 controls | Field 'disease' (normal) | Epithelium (EpCAM) | None: children without bowel disease | Ascending, sigmoid, ileum | Diagnostic endoscopy, Cambridge | Normal mucosa and histology (PMC6381389) | control 6-14-15 | control 7 M / 4 F / 0 missing | RNA-seq, HiSeq 2500 | NOT RUN: not in the record | None among the controls | None seen | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Batch | Open (ArrayExpress) | E-MTAB-5464.sdrf/idf; PMC6381389 |
| GSE9254 | candidate (Phase 2) | Closed | Unusable | Not healthy people: tissue from surgical specimens, 'as far from pathology as possible'. Corrects Phase 2 | patient 19; all 19 | patient 19; all 19 | GSM234909 to GSM234927 | Number in the title: 19 people, one sample each | Title | Mucosa, frozen | NOT RUN: 'as far as possible', no value | Cecum 2, ascending 3, transverse 3, sigmoid 4, rectum 7 | Surgical specimens, up to 30 minutes to collection, Adelaide | Disease behind the resection: NOT RUN: not in the record | patient NOT RUN: not in the record | patient 0 M / 0 F / 19 missing | Affymetrix U133 Plus 2.0 (GPL570) | Three dates in the title | None: one per person | Reused in GSE64985, GSE119087 and GSE39923 | NOT RUN: no sex in the record | NOT RUN: values closed | Diagnosis, age, sex, distance | Open (GEO) | GSE9254.gsm/self; abstract PMID 18056783 |
| GSE55258 | candidate (Phase 2) | Closed | Unusable | Five people with two sites | control 6; all 6 | control 21; all 21 | GSM1332729 to GSM1332749 | Number in the title: 6 people | Record summary (healthy) | Mucosal biopsies | None: people without cancer | Appendiceal orifice, sigmoid, ileocecal valve, ileum | Screening colonoscopy, biopsies in Trizol (PMC3400627) | Average risk, screening | control 51-55.5-64 | control 5 M / 1 F / 0 missing | Agilent (GPL13607) | NOT RUN: not in the record | None | None seen | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Batch | Open (GEO) | GSE55258.gsm/self; PMC3400627 |
| GSE65114 | candidate (Phase 2) | Closed | Unusable | Three people | control 3; all 7 | control 12; all 28 | GSM1587517 to GSM1587544 | Code in the title: 3 controls | Field 'disease state' | Mucosal biopsies | None: volunteers | Cecum, transverse, left, rectum | Endoscopic biopsies, RNAlater | 'Healthy volunteers' (record) | control NOT RUN: not in the record | control 0 M / 0 F / 3 missing | Affymetrix HuGene 2.0 ST (GPL16686) | NOT RUN: not in the record | None | None seen | NOT RUN: no sex in the record | NOT RUN: values closed | Age, sex, batch | Open (GEO) | GSE65114.gsm/self |
| GSE111889 | candidate (Phase 2) | Closed | Unusable | No person key in the record, and 6 control samples outside rectum and ileum | NOT RUN: no person key | control 50; all 251 | GSM3043377 to GSM3043627 | NOT RUN: titles are sample codes; the key sits in another database | Field 'disease status' (Non IBD) | Biopsies | None: people without bowel disease | Rectum 23, transverse 4, ascending 1, descending 1 | Screening colonoscopy, RNAlater, rectum at 10 cm (PMC6650278) | Includes children and adults; reason for endoscopy NOT RUN | control NOT RUN: not in the record | control 24 M / 26 F / 0 missing | RNA-seq (GPL11154) | NOT RUN: not in the record | NOT RUN: no person key | None seen | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Person, age | Open (GEO); reads restricted | GSE111889.gsm/self; PMC6650278 |
| GSE185224 | candidate (Phase 2) | Closed | Unusable | Three organ donors, regions pooled in one library | control 3; all 3 | control 6; all 6 | GSM5655495 to GSM5655500 | Field 'individual': 3 | Title | Single epithelial cells | None: organ donors | Pooled; told apart by tags inside the data | Organ donation, up to eight hours on ice | NOT RUN: not in the record | control NOT RUN: not in the record | control 0 M / 0 F / 3 missing | Single-cell RNA-seq (GPL18573) | NOT RUN: not in the record | Two libraries per person | None seen | NOT RUN | NOT RUN: values closed | Age, sex | Open (GEO) | GSE185224.gsm/self; PMC9043569 |
| GSE282122 | candidate (Phase 2) | Closed | Unusable | Three healthy people, single cells | control 3; all 41 | control 12; all 216 | GSM8636267 to GSM8636482 | Field 'patient': H1 to H3 | Field 'disease' | Dissociated biopsies | None | Ascending, descending, rectum, ileum | Endoscopic biopsies, frozen, then digested | Definition of healthy: NOT RUN | control 62-66-71 | control 2 M / 1 F / 0 missing | Single-cell RNA-seq (GPL24676) | Field 'batch': 4 levels | None among the controls | None seen | NOT RUN: values closed; sex recorded | NOT RUN: values closed | None among the fields above | Open (GEO) | GSE282122.gsm/self; PMC11519010 |
| GSE50746 | candidate (Phase 2) | Closed | Unusable | Four patients with normal mucosa; delay only | patient 4; all 7 | patient 8; all 28 | GSM1227922 to GSM1227949 | Case number in the title: 4 people with mucosa, 7 in all | Field 'tissue' | Mucosa | More than 10 cm from the margin of the tumor (PMC3975991) | Colon or rectum only | Surgical specimens at 0 and 120 minutes | NOT RUN: not in the record | patient 79-81.5-85 | patient 3 M / 1 F / 0 missing | Agilent (GPL13497) | NOT RUN: not in the record | Two times by design | None seen | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Segment | Open (GEO) | GSE50746.gsm/self; PMC3975991 |
| GSE67106 | candidate (Phase 2) | Closed | Unusable | Same people as GSE66407 on a smaller array; serves as a source of their sex | control 12; all 45 | control 22; all 96 | GSM1638853 to GSM1638948 | Number in 'patient number': 45 people (12 controls); B11, B57 and G3 are separate codes | Field 'diagnosis' | Mucosal biopsies | None | Transverse, descending, sigmoid, rectum, ileum | Endoscopic biopsies, RNAlater, Hillerod | Controls without signs of autoimmune or inflammatory disease (PMC4437449) | control 18-54-77 | control 4 M / 8 F / 0 missing | Agilent, custom (GPL19920) | NOT RUN: not in the record | 6 technical replicates | 42 of 45 people in GSE66407 | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Batch | Open (GEO) | GSE67106.gsm/self; PMC4437449 |
| GSE46513 | candidate (Phase 2) | Closed | Unusable | Two controls, no person key | NOT RUN: no person key | control 2; patient 6; all 15 | GSM1131538 to GSM1131552 | NOT RUN: no person key | Field 'disease' | Biopsies | Uninvolved mucosa of polyp patients: NOT RUN: not in the record | Ascending, cecum | Colonoscopy biopsies, RNAlater | NOT RUN: not in the record | control NOT RUN: not in the record; patient NOT RUN: not in the record | control 2 M / 0 F / 0 missing; patient 2 M / 4 F / 0 missing | RNA-seq (GPL11154) | NOT RUN: not in the record | NOT RUN | GSE76987: same center: NOT RUN | NOT RUN: values closed; sex recorded | NOT RUN: values closed | Person, age | Open (GEO) | GSE46513.gsm/self; PMC3922809 |
| E-MTAB-8803 | candidate (Phase 2) | Closed | Unusable | Three patients | patient 3; all 3 | patient 6; all 12 | AG01 to AG12 | Field 'individual': 3 | Field 'sampling site' | Epithelium (EpCAM), sorted | Under 2 cm and over 10 cm (record) | Rectal cancer; segment of the far sample NOT RUN | Surgical specimens, within 30 minutes | NOT RUN: not in the record | patient NOT RUN: not in the record | patient 3 M / 0 F / 0 missing | RNA-seq, HiSeq | NOT RUN: not in the record | Two rows per sample: paired files | None seen | NOT RUN: values closed; all men | NOT RUN: values closed | Age | Open (ArrayExpress) | E-MTAB-8803.sdrf/idf |
| BarcUVa-Seq | candidate (Phase 2) | Closed | Unusable | Controlled access; needs an application by the owner | NOT RUN: no record opened | NOT RUN: no record opened | NOT RUN: no record opened | 445 people, one site each (paper) | Paper | Biopsies, frozen | None: people without cancer | Ascending 138, transverse 143, descending 164 | Colonoscopy biopsies, Bellvitge and one more hospital | NOT RUN | NOT RUN: no record opened | NOT RUN: no record opened | RNA-seq | NOT RUN | NOT RUN | GSE44076 recruited at the same hospital: NOT RUN, no public key | NOT RUN | NOT RUN | No record opened in this audit | Controlled (EGAS00001004891) | PMC8102177 (Phase 2 reading, not reopened) |
| JGAD000785 | candidate (Phase 2) | Closed | Unusable | Controlled access; needs an application by the owner. Only known design with equal collection in patients and healthy people | NOT RUN: no record opened | NOT RUN: no record opened | NOT RUN: no record opened | 17 healthy, 55 cancer, 6 adenoma (paper) | Paper | Biopsies | Near samples 1-2 cm from the tumor and other samples by segment (stored registry); per sample NOT RUN | Right colon; left large bowel with rectum | Endoscopic biopsies in all groups, dry ice | NOT RUN | NOT RUN: no record opened | NOT RUN: no record opened | RNA-seq | NOT RUN | NOT RUN | NOT RUN | NOT RUN | NOT RUN | No record opened in this audit | Controlled (NBDC) | PMC11546198 (Phase 2 reading, not reopened) |
| HRA018980 | candidate (Phase 2) | Closed | Unusable | Controlled access; the close published work PMID 42891902 | NOT RUN: no record opened | NOT RUN: no record opened | NOT RUN: no record opened | 25 patients (paper) | Paper | Mucosa | 3-5 cm and at least 10 cm | NOT RUN: not stated | Surgical specimens | NOT RUN | NOT RUN: no record opened | NOT RUN: no record opened | RNA-seq | NOT RUN | NOT RUN | NOT RUN | NOT RUN | NOT RUN | No record opened in this audit | Controlled (GSA-Human) | PMC13676565 (Phase 2 reading, not reopened) |
| EGAD00001015661 | candidate (Phase 2) | Closed | Unusable | Gene panel, nine patients, access terms unknown | NOT RUN: no record opened | NOT RUN: no record opened | NOT RUN: no record opened | 9 patients, 54 samples (paper) | Paper | Mucosa | NOT RUN | Colon | Surgical specimens, 0 to 60 minutes | NOT RUN | NOT RUN: no record opened | NOT RUN: no record opened | Targeted RNA panel | NOT RUN | Six times by design [INFERRED] | NOT RUN | NOT RUN | NOT RUN | No record opened in this audit | NOT RUN: terms not read (EGA) | PMC13004397 (Phase 2 reading, not reopened) |
| Right-colon margins | candidate (Phase 2) | Closed | Unusable | No public data; 770 genes only | NOT RUN: no record opened | NOT RUN: no record opened | NOT RUN: no record opened | 27 patients, 56 normal samples (paper) | Paper | Mucosa | 1, 5 and 10 cm on both sides of the tumor | Right colon | Surgical specimens | NOT RUN | NOT RUN: no record opened | NOT RUN: no record opened | NanoString panel | NOT RUN | Several per person by design | NOT RUN | NOT RUN | NOT RUN | No public record exists | On request; not requested | PMC10702019 (Phase 2 reading, not reopened) |
<!-- end: cohorts -->

## Counts and missing fields
Counted from [`samples.csv`](../results/cohort_audit/samples.csv), one line per sample with its ID and its person. "NOT RUN" means that the record has no person key.
Two or more samples of one segment and group are planned in GSE97689 (crypt top and bottom), GSE37175 and GSE50746 (time points) and
GSE185224 (libraries). "Segment" is the one in the sample record; the text of a record or paper can say more.

<!-- generated: donors -->
| Cohort | Arm | Samples | People | People with a recorded colorectal segment | People with two or more colorectal segments | People with two or more samples of one segment and group | Sex missing | Age missing | Samples without a segment | First and last sample of the arm |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE44076 | control | 50 | 50 | 50 | 0 | 0 | 0 of 50 | 0 of 50 | 0 of 50 | GSM1077598 to GSM1077647 |
| GSE44076 | patient | 98 | 98 | 98 | 0 | 0 | 0 of 98 | 0 of 98 | 0 of 98 | GSM1077648 to GSM1077745 |
| GSE41258 | patient | 54 | 53 | 44 | 0 | 1 | 9 of 53 | 9 of 53 | 9 of 54 | GSM1012304 to GSM1012653 |
| GSE161023 | control | 7 | NOT RUN | NOT RUN | NOT RUN | NOT RUN | 0 of 7 | 0 of 7 | 0 of 7 | GSM4888166 to GSM4888361 |
| GSE161023 | patient | 106 | NOT RUN | NOT RUN | NOT RUN | NOT RUN | 0 of 106 | 0 of 106 | 0 of 106 | GSM4888140 to GSM4888546 |
| GSE4107 | control | 10 | 10 | 0 | 0 | 0 | 0 of 10 | 0 of 10 | 10 of 10 | GSM93938 to GSM93954 |
| GSE4107 | patient | 12 | 12 | 0 | 0 | 0 | 0 of 12 | 0 of 12 | 12 of 12 | GSM93789 to GSM93932 |
| GSE106582 | patient | 117 | 117 | 0 | 0 | 0 | 0 of 117 | 0 of 117 | 117 of 117 | GSM2843100 to GSM2843292 |
| GSE90627 | patient | 96 | 32 | 0 | 0 | 0 | 0 of 32 | 0 of 32 | 96 of 96 | GSM2409506 to GSM2409601 |
| GSE97689 | patient | 92 | 23 | 0 | 0 | 23 | 23 of 23 | 23 of 23 | 92 of 92 | GSM2575473 to GSM2575564 |
| GSE37175 | patient | 88 | 15 | 0 | 0 | 15 | 15 of 15 | 15 of 15 | 88 of 88 | GSM912936 to GSM913023 |
| GSE76987 | control | 20 | 10 | 10 | 10 | 0 | 10 of 10 | 10 of 10 | 0 of 20 | GSM2042124 to GSM2042143 |
| GSE76987 | patient | 21 | 19 | 19 | 2 | 0 | 19 of 19 | 19 of 19 | 0 of 21 | GSM2042103 to GSM2042123 |
| GSE315715 | control | 10 | 10 | 10 | 0 | 0 | 0 of 10 | 0 of 10 | 0 of 10 | GSM9435656 to GSM9435665 |
| GSE315715 | patient | 23 | 23 | 23 | 0 | 0 | 0 of 23 | 0 of 23 | 0 of 23 | GSM9435617 to GSM9435655 |
| GSE23194 | control | 12 | 12 | 0 | 0 | 0 | 0 of 12 | 12 of 12 | 12 of 12 | GSM570810 to GSM570825 |
| GSE23194 | patient | 5 | 5 | 0 | 0 | 0 | 0 of 5 | 5 of 5 | 5 of 5 | GSM570821 to GSM570826 |
| GSE23011 | control | 4 | 4 | 0 | 0 | 0 | 0 of 4 | 4 of 4 | 4 of 4 | GSM567770 to GSM567773 |
| GSE23011 | patient | 4 | 4 | 0 | 0 | 0 | 0 of 4 | 4 of 4 | 4 of 4 | GSM567766 to GSM567769 |
| GSE20916 | control | 7 | NOT RUN | NOT RUN | NOT RUN | NOT RUN | 0 of 7 | 0 of 7 | 0 of 7 | GSM523286 to GSM523373 |
| GSE20916 | patient | 37 | NOT RUN | NOT RUN | NOT RUN | NOT RUN | 0 of 37 | 20 of 37 | 20 of 37 | GSM523242 to GSM523382 |
| GSE66407 | control | 99 | 28 | 16 | 16 | 2 | 28 of 28 | 0 of 28 | 0 of 99 | GSM1621586 to GSM1621953 |
| SRP068609 | control | 219 | 42 | 42 | 17 | 1 | 0 of 42 | 0 of 42 | 0 of 219 | SRR3107943 to SRR7779455 |
| GSE319878 | control | 171 | 57 | 57 | 57 | 0 | 57 of 57 | 57 of 57 | 0 of 171 | GSM9528376 to GSM9528546 |
| TCGA-COAD | patient | 41 | 41 | 39 | 0 | 0 | 0 of 41 | 0 of 41 | 2 of 41 | TCGA-A6-2671-11A-01R-A32Z-07 to TCGA-F4-6704-11A-01R-1839-07 |
| TCGA-READ | patient | 10 | 10 | 9 | 0 | 0 | 0 of 10 | 0 of 10 | 1 of 10 | TCGA-AF-2689-11A-01R-A32Z-07 to TCGA-AH-6643-11A-01R-1830-07 |
| GSE193677 | control | 461 | 243 | 236 | 102 | 0 | 0 of 243 | 0 of 243 | 0 of 461 | GSM5976509 to GSM5978988 |
| GSE11223 | control | 73 | 30 | 30 | 23 | 1 | 30 of 30 | 1 of 30 | 0 of 73 | GSM282855 to GSM282927 |
| GSE20881 | control | 73 | 30 | 30 | 12 | 18 | 30 of 30 | 1 of 30 | 0 of 73 | GSM522094 to GSM522166 |
| GSE48634 | control | 69 | 27 | 27 | 17 | 0 | 0 of 27 | 27 of 27 | 0 of 69 | GSM1182603 to GSM1182766 |
| GSE139179 | control | 51 | 19 | 19 | 17 | 0 | 0 of 19 | 0 of 19 | 0 of 51 | GSM4133101 to GSM4133151 |
| GSE105074 | control | 30 | 17 | 17 | 13 | 0 | 0 of 17 | 17 of 17 | 0 of 30 | GSM2817496 to GSM2817525 |
| GSE179285 | control | 31 | 12 | 12 | 11 | 0 | 12 of 12 | 12 of 12 | 0 of 31 | GSM5413446 to GSM5413476 |
| E-MTAB-9658 | control | 32 | 12 | 12 | 9 | 0 | 0 of 12 | 0 of 12 | 0 of 32 | AG001 to AG042 |
| E-MTAB-5464 | control | 27 | 11 | 11 | 5 | 0 | 0 of 11 | 0 of 11 | 0 of 27 | E00632 to E00734 |
| GSE9254 | patient | 19 | 19 | 19 | 0 | 0 | 19 of 19 | 19 of 19 | 0 of 19 | GSM234909 to GSM234927 |
| GSE55258 | control | 21 | 6 | 5 | 5 | 0 | 0 of 6 | 0 of 6 | 0 of 21 | GSM1332729 to GSM1332749 |
| GSE65114 | control | 12 | 3 | 3 | 3 | 0 | 3 of 3 | 3 of 3 | 0 of 12 | GSM1587517 to GSM1587528 |
| GSE111889 | control | 50 | NOT RUN | NOT RUN | NOT RUN | NOT RUN | 0 of 50 | 50 of 50 | 0 of 50 | GSM3043422 to GSM3043621 |
| GSE185224 | control | 6 | 3 | 3 | 0 | 3 | 3 of 3 | 3 of 3 | 0 of 6 | GSM5655495 to GSM5655500 |
| GSE282122 | control | 12 | 3 | 3 | 3 | 0 | 0 of 3 | 0 of 3 | 0 of 12 | GSM8636385 to GSM8636458 |
| GSE50746 | patient | 8 | 4 | 4 | 0 | 4 | 0 of 4 | 0 of 4 | 0 of 8 | GSM1227922 to GSM1227929 |
| GSE67106 | control | 22 | 12 | 10 | 5 | 0 | 0 of 12 | 0 of 12 | 0 of 22 | GSM1638853 to GSM1638948 |
| GSE46513 | control | 2 | NOT RUN | NOT RUN | NOT RUN | NOT RUN | 0 of 2 | 2 of 2 | 0 of 2 | GSM1131551 to GSM1131552 |
| GSE46513 | patient | 6 | NOT RUN | NOT RUN | NOT RUN | NOT RUN | 0 of 6 | 6 of 6 | 0 of 6 | GSM1131545 to GSM1131550 |
| E-MTAB-8803 | patient | 6 | 3 | 3 | 0 | 0 | 0 of 3 | 3 of 3 | 0 of 6 | AG01 to AG10 |
<!-- end: donors -->

### Samples per segment
<!-- generated: segments -->
| Cohort | Arm | Samples (people) per segment, as written in the record |
| --- | --- | --- |
| GSE44076 | control | Left 23 (23); Right 27 (27) |
| GSE44076 | patient | Left 60 (60); Right 38 (38) |
| GSE41258 | patient | Ascending colon 12 (12); Cecum 5 (5); Descending colon 5 (5); Rectosigmoid 9 (8); Sigmoid colon 11 (11); Transverse colon 3 (3); not recorded 9 (9) |
| GSE161023 | control | right 7 |
| GSE161023 | patient | right 106 |
| GSE4107 | control | not recorded 10 (10) |
| GSE4107 | patient | not recorded 12 (12) |
| GSE106582 | patient | not recorded 117 (117) |
| GSE90627 | patient | not recorded 96 (32) |
| GSE97689 | patient | not recorded 92 (23) |
| GSE37175 | patient | not recorded 88 (15) |
| GSE76987 | control | left 10 (10); right 10 (10) |
| GSE76987 | patient | left 6 (6); right 15 (15) |
| GSE315715 | control | colon 10 (10) |
| GSE315715 | patient | colon 14 (14); rectum 9 (9) |
| GSE23194 | control | not recorded 12 (12) |
| GSE23194 | patient | not recorded 5 (5) |
| GSE23011 | control | not recorded 4 (4) |
| GSE23011 | patient | not recorded 4 (4) |
| GSE20916 | control | ascending 1; caecum 1; rectum 1; sigmoid 2; transverse 2 |
| GSE20916 | patient | ascending 2; caecum 1; descending 1; not recorded 20; rectum 6; sigmoid 7 |
| GSE66407 | control | ascendens 14 (14); bulbus durodenum 13 (13); coecum 9 (9); descendens 14 (13); ileum 6 (6); rectum 16 (15); sigmoideum 14 (14); transversum 13 (13) |
| SRP068609 | control | rectum 57 (17); sigmoid 162 (42) |
| GSE319878 | control | C 57 (57); R 57 (57); S 57 (57) |
| TCGA-COAD | patient | Ascending Colon 11 (11); Cecum 7 (7); Descending Colon 1 (1); Hepatic Flexure 3 (3); Sigmoid Colon 14 (14); Splenic Flexure 2 (2); Transverse Colon 1 (1); not recorded 2 (2) |
| TCGA-READ | patient | Rectosigmoid Junction 4 (4); Rectum 5 (5); not recorded 1 (1) |
| GSE193677 | control | Cecum 84 (84); Ileum 121 (121); LeftColon 6 (6); Rectum 225 (225); RightColon 18 (18); Sigmoid 2 (2); Transverse 5 (5) |
| GSE11223 | control | ascending colon 17 (17); descending colon 23 (23); sigmoid colon 27 (26); terminal ileum 6 (6) |
| GSE20881 | control | ascending colon 17 (14); descending colon 23 (11); sigmoid colon 27 (17); terminal ileum 6 (6) |
| GSE48634 | control | ascending colon 13 (13); descending colon 17 (17); rectum 26 (26); terminal ileum 13 (13) |
| GSE139179 | control | ascending colon 18 (18); ileum 15 (15); sigmoid colon 18 (18) |
| GSE105074 | control | Ascending colon 15 (15); Rectum 15 (15) |
| GSE179285 | control | ascending/descending colon 12 (12); sigmoid colon 11 (11); terminal ileum 8 (8) |
| E-MTAB-9658 | control | caecum 9 (9); ileum 11 (11); rectum 12 (12) |
| E-MTAB-5464 | control | ascending colon 5 (5); sigmoid colon 11 (11); terminal ileum 11 (11) |
| GSE9254 | patient | ascending 3 (3); cecum 2 (2); rectum 7 (7); sigmoid 4 (4); transverse 3 (3) |
| GSE55258 | control | Appendiceal orifice 5 (5); Ileocecal valve 5 (5); Sigmoid colon 5 (5); Terminal ileum 6 (6) |
| GSE65114 | control | Caecum 3 (3); Left 3 (3); Rectum 3 (3); Transverse 3 (3) |
| GSE111889 | control | Ascending (right-sided) colon 1; Descending (left-sided) colon 1; Ileum 21; Rectum 23; Transverse colon 4 |
| GSE185224 | control | pooled regions 6 (3) |
| GSE282122 | control | Ascending_Colon 3 (3); Descending_Colon 3 (3); Rectum 3 (3); Terminal_Ileum 3 (3) |
| GSE50746 | patient | colon 6 (3); rectum 2 (1) |
| GSE67106 | control | Bulbus duodenum 2 (2); Colon desendens 4 (4); Colon sigmoideum 4 (4); Colon transversum 4 (4); Rectum 6 (6); Terminal Ileum 2 (2) |
| GSE46513 | control | Ascending colon 2 |
| GSE46513 | patient | Ascending colon 3; Cecum 3 |
| E-MTAB-8803 | patient | rectum 6 (3) |
<!-- end: segments -->

## Overlap between series
<!-- generated: overlap -->
| Series | Compared | Shared | Of | Result |
| --- | --- | --- | --- | --- |
| GSE11223 / GSE20881 | patient number and birth date of the control donors | 30 | 30 and 30 | same people: count once |
| GSE11223 / GSE20881 | GSM named in the title of each control array | 73 | 73 and 73 | same arrays |
| GSE11223 / GSE20881 | bowel segment of the same control array in both series | 73 | 73 arrays | agrees |
| GSE11223 / GSE20881 | patient number of the same control array in both series | 3 | 73 arrays | DISAGREES: donor keys are wrong in one of the two series |
| GSE11223 | control donors with two or more arrays of one segment | 1 | 30 | plausible donor keys |
| GSE20881 | control donors with two or more arrays of one segment | 18 | 30 | implausible donor keys |
| GSE11223 / GSE20881 | patient number of the people with bowel disease | 0 | 63 and 48 | none shared |
| GSE66407 / GSE67106 | patient number, diagnosis and age | 42 | 109 and 45 | same people: count once; B11, B57 and G3 not found |
| GSE66407 / GSE67106 | the same, control donors only | 10 | 28 and 12 | count once |
| GSE44076 / GSE166427 | GSM | 246 | 246 and 486 | subseries; the other 240 samples are methylation (GSE131013) |
| GSE41258 / GSE68468 | raw file name without first letter and zeros | 390 | 390 and 390 | same arrays deposited twice |
| GSE106582 / GSE101764 | patient number | 126 | 126 and 155 | same patients, methylation |
| GSE48634 / GSE105074 | donor code (control) | 0 | 27 and 17 | codes of two lists, P and HC: not comparable |
| GSE23194 / GSE23011 | donor code (any) | 0 | 17 and 12 | no shared label; same programme, so not excluded |
| GSE4107 / GSE97689 | donor code (any) | 0 | 22 and 23 | codes of two lists: not comparable |
| TCGA-COAD / TCGA-READ | donor code (any) | 0 | 458 and 167 | no case in both |
<!-- end: overlap -->

GSE20916, GSE4107 and GSE9254 are also reused in later collections (GSE119087, GSE64985, GSE39923; named in their records). A compilation must not serve as
an independent cohort. Shared tissue banks (GSE44076 with BarcUVa-Seq, GSE161023 with GSE11223) cannot be tested from public keys: NOT RUN.

## Checks
| Check | Result |
|---|---|
| Sample list of each GEO series against the downloaded sample records | Equal for all 33 series (`geo_samples` in [`sources.csv`](../results/cohort_audit/sources.csv)) |
| SRP068609 | 278 runs found, 278 different; 219 from colon and 59 from stool |
| TCGA | COAD 546 rows with 524 different barcodes (22 tumor samples were sequenced twice); READ 177 rows |
| E-MTAB-9658 | 82 samples, as in the record |
| People per cohort, counted a second time with separate code | Equal (`tests/test_cohort_audit.py`) |
| Two sexes or ages for one person | Only ages in GSE139179, where the patients' repeated visits differ. No sex conflict |
| Left-colon outcomes of GSE161023 | Not read into any output: all 365 left samples are marked "outcome closed" |
| Expression values | The download stops if a record holds a data table. None did |

## Uncertain or not done
- **GSE161023** was not opened again, because its sample record holds the closed left outcomes. Its 481 samples have no person key here, so
  "481 people" from the December registry is not confirmed.
- **Person keys taken from titles** [INFERRED]: GSE76987 (number at the start of the library code) and GSE319878 (three titles lack the site
  letter: GSM9528457, GSM9528466 and GSM9528517; each fits the one missing site of one person).
- **Sex checks, outliers and hidden duplicates** of cohorts with closed values: NOT RUN until Gate 2.
- **Access terms.** The GEO records state no license. The general terms of GEO are NOT RUN: the page asks for a browser check, which we did
  not bypass.
- **Abstract only:** GSE4107, GSE97689, GSE9254, GSE11223 and GSE20881. Their papers are not open.
- **Controlled data** (BarcUVa-Seq, JGAD000785, HRA018980, EGAD00001015661) and the right-colon margins study are taken from Phase 2.
  Nothing was requested and nobody was contacted.
- **Not read again:** the other entries of the December registry, all rejected then. GSE157982, GSE178516, GSE95132, GSE77312, GSE37364,
  GSE28000, GSE71187, GSE62932, GSE261888, GSE141174, GSE50114, GSE50117, GSE87211, GSE117606, GSE115313, GSE166925, GSE33126, GSE41011,
  GSE46271, GSE47063, GSE136735, GSE211831, GSE80981, GSE201348, GSE214695, GSE132465, GSE231993, GSE178341, GSE56789, GSE71571,
  GSE15284, PRJNA291533, GSE144381, GSE153385, GSE210011, GSE230067, GSE37283, GSE236055 and GSE68306: NOT RUN.
- One person read the records. A second reader has not checked the hand-written fields.

## Repeat it
```bash
python scripts/audit_cohort_metadata.py fetch CACHE_DIR
```
```bash
python scripts/audit_cohort_metadata.py derive CACHE_DIR
```
```bash
python scripts/audit_cohort_metadata.py render
```
GEO adds or changes records now and then, so a later download can have another hash. `sources.csv` holds the hash of each record used here.
