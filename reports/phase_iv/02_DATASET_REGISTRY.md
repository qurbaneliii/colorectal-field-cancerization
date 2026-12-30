# Dataset registry

Searched 2026-12-29, using metadata only. `dataset_registry.csv` has 39 entries with every requested field: donors,
site, collection method, treatment, histology, distance, platform, overlap, missing information and source.

## Answer

**No open cohort compares active CRC with genuinely healthy donors in normal mucosa collected by the same recorded method.**
Two cohorts could fit that design, and neither can be used now.

| Cohort | Donors | Status | Why |
|---|---|---|---|
| [GSE161023](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161023) | LEFT 216 CRC / 130 non-CRC / 19 NA; RIGHT 106 / 7 / 3 NA (481 subjects) | BLOCKED | GEO non-CRC is a broad group: only 66 of 481 subjects are classified Healthy, 15 had previous CRC and others benign or adenoma. Method must not be inferred from side or group. |
| [JGAD000785 (JGAS000655)](https://humandbs.dbcls.jp/en/hum0430-v1) | 17 healthy, 6 adenoma, 41 early CRC, 14 advanced CRC | RESTRICTED - not accessed | Best known design for the original question, but controlled access (NBDC Type I). Needs an application by the study owner. |

**GSE161023, left colon.** The published methods name resection and rectal biopsy but give no method per sample, and GEO has no
such field. The supplement might hold it, but the publisher's site refused automated access. If you download
`ijc33616-sup-0001-Supinfo.pdf` in a browser and upload it, the check can be finished.

## Used in Phase IV

| Cohort | Comparison | Donors | Collection | Grade |
|---|---|---|---|---|
| [GSE315715 (adenoma arm)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315715) | Adenoma-adjacent vs healthy mucosa | 16 adenoma-adjacent (8 colon, 8 rectum) / 10 healthy (all colon) | screening colonoscopy biopsy | B |
| [GSE76987](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76987) | Uninvolved mucosa of polyp patients vs polyp-free controls | right 15 (10 sporadic, 5 serrated polyposis) / 10; left 6 / 10; the 10 controls gave both sides | colonoscopy biopsy | B |
| [GSE23194](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23194) | Previous CRC (after resection) vs asymptomatic | 5 / 12, all female | endoscopic biopsy | C |
| [GSE23011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23011) | Previous CRC vs asymptomatic (4 Lynch carriers not used) | 4 / 4, all female | endoscopic biopsy | C |
| [GSE97689](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97689) | Mucosa next to tumour vs at least 20 cm away | 23 patients, 4 samples each (crypt top and bottom) | not stated | B |
| [GSE90627](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90627) | Mucosa 1 cm, 5 cm and resection end | 32 rectal cancer patients, 4 samples each | surgical resection | B |
| [GSE106582](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106582) | Tumour vs CRC-patient mucosa | 77 tumour / 117 mucosa, 126 patients | surgical resection | C (Task C) |
| [GSE41258](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41258) | Tumour vs normal colon | see locked Task C result | surgical resection | C (Task C) |

## Collection method equals disease status

| Cohort | Donors | Cases | Controls |
|---|---|---|---|
| [GSE315715 (CRC arm)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315715) | 7 CRC-adjacent (6 colon) / 10 healthy | surgical resection | screening colonoscopy biopsy |
| [GSE20916](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE20916) | 17 arrays (about 16 patients) / 7; the 40 microdissected arrays all come from one patient | surgical resection, full thickness | colonoscopy biopsy |
| [GSE44076](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44076) | 98 adjacent / 50 healthy | surgical margin | colonoscopy biopsy |
| [GSE4107](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4107) | 12 / 10 | surgery, within 30 min | colonoscopy biopsy |

## Excluded or not run

| Cohort | Comparison | Reason |
|---|---|---|
| [GSE46513](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE46513) | Serrated polyposis vs polyp-free | Two controls and likely overlap. |
| [E-MTAB-8803](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-8803) | Sorted epithelium near (<2 cm) vs far (>10 cm) | Three pairs cannot reach P < 0.05 in a sign-flip test (minimum 0.25). |
| [GSE157982](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157982) | Vitamin D supplementation | No active-CRC group. |
| [GSE178516](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178516) | Lynch CRC patients vs cancer-free Lynch carriers | Different population; 770 immune genes cannot carry the locked signatures; method not recorded. |
| [GSE95132](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE95132) | CRC pairs and ACF pairs | "Healthy" samples are crypts from ACF donors, and the sampling differs from the CRC arm. |
| [GSE77312](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77312) | ACF vs normal, epithelium and stroma | Targeted panels; no CRC and no lesion-free donors. |
| [GSE37364](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37364) | Normal, adenoma, CRC biopsies | No histologically normal mucosa from CRC patients is identified. |
| [GSE28000](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28000) | Tumour vs non-tumour colon | Normals not separable into cancer-free donors and CRC patients. |
| [GSE71187](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71187) | Tumour, adenoma, embryonic, normal | No healthy versus CRC-patient distinction. |
| [GSE62932](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62932) | Tumour vs healthy | No adjacent mucosa. |
| [GSE261888](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261888) | CRC biopsy vs healthy biopsy | No adjacent mucosa; three controls. |
| [GSE141174](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141174) | Lymph nodes and tumour | Not the target tissue. |
| [GSE50114 / GSE50117](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50114) | Adenoma or CRC vs own normal | No cancer-free donors. |
| [GSE87211](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE87211) | Rectal tumour vs mucosa | Treatment recorded for every patient; no healthy donors. |
| [GSE117606](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117606) | Tumour, adenoma, adjacent | No cancer-free donors. |
| [GSE115313](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115313) | Tumour vs own normal, by diabetes | No cancer-free donors. |
| [GSE166925](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166925) | IBD vs CRC-patient normal | Comparator is IBD, not healthy. |
| [GSE33126 / GSE41011 / GSE46271 / GSE47063 / GSE136735 / GSE211831](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33126) | Tumour vs one normal site | One normal site per patient and no healthy donors, so neither a gradient nor Task B can be tested. |
| [GSE80981](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80981) | FAP: near (<=5 mm) vs >2 cm from adenoma | Three FAP patients. |
| [GSE201348](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201348) | Single-cell FAP polyps, unaffected mucosa, normal, CRC | FAP germline disease; normal and unaffected samples are not matched by collection. |
| [GSE214695 + GSE132465; GSE231993 + GSE178341](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214695) | Healthy vs CRC-patient normal single-cell | Case and control groups come from different studies, so study and disease are identical labels. |
| [GSE56789 / GSE71571 / GSE15284 / PRJNA291533](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE56789) | Healthy or intervention mucosa only | No CRC group. Pairing them with CRC samples from another study is not allowed. |
| [GSE37175](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37175) | Handling delay | Handling reference, not a disease comparison. |
| [GSE144381 / GSE153385 / GSE210011 / GSE319878 / GSE230067](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144381) | Lynch or risk cohorts, some organoids | No sporadic active CRC group with matched healthy mucosa. |
| [GSE37283 / GSE236055 / GSE68306](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37283) | Ulcerative colitis neoplasia | Colitis-associated field, a different disease process. |

## Grades

- **A:** active CRC and healthy donors, same recorded method, site and platform. None is openly available.
- **B:** same method or same patient, but a different endpoint or one missing item.
- **C:** usable with major limits. **D:** confounded. **E:** cannot answer the question.
- **?** marks a cohort whose grade depends on information that is not public.

## How the search was done

| Source | Query result | Read |
|---|---|---|
| GEO through EBI Search, three queries | 8,046 separate records | 2,024 series designs, after filtering for human expression data |
| ArrayExpress / BioStudies | 4,401 broad hits; 1,026 in a narrower query | First 1,500 of the broad set; all of the narrower set |
| ENA / SRA projects | 469 | All titles and descriptions |
| Papers and sample records | - | Full sample records for the shortlist; full text where open |

A study whose GEO text never mentions its design could have been missed. The ArrayExpress broad set was not read in full.
GSE68468 mirrors GSE41258 and GSE166427 mirrors GSE44076, so neither is new evidence.
