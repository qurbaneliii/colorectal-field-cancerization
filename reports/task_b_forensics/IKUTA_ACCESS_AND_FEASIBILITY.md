# JGAS000655 / JGAD000785: access and feasibility

Checked on 29 December 2026 against the [dataset page](https://humandbs.dbcls.jp/en/dataset/JGAD000785),
the [research page hum0430-v1](https://humandbs.dbcls.jp/en/hum0430-v1), the
[NBDC sharing guidelines](https://humandbs.dbcls.jp/en/guidelines/data-sharing-guidelines) and the
[source paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11546198/) (Ikuta et al., *Molecular Cancer* 2024).
The paper's public supplement, obtained from
[EMBL-EBI BioStudies](https://www.ebi.ac.uk/biostudies/studies/S-EPMC11546198), was also analysed. Nothing was applied
for and no controlled file was requested or downloaded.

**Verdict.** This is the only reviewed cohort in which the healthy-versus-CRC-associated normal contrast
can be compared under one collection procedure. It is legally accessible only through an approved
institutional application. It cannot run the published five-gene model, and it is too small for a
precise independent estimate. The public summary tables do not support the project's field genes.

## What the records say

| Item | Verified value |
|---|---|
| Identifiers | Study JGAS000655, dataset JGAD000785, NBDC research hum0430-v1, policy JGAP000001 |
| Access | Controlled, Type I security. Released 4 December 2025. FASTQ only, 2.2 TB including exomes |
| RNA-seq donors | 78: 14 advanced CRC, 41 early CRC, 6 adenoma, 17 healthy |
| RNA-seq specimens | 388: 319 normal, 52 tumour, 17 adenoma. Normal by group: 65 advanced CRC, 160 early CRC, 33 adenoma, 61 healthy |
| Library | TruSeq Stranded mRNA, NovaSeq 6000, paired 100 bp |
| Collection | All specimens were endoscopic biopsies after the same bowel preparation, frozen on dry ice. CRC was untreated at biopsy |
| Sites | Terminal ileum, right colon, left colorectum, and normal mucosa 1–2 cm from the tumour |
| Controls | People who had a colonoscopy at one of two cancer-centre hospitals. The inclusion criteria required current, past or suspected colorectal disease, so they are not a population sample. The authors selected the 78 donors from 738 participants |
| Public per donor (Tables S2 and S3) | Hospital, age, sex, stage, prior chemotherapy (none), biopsy sites and tumour site |
| Not published | RNA extraction kit (two were used), library batch, distance for non-adjacent biopsies, and histology of each normal biopsy |

The specimen counts are not independent observations.

## Donors that could be used

Donors with RNA-seq from normal mucosa, near-tumour biopsies excluded
([counts](../../results/IKUTA-DEG-03/eligible_donors_by_site.csv)). The width is that of a 95% interval at a true
AUC of 0.70. The project's target is 0.20.

| Site | Healthy | CRC (all) | CRC with a known tumour elsewhere | Interval width |
|---|---:|---:|---:|---:|
| Any | 17 | 53 | – | 0.26 |
| Left colorectum | 17 | 53 | 21 | 0.26 |
| Right colon | 15 | 47 | 30 | 0.28 |
| Terminal ileum | 16 | 44 | 43 | 0.28 |
| Sigmoid only (earlier protocol) | **7** | 28 | 17 | **0.40** |

The earlier protocol named one sigmoid biopsy per donor. With seven healthy donors that analysis would be
uninformative. Left colorectum is the largest option, but it mixes descending colon, sigmoid and rectum.
Choosing it would be a protocol change that must be made and dated before any access.

Hospital is not an alias of diagnosis (rank 3 of 3), but it is unbalanced: 2 of 17 healthy donors came from
the second hospital, against 9 of 14 patients with T2–4 cancer (Fisher P = 0.007). Those patients were also
younger (median 39.5 against 51). The authors report no visible hospital separation in a principal
component plot. Any analysis would still have to account for both.

## Direction check against the published gene lists

This used public tables only and followed [rules committed first](HEADER_AND_DIRECTION_PLAN.md). It is not
validation.

| Published comparison with healthy | Genes listed | Also in GSE44076 | Same direction | Expected by chance | P |
|---|---:|---:|---:|---:|---:|
| **T2–4, left colorectum (primary)** | 259 | 229 | 69% | 65% | 0.056 |
| T2–4, right colon | 316 | 279 | 57% | 58% | 1.0 (Holm) |
| T2–4, terminal ileum | 71 | 60 | 63% | 61% | 1.0 (Holm) |
| Tis–T1, right colon | 9 | 5 | 4 of 5 | – | 1.0 (Holm) |
| Tis–T1, left colorectum | 6 | 0 | – | – | – |

- **None of the 101 high-confidence field genes is in the primary table**, and none of the five panel genes.
- Three familiar immediate-early genes are listed for the right colon with the opposite sign. FOS is −5.10
  there against +3.54 here, EGR1 is −4.22 against +3.52, and JUN is also reversed.
- Early cancers show almost no difference from healthy donors (6 and 9 genes).

**Reading.** Status: *INCONCLUSIVE*, leaning against transport. When both groups are biopsied, the GSE44076
directions do not reappear clearly. This fits the view that much of the GSE44076 difference comes from
collection. It does not prove it. The published lists keep only large effects, drop age-associated genes,
rest on 14 patients, and differ in age, hospital and technology. A gene missing from a list may still differ.

## What the study can and cannot support

| Question | Status | Reason |
|---|---|---|
| Contrast without the biopsy-versus-resection alias | Identifiable in principle | Both groups were biopsied. Hospital is unbalanced but estimable. Library batch and extraction kit are unknown |
| A cancer-specific causal field effect | Not identifiable | Cross-sectional design, hospital controls, and a tumour already present. The authors also state that field change cannot be told apart from reaction to the tumour |
| Transport of the historical five-gene model | Blocked | SNORA12 is a small nucleolar RNA. The library enriches polyadenylated RNA and the paper analysed 17,038 protein-coding genes |
| Transport of a gene set fixed in advance and measurable on both assays | Feasible after approval | Needs a rank-based score, ordered genes and a threshold locked before any label is joined |
| Array-scale probability or cutoff | Not supported | RNA-seq counts are on a different scale. Calibration would be a new fit |
| Independence from this project | Plausible, unverified | Japanese donors and a Spanish development cohort. The published gene lists would no longer be unseen once used here, and then may not choose genes for a test in the same donors |
| Published differential-expression tables | Public | They allow direction checks only. They are not validation |

**Precision.** Even the largest eligible set misses the target. The study could show gross failure or gross
success of transport but not a precise AUC. See
[VALIDATION_PRECISION](../study_release/VALIDATION_PRECISION.md).

## Conditions for access

The guidelines require all of the following. None is held by this project as far as the repository shows.

1. A principal investigator with research experience in related studies, publications to show it, and an
   e-mail address issued by their institution.
2. A research protocol, ethics committee approval or a documented waiver, and authorisation from the head
   of the institution.
3. The Type I security checklist and a compliant storage and computing location.
4. Named users from the principal investigator's own organisation. Each collaborating organisation applies
   separately.
5. Agreement to the stated purpose only, no re-identification, no redistribution, incident reporting,
   inspection, and deletion when use ends. Retaining or sharing processed data needs its own application.

NBDC has suspended application handling and review from 29 December 2026 to 3 January 2027 and resumes on
4 January. It also warns of longer processing times.

## Draft application text (NOT SUBMITTED)

For completion and submission by an eligible investigator through the official system. Bracketed fields
are unknown and must not be guessed.

> **Dataset.** JGAD000785 (JGAS000655, hum0430-v1). RNA-seq files and specimen metadata only. Exome data are
> not needed.
>
> **Principal investigator.** [name, position, institution, institutional e-mail, DDBJ account]
>
> **Relevant publications.** [references]
>
> **Users.** [names and roles, same institution]
>
> **Ethics.** [committee, approval number and date, or waiver document] · **Institutional authorisation.**
> [name, date]
>
> **Period.** [start] to [end]
>
> **Title.** Acquisition-matched evaluation of a transcriptomic score in histologically normal colorectal
> mucosa.
>
> **Purpose.** In a public array cohort (GSE44076) a gene-expression score separated normal mucosa of
> colorectal cancer patients from mucosa of cancer-free donors without error. All cancer-associated
> specimens there were surgical and all control specimens were colonoscopic, so the effect of disease cannot
> be separated from collection. JGAD000785 collected both groups by endoscopy. We will test whether a score
> fixed before access still discriminates the groups when collection is the same.
>
> **Method.** One normal biopsy per donor from one prespecified site. Healthy donors against donors with
> untreated colorectal cancer, adenoma donors excluded. Genes, normalisation, model and threshold are locked
> and deposited before labels are joined to expression. The main result is the donor-level AUC with a 95%
> bootstrap interval, reported whatever its value. No genes or thresholds will be selected with these data.
>
> **Requested metadata.** Coded donor identifier, diagnosis, stage, age, sex, biopsy site, distance from the
> lesion, histology of the normal biopsy, hospital, collection date or batch, RNA extraction kit, library and sequencing batch,
> and RNA integrity.
>
> **Storage and computing.** [system meeting Type I requirements, location, responsible person]
>
> **Outputs.** Group-level performance and gene-level summaries. No individual-level data leave the approved
> system. Data are deleted at the end of use as the guidelines require.

## Questions to settle before anyone applies

1. Can NBDC or the data submitter confirm that library batch, extraction kit, distance and histology are
   supplied, and that healthy and CRC biopsies shared batches? If not, a new alias cannot be excluded.
2. Will the primary site change from sigmoid to left colorectum? Decide and record it first.
3. Is an interval about 0.26 wide or wider worth the governance cost? The alternative is a new collaboration
   with larger control numbers.

The earlier [analysis plan](../phase_iii/independent_validation/04_PRESPECIFIED_ANALYSIS_PLAN.md) and
[eligibility rules](../phase_iii/independent_validation/02_JGAD000785_ELIGIBILITY.md) stay in force. Their
primary analysis is infeasible twice over: SNORA12 cannot be measured and only seven healthy donors have a
sigmoid biopsy. These are recorded as negative findings, not replaced by an easier test.
