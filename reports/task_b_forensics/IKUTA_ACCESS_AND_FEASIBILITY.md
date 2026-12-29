# JGAS000655 / JGAD000785: access and feasibility

Checked on 29 December 2026 against the [dataset page](https://humandbs.dbcls.jp/en/dataset/JGAD000785),
the [research page hum0430-v1](https://humandbs.dbcls.jp/en/hum0430-v1), the
[NBDC sharing guidelines](https://humandbs.dbcls.jp/en/guidelines/data-sharing-guidelines) and the
[source paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11546198/) (Ikuta et al., *Molecular Cancer* 2024).
Nothing was applied for and no controlled file was requested or downloaded.

**Verdict.** This is the only reviewed cohort in which the healthy-versus-CRC-associated normal contrast
can be compared under one collection procedure. It is legally accessible only through an approved
institutional application. It cannot run the published five-gene model, and it is too small for a
precise independent estimate.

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
| Not published per donor | Hospital, RNA extraction kit (two were used), library batch, distance for non-adjacent biopsies, and histology of each normal biopsy |

The specimen counts are not independent observations. A Task B comparison has at most 17 healthy and
55 CRC donors.

## What the study can and cannot support

| Question | Status | Reason |
|---|---|---|
| Contrast without the biopsy-versus-resection alias | Identifiable in principle | Both groups were biopsied. Hospital, batch, age, site and stage still need donor-level metadata and overlap checks |
| A cancer-specific causal field effect | Not identifiable | Cross-sectional design, hospital controls, and a tumour already present. The authors also state that field change cannot be told apart from reaction to the tumour |
| Transport of the historical five-gene model | Blocked | SNORA12 is a small nucleolar RNA. The library enriches polyadenylated RNA and the paper analysed 17,038 protein-coding genes |
| Transport of a gene set fixed in advance and measurable on both assays | Feasible after approval | Needs a rank-based score, ordered genes and a threshold locked before any label is joined |
| Array-scale probability or cutoff | Not supported | RNA-seq counts are on a different scale. Calibration would be a new fit |
| Independence from this project | Plausible, unverified | Japanese donors and a Spanish development cohort. The published gene lists would no longer be unseen once used here, and then may not choose genes for a test in the same donors |
| Published differential-expression tables | Public | They allow direction checks only. They are not validation |

**Precision.** With all 17 healthy and 55 CRC donors eligible, the Hanley–McNeil approximation gives a
95% interval about 0.26 wide at a true AUC of 0.70. The project's target is 0.20. Eligibility at one site
will lower the numbers further. The study can therefore show gross failure or gross success of transport
but not a precise AUC. See [VALIDATION_PRECISION](../study_release/VALIDATION_PRECISION.md).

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

1. Can NBDC or the data submitter confirm that hospital, batch, distance and histology are supplied? Without
   hospital and batch, a new alias cannot be excluded.
2. How many healthy donors have an eligible biopsy at the chosen site, and were healthy and CRC biopsies
   processed in shared batches?
3. Is an interval about 0.26 wide or wider worth the governance cost? The alternative is a new collaboration
   with larger control numbers.

The earlier [analysis plan](../phase_iii/independent_validation/04_PRESPECIFIED_ANALYSIS_PLAN.md) and
[eligibility rules](../phase_iii/independent_validation/02_JGAD000785_ELIGIBILITY.md) stay in force. Their
primary analysis of the original five-gene panel is infeasible because SNORA12 cannot be measured. That
is recorded as a negative finding, not replaced by an easier test.
