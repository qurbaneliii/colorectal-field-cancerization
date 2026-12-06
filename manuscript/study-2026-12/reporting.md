# Reporting crosswalk and independent review

Coverage describes this draft. An independent reviewer should verify the items before submission.

| Framework and domain | Where addressed | Open review |
|---|---|---|
| TRIPOD+AI title, abstract and background | Manuscript title, abstract and introduction identify tissue endpoints and retrospective design | Confirm journal abstract format |
| TRIPOD+AI data sources, eligibility, outcomes and predictors | Methods, dataset registry, published tissue roster and feature records | Audit canonical donor relationships and handling variables |
| TRIPOD+AI sample size, missingness and differences | Cohort flow, SAP, design rank, conditional intervals, bootstrap invalid counts | Confirm adequacy of precision and covariate missingness for any new cohort |
| TRIPOD+AI development design, tuning and evaluation | Development model policies, inner and outer split files and refit code | Review fold-local transformation proofs and restricted feature universe |
| TRIPOD+AI model specification and performance | Model card, bundle manifest, complete metrics, calibration and operating point | Review historical threshold applicability, coefficient transport and separation |
| TRIPOD+AI interpretation, fairness and access | Limitations, public data statement and locked validation proposal | Site and subgroup performance requires sufficient independent donors |
| PROBAST+AI participants and data sources | Retrospective public cohorts with intentional tissue and case selection | High applicability concern for screening and matched-biopsy endpoints |
| PROBAST+AI predictors and outcome | Predictors generated per assay and tissue outcome retained separately for retrospective evaluation | Procurement, handling and tissue difference remain aligned with Task B outcome |
| PROBAST+AI analysis | Grouped nested selection, frozen transforms and locked evaluation | Conditional bootstrap, prior use of the external data and calibration separation remain substantive concerns |
| REMARK overview and specimens | Introduction, cohort definitions, source sampling and archived tissue analyses | Obtain exact specimen-processing and assay handling information for new material |
| REMARK laboratory assay, marker and statistics | CEL processing, marker universe, paired limma, BH corrections and sensitivity tables | Prognostic endpoint and time-to-event items are outside this tissue-comparison study |
| REMARK results and interpretation | Participants, specimen counts, association and prediction evidence, limitations | Verify individual marker effect and confidence intervals against original analysis exports |

The analysis reviewer should check design rank, endpoint–acquisition overlap, exact scope of the rank-only comparison, whether 0.41 is reported as a historical reference throughout, and which calibration slopes represent accepted bootstrap draws. The clinical reviewer should check normal histology, procurement comparability, tumor distance and external intended use. The responsible author should verify institutional wording, contribution and funding statements, publication licensing and current journal disclosure requirements.

[TRIPOD+AI](https://pubmed.ncbi.nlm.nih.gov/38626948/) · [PROBAST+AI](https://doi.org/10.1136/bmj-2024-082505) · [REMARK](https://pubmed.ncbi.nlm.nih.gov/16106022/)
