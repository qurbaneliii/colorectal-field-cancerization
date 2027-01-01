# Task B model card

- Objective: healthy versus adjacent-normal field effect
- Model family: Elastic Net logistic regression
- Training accession: GSE44076 only
- Expression provenance: `raw_cel_rma`
- Final panel: CLC, DYNC1H1, FOS, VIP, SNORA12
- Panel size selected with grouped inner CV only
- Internal validation: repeated patient/donor-grouped nested CV
- Study role: First-stage primary endpoint; now a retired predictor kept as a negative benchmark
- Intended use: Benchmark for confounding by collection method. Not for prediction, for claims about field cancerization or for clinical use.
- External validation: none. An exploratory check in GSE161023 was inconclusive
- Acquisition confounding: Every healthy training sample is a colonoscopy biopsy and every adjacent-normal sample is a surgical margin. The class cannot be separated from the collection method, so the score must not be read as a cancer-specific field effect.
- Status: internally validated only; not clinically ready
