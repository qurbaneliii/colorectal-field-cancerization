# Task B model card

- Objective: healthy versus adjacent-normal field effect
- Model family: Elastic Net logistic regression
- Training accession: GSE44076 only
- Expression provenance: `raw_cel_rma`
- Final panel: CLC, DYNC1H1, FOS, VIP, SNORA12
- Panel size selected with grouped inner CV only
- Internal validation: repeated patient/donor-grouped nested CV
- External validation: none available for the field-effect task
- Acquisition confounding: Every healthy training sample is a colonoscopy biopsy and every adjacent-normal sample is a surgical margin. The class cannot be separated from the collection method, so the score must not be read as a cancer-specific field effect.
- Status: internally validated only; not clinically ready
