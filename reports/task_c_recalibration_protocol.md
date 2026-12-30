# Protocol: Task C threshold and calibration in a new cohort

**Status: proposal. NOT RUN. No eligible cohort has been chosen.**

## Problem

In GSE41258 the locked two-gene model ranks samples well (ROC-AUC 0.983), but at the locked threshold of 0.41 it calls
23 of 52 normal samples tumor (specificity 0.558). The calibration slope is 2.62 and the intercept -2.07. The
probabilities therefore need recalibration before they are used on another platform.

GSE41258 cannot be used for this. Its results are known, and a threshold chosen there would look better than
it is. The same applies to GSE106582, which this project has already scored.

## Cohort

| Requirement | Rule |
|---|---|
| Independence | Never used in this project, with no donor shared with GSE44076, GSE41258 or GSE106582 |
| Endpoint | Primary colorectal tumor and normal colon mucosa, with patient identifiers |
| Assay | CEMIP and ETV4 both measured. Raw files available |
| Recorded | Collection method, bowel segment and distance from the tumor for normal samples |
| Size | At least 100 tumor and 100 normal samples in each part below. With 100 normal samples and specificity 0.90, the exact 95% interval is 0.824 to 0.951 |

## Steps

1. Commit this protocol, the sample list, the code and all input hashes before opening the outcome labels.
2. Split patients once, at random with a recorded seed, into a recalibration part and a test part.
3. In the recalibration part, fit intercept and slope only: logit(p_new) = a + b logit(p). Do not change genes or coefficients.
4. In the same part, choose one threshold with the rule already used in GSE44076 (highest balanced accuracy).
5. Score the test part once. Report the original model at 0.41 and the recalibrated model side by side.

## Primary measures, in the test part

- Specificity and sensitivity at the threshold, as counts with exact 95% intervals
- Calibration slope and intercept with patient-bootstrap intervals
- ROC-AUC, which recalibration cannot change if b is positive

Recalibration counts as successful only if the slope interval includes 1, the intercept interval includes 0 and the
lower limit for specificity is above 0.80. Any other result is reported as a failure of transport.

## What this cannot show

Task C separates tumor from normal tissue. Success would not support the Task B field-effect claim or clinical use.
