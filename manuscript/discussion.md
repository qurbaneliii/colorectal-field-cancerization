# Discussion

Two features of how tissue is collected can each produce an apparent field signal in public colorectal
data. In GSE44076, collection method is identical to disease status, and stress genes alone nearly
reproduced a classifier with almost perfect internal performance. In the within-patient comparisons, distance from the tumor is
entangled with position along the bowel, and adjusting for position removed the signal in one of
two cohorts. What remains is a gradient toward the tumor profile in GSE97689 that these checks did not explain and that no
independent cohort confirms.

## Relation to earlier work

The confounding is not specific to one dataset. A study of early-onset colorectal cancer reported seven genes raised in patient
mucosa, including FOS, FOSB, EGR1 and VIP [23]. FOS and VIP are also in our
panel. In that dataset, GSE4107, the public record describes patient samples as surgical and control samples
as colonoscopy biopsies. FOS and EGR1 respond within minutes to stimulation [15], and VIP
marks nerve tissue. Two independent studies with the same design can agree on
the same genes because they share the same collection difference.

This does not show that field effects are absent. A study that took endoscopic biopsies from both healthy people and patients
reported expression differences in normal mucosa of patients with colorectal cancer [7]. Its design
avoids the main problem described here. Its individual-level data are under controlled access, so we could not test our signatures in it.

Single-cell data do not remove the problem by themselves. When healthy and tumor-adjacent cells are taken from separate
studies, as in a recent comparison that combined several datasets [24], study, collection method and disease status can again coincide.

## The within-patient gradient

Comparing two samples from one patient removes differences between people, including age, sex and
genotype. It does not remove differences between places. PRAC1 was the gene that differed most between proximal and distal mucosa
in GSE161023 [6], and lower-bowel genes rose toward the tumor in both of our cohorts. For a
rectal tumor this is expected, because the proximal resection end usually lies in the colon.

The adjustment has limits in both directions. The marker genes measure position imperfectly, so
some position effect may remain in GSE97689. If a tumor changed the marker genes themselves, the
adjustment would remove real signal. In GSE90627 few patients had near and far samples from similar positions, so the
estimate there is imprecise and does not show that the gradient is absent. The bowel segments in GSE97689 are not in the public
record, and knowing them would resolve much of this uncertainty.

The checks for stress genes and stray tumor cells do not explain the gradient alone. The combined
adjustment left a small shift in GSE97689 with an interval close to zero. We regard it as a lead for a designed study,
not as a demonstrated field effect.

## Lessons for prediction studies

Internal validation protects against overfitting to samples. It does not protect against a label that
means something else. The GSE44076 classifier passed grouped nested cross-validation and bootstrap analysis, and a simpler
fixed-setting model passed a label-permutation test, because the label was collection method as much as disease. The adenoma/polyp
classifier shows a second failure: ROC-AUC fell from 0.860 to 0.613 in a new cohort, and
the interval includes no discrimination. Age alone reached 0.806 there.

Three inexpensive checks would expose many such problems. Authors can report collection method for each group,
score stress and depth genes as a baseline, and compare results with random gene sets of the same
size.

## What a decisive study needs

A convincing test needs healthy donors and patients with active, untreated cancer sampled by the same
method in the same bowel segment, with collection-to-preservation time and distance from the tumor recorded.
Within patients, near and far samples should come from the same segment, or
healthy donors should be sampled at the same pairs of positions to measure the normal gradient. The number of healthy
donors matters most: with 17 controls and 53 cases, the standard error of an ROC-AUC near 0.5 is about 0.08. Existing collections
could contribute if per-sample collection method and diagnosis were released.
