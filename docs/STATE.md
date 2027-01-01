# Project state

Read this first in every session, then [FINDINGS.md](FINDINGS.md).

**Phase:** 2 (literature and data). **Updated:** 1 January 2027.
**Verdict:** not ready for submission. F1-F5 are open, the audit added F10-F25, and the search added F26-F30.

## Question
How much of the transcriptomic difference attributed to field cancerization in normal-appearing colorectal mucosa can be
accounted for by tissue procurement and bowel anatomy, when both are measured in people without cancer?

- **H1 Anatomy:** differences between healthy bowel segments predict the sign and size of the near-minus-far tumor shift.
- **H2 Procurement:** genes changed by ischemia, anesthesia or collection method are over-represented in the
  adjacent-versus-healthy difference.
- **H3 Residual:** a near-tumor gradient remains beyond what H1 and H2 predict.

The main cohorts were already analyzed, so every new test on them is post hoc.

## Phases
| Phase | Content | State |
|---|---|---|
| 0 | Stabilize: merge open work, withdraw the readiness claim, register findings | Done |
| 1 | Deep audit of every main claim ([PHASE1_AUDIT.md](PHASE1_AUDIT.md)) | Done |
| 2 | Literature and data search, without outcome analysis ([PHASE2_SEARCH.md](PHASE2_SEARCH.md)) | Waiting for the owner at the gate |
| 3 | Protocol v2, frozen before any new calculation | Not started |
| 4 | Analyses A-F | Not started |
| 5 | Engineering | Not started |
| 6 | Manuscript | Not started |
| 7 | Release, prepared but not published | Not started |
| 8 | Proposal for a second paper | Not started |

Each phase starts with a short plan, uses one pull request, and ends with a gate report. Work stops there until the owner
says "continue".

## Decisions
| Date | Decision | By |
|---|---|---|
| 31 Dec 2026 | Journal: PLOS ONE | Owner |
| 1 Jan 2027 | Issue 7 closed; all branches kept | Owner |
| 1 Jan 2027 | Pull request 21 merged with unconfirmed declaration drafts, which stay marked | Owner |
| 1 Jan 2027 | The readiness verdict is withdrawn | Owner |
| 1 Jan 2027 | The title and thesis stay unchanged until the gate of Phase 4 | Owner |
| 1 Jan 2027 | Gate of Phase 1 passed: pull request 23 merged, Phase 2 started | Owner |
| 1 Jan 2027 | Phase 2 extended: marker direction, precision for H1, novelty, data for H2. Records and papers only | Owner |
| 1 Jan 2027 | F13 is a post hoc observation and is not described as support for field cancerization. F1 and F2 stay open in both directions | Owner |

## Limits that always apply
- Never tune on or re-score sealed cohorts to choose a method. The left-colon outcomes of GSE161023 stay closed.
- Files bound by `results/phase_iv/FREEZE.json` or by release hashes are never edited. Add a version instead.
- Unwelcome results are reported. Nothing is dropped.
- Merge commits only. No force-push, squash or weakened test.
- The owner decides on spending, contacting anyone, controlled data, publishing and submitting.

## Waiting for the owner
- AI tools used in July, August and early December 2026, and what the owner reviewed personally.
- Whether an ethics committee reviewed this study; ORCID, affiliation, supervisor and contributors.
- Useful for F2: PDFs of Illig 2013 (doi 10.1002/dvdy.23893) and LaPointe 2008 (doi 10.1152/physiolgenomics.00185.2006). Both
  publishers refuse automated reading.
- Needed for the anesthesia part of H2 (F29): Supplementary Table 6 of reference 5 (doi 10.1101/2022.08.30.505238). The article itself was read.

## Results of Phase 1
- F2: near and far labels and probes are correct, and the marker shift is real. Anatomy and a tumor effect cannot be told
  apart in these cohorts.
- 66 numbers were calculated a second time with separate code, and all agree.
- The two claims about bowel position (11 and 12 in the claim table) are not supported as written.
- Fixed: the heatmaps of Figure S5 (F21) and the description of the interval method (F20).

## Results of Phase 2
- **F2:** published evidence on the position markers conflicts for sigmoid against rectum, and is missing for upper against lower
  rectum. It agrees for left against right colon.
- **H1** can be estimated with open data that this study has not used (F28), but probably not decided: the residual is known to about +/-0.02
  at best with one sigmoid-rectum set, against a shift of 0.035. GSE90627 alone sets a floor of +/-0.015. GSE97689 has no recorded segment,
  so H1 can only be bounded there.
- **H2** can be estimated only in part: delay, and biopsy against resection. Anesthesia needs a list from reference 5, which cannot separate it from surgery (F29). Storage time
  also differs between the groups of GSE44076 and cannot be tested (F30).
- **H3** cannot be settled with open data. What remains after H1 can be estimated for GSE90627 only, and its cause would stay open.
- The novelty is weak to modest: a joint, quantitative check of a known problem, not a discovery.
- Sequencing batch is ruled out as the cause of F1 (F19).
- Results already known for H1-H3 are listed in PHASE2_SEARCH.md and belong in the protocol.

## Questions for the protocol (Phase 3)
- Which datasets are primary and which only repeat the result, decided before any expression value is opened.
- Which segments to compare: near and far samples seem to lie in the distal bowel, so sigmoid versus rectum (F14). The far samples of
  GSE90627 may also come from above the sigmoid, so left colon versus rectum is the second comparison.
- Whether to use marker genes for position at all, given F2, or only the measured difference between segments.
- What counts as an answer to H1 if the spread turns out larger than assumed.
- How to handle markers at the detection floor (F11), patient PX3 (F12) and the recorded distances (F17).

## Next step
Phase 3, protocol v2, after the owner's "continue".
