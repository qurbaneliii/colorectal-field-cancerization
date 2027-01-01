# Project state

Read this first in every session, then [FINDINGS.md](FINDINGS.md).

**Phase:** 0 (stabilize). **Updated:** 1 January 2027.
**Verdict:** not ready for submission. F1-F5 are open.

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
| 0 | Stabilize: merge open work, withdraw the readiness claim, register findings | Waiting for the owner at the gate |
| 1 | Deep audit of every main claim. First task: near and far labels and probe mapping (F2) | Not started |
| 2 | Literature and data search, without outcome analysis | Not started |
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

## Limits that always apply
- Never tune on or re-score sealed cohorts to choose a method. The left-colon outcomes of GSE161023 stay closed.
- Files bound by `results/phase_iv/FREEZE.json` or by release hashes are never edited. Add a version instead.
- Unwelcome results are reported. Nothing is dropped.
- Merge commits only. No force-push, squash or weakened test.
- The owner decides on spending, contacting anyone, controlled data, publishing and submitting.

## Waiting for the owner
- AI tools used in July, August and early December 2026, and what the owner reviewed personally.
- Whether an ethics committee reviewed this study; ORCID, affiliation, supervisor and contributors.
- Useful for F2: the full text of PMC5111881.

## Next step
Phase 1, after the owner's "continue".
