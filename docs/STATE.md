# Project state

Read this first in every session, then [FINDINGS.md](FINDINGS.md).

**Phase:** full audit under the owner's master brief, before Gate 1. Protocol v2 is frozen and kept as the reserve plan. **Updated:** 2 January 2027.
**Verdict:** not ready for submission. F1-F5 are open, the audit added F10-F25, the search F26-F30, the protocol work F31 and F32, and
the cohort audit F33-F36.

## New way of working since 2 January 2027
- The master brief is `docs/MASTER_BRIEF.md` ([pull request 30](https://github.com/qurbaneliii/colorectal-field-cancerization/pull/30), not
  merged yet). GPT leads and reviews in `docs/reviews/`, Claude Code executes, and the owner approves three gates. All rules are in [AGENTS.md](../AGENTS.md).
- **No gate is approved.** Until Gate 2, cohorts with closed expression data are used through their metadata only.
- Done by Claude Code, waiting for the review: [COHORT_AUDIT.md](COHORT_AUDIT.md), one row per cohort with a proposed role.
- The phases 4 to 8 below belong to the earlier plan. They wait until the owner chooses a direction at Gate 1.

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
| 2 | Literature and data search, without outcome analysis ([PHASE2_SEARCH.md](PHASE2_SEARCH.md)) | Done |
| 3 | Protocol v2 ([PROTOCOL_V2.md](PROTOCOL_V2.md)) | **Frozen** on 1 January 2027, and again on 2 January with Zenodo as the registry (`results/protocol_v2/FREEZE.json`). Reserve plan; not registered |
| 4 | Analyses A-F | Not started. On hold until Gate 1 |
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
| 1 Jan 2027 | Gate of Phase 2 passed: pull request 24 merged, Phase 3 started as a draft only. No expression value of a new dataset is opened | Owner |
| 1 Jan 2027 | Protocol v2 approved: margin 0.0175, GSE66407 primary, sigmoid primary scenario. Corrections before the freeze | Owner |
| 1 Jan 2027 | Anesthesia (Supplementary Table 6 of reference 5) is left out | Owner |
| 1 Jan 2027 | The owner writes to the authors of GSE90627. A reply adds at most one sensitivity analysis, and only before the data are opened | Owner |
| 1 Jan 2027 | `run.py` and `run_other.py` do not run on real data until the owner sends the link of the OSF registration | Owner |
| 2 Jan 2027 | OSF does not work for the owner, so the registration goes to Zenodo. New freeze before the registration, with no change to the analysis ([PROTOCOL_V2_DEVIATIONS.md](PROTOCOL_V2_DEVIATIONS.md)). The first freeze is kept as `FREEZE_2027-01-01.json` | Owner |
| 2 Jan 2027 | The text of the registration is the owner's version in [REGISTRATION.md](REGISTRATION.md), with four statements corrected (F32) and the new registry, commits and hash. **Not published yet** | Owner |
| 2 Jan 2027 | The owner publishes the Zenodo record. Before any data are opened, the MD5 values on Zenodo are compared with the stored ones | Owner |
| 2 Jan 2027 | The affiliation stays "Independent researcher" | Owner |
| 2 Jan 2027 | The corresponding email is qurbanelifeyzullayev24@gmail.com. The manuscript still has the old address; change it in Phase 6, not before | Owner |
| 2 Jan 2027 | Master brief with new roles and three gates. Protocol v2 stays unchanged as the reserve plan: "Registration on OSF or Zenodo is not needed now." | Owner, in the brief (pull request 30) |

## Limits that always apply
- Never tune on or re-score sealed cohorts to choose a method. The left-colon outcomes of GSE161023 stay closed.
- Files bound by `results/phase_iv/FREEZE.json`, `results/protocol_v2/FREEZE.json` or release hashes are never edited. Add a version instead.
- Unwelcome results are reported. Nothing is dropped.
- Merge commits only. No force-push, squash or weakened test.
- The owner decides on spending, contacting anyone, controlled data, publishing and submitting.

## Waiting for the owner
- AI tools used in July, August and early December 2026, and what the owner reviewed personally.
- Whether an ethics committee reviewed this study; ORCID and supervisor.
- Useful for F2: PDFs of Illig 2013 (doi 10.1002/dvdy.23893) and LaPointe 2008 (doi 10.1152/physiolgenomics.00185.2006). Both
  publishers refuse automated reading.
- The Zenodo record and its DOI, only if Protocol v2 is used. The package is ready and the brief does not ask for it now.
- A reply of the GSE90627 authors, who were contacted on 1 January 2027 (UTC). We do not wait for it.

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
- **H2** can be estimated only in part: delay, and biopsy against resection. Anesthesia is left out, because no open list separates it from surgery (F29). Storage time
  also differs between the groups of GSE44076 and cannot be tested (F30).
- **H3** cannot be settled with open data. What remains after H1 can be estimated for GSE90627 only, and its cause would stay open.
- The novelty is weak to modest: a joint, quantitative check of a known problem, not a discovery.
- Sequencing batch is ruled out as the cause of F1 (F19).
- Results already known for H1-H3 are listed in PHASE2_SEARCH.md and belong in the protocol.

## Protocol of Phase 3
- **H1 is estimation, not a test.** At the middle and high spread, "inconclusive" is the most likely outcome of the primary analysis if position explains 0 to 100% of the shift
  (64 to 98%). If the score falls toward the rectum, as F1 suggests, "not explained" is the most likely outcome: 83% for a healthy difference of -0.010 and 98% for
  -0.019, at the middle spread.
- There is a fifth outcome, "over-explained": position predicts more than was observed.
- "Not explained" is partly expected from F1 and GSE315715, and would not confirm H3.
- Primary: GSE66407, far sample in the sigmoid. Replication: SRP068609 (epithelium). Third scenario: GSE319878 (left colon).
- The H1 program runs on synthetic files from start to end and gives the planted answer in all eight cases. So does the program for H2, robustness and classifier.
  Both also ran on random numbers in the real file formats.
- The HG-U219 anchor comes from the patients on whom the genes were selected; it is divided by 1.019. The processing of GSE66407 and GSE44076 differs, so both are also processed from raw arrays by one program.
- The programs refuse real data until `results/protocol_v2/REGISTRATION.txt` holds the DOI of the Zenodo record, as one complete line and nothing else.
- **Never edit a file that `results/protocol_v2/FREEZE.json` lists.** A change after the freeze is a deviation and goes to PROTOCOL_V2_DEVIATIONS.md first.
- The data files are not in the repository. `python experiments/protocol_v2/freeze.py download CACHE_DIR` fetches them and compares them with the freeze.

## Next step
1. GPT reviews the cohort audit and sets each point to VERIFIED or reports it. Claude Code fixes what is accepted.
2. GPT finishes its own audit and the search for a direction, and writes the report for Gate 1. **Then stop** for the owner.

## If Protocol v2 is used after all
Nothing below starts without the owner. The owner publishes the Zenodo record and sends its DOI. Then, in this order:
1. Compare the MD5 value of each of the four files on Zenodo with [checksums.csv](../reports/zenodo_package/checksums.csv). If one differs, stop and report. Compare them again at the end of
   Phase 4, because Zenodo lets the owner change files for some weeks. The DOI must be the one of this version, not the one for all versions.
2. Write `https://doi.org/10.5281/zenodo.NUMBER`, and nothing else, to `results/protocol_v2/REGISTRATION.txt`.
3. Run `pytest tests/test_protocol_v2.py -k "lock or freeze"`.
4. Start Phase 4 with a short plan. Only then run `run.py` and `run_other.py`.
