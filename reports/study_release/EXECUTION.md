# December 2026 execution record

## 0. Baseline

Git remote HEAD and main resolved to 7f4101a0e6b94e68ed2aa4f2f1a72ca45819a280. Clean clone plus separate study/integration worktree. No tracked AGENTS.md. Historical figures, results and models retain their original history. The inventory hashes Git object content. Producer attributions come from the historical manifest and literal consumers are a lower bound on dependencies. Byte inventory does not constitute scientific review.

Python 3.12.14 in an isolated venv installed requirements-lock.txt. Ran make quality test smoke and python scripts/verify_external_results.py. PASS, 26 passed, 28 full-data tests deselected, 96 synthetic predictions, locked historical external threshold 0.41 verified. Baseline manifest covers 698 paths. Of 579 historical entries 299 matched, 211 differed by newline conversion, 19 differed otherwise and 50 paths were absent. See baseline/*.csv.

Command for exact-revision raw verification: gh workflow run full-data.yml --ref main -f runner=github-hosted -f inputs=current-geo -f analysis_sha=7f4101a0e6b94e68ed2aa4f2f1a72ca45819a280. Run 47672965215 passed 20 stages, 54 tests and 196 fresh output hashes. Original historical archive bytes unavailable. Current GEO archive hashes are independently pinned in results/ai_audit/current_geo_archive_pins.json. Historical replay run 43846818826 is a separate revision.

## 1. PR integration and replay

| PR | Audit head and comparison base | Accepted head | Remote merge | Checks and review decision |
|---|---|---|---|---|
| #8 | 56d7cf0dfc575094e9a1c40d621f6816c97530e0 over 9f721db1d498444996df13f54cb6a478554ca83b | Audit head | b0eb25b15fc823bc4e34ce07bd3814cf08107518 | Both exact-head CI runs passed. No blocking review and no required approvals. The reviewer-quota comment supplied no code review. |
| #9 | 9249314143cae30c4cf5c398fa73036616edc7e7 over #8 | 6f5fa99662061386cb897271660bbab2d1cd03fa | 95fdc934c43c358acaa136ff474570c992897acf | Re-targeted to main and compared GitHub and local diff paths. Fixed the null approval-field finding and tested rejection before metadata access. Both accepted-head CI runs passed. |
| #10 | ae08c4b7342c547fc9333a7bc1186b1d8cd8e296 over #8 | 5d76f308031b1d216fe3899334b956c1c8b2980e | 876f52c0cff4d3614de2dced9253559a1f31dacd | Re-targeted to main after #9. Preserved both byte attributes, restored sidecars from verified cache and made the verifier read-only. Both accepted-head checks and main CI passed. R sidecar repair was syntax-checked. The fresh raw-CEL path independently measured numerical parity. |

GitHub reported ADMIN for the connected owner, merge commits enabled and no applicable rules on main. Each merge used a SHA-conditional GitHub API call. Local integration merges a0d21e5, c7c9d31 and 5fb79c1 preserved the staged ancestry, then 24297c4 incorporated the verified remote merges. The original authorship, funding and disclosure files were preserved. No history rewrite or protection changes.

Command: `python experiments/frozen_reference/verify_results.py results/phase_iii/frozen_preprocessing`. PASS, 744 replayed metrics and 117 publication digests. A disposable pre-fix replay confirmed the one-file rewrite and the new verifier permits output only to a separate path. The active external verifier checks threshold 0.41. The original Phase II artifact could not be downloaded locally because its signed redirect returned 403. GitHub Actions obtained the original zip, matched SHA-256 and verified 45 partitions, 5,310 rows and 1,465 metrics, counts and intervals. [Main CI](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/47673844225) · [Phase II replay](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/47674516857)

Rollback, if authorized, should use revert commits in reverse merge order anchored to the published merge SHAs. A local review can use `git switch --detach 7f4101a` in a clean worktree.

## 2. Dataset gates

The analysis plan was frozen at a0fc1bfe05f77e9b743a2aa6a57847463abf8dda before DEV-PM-01. GSE44076 original recruitment methods verified minimum 10 cm surgical sampling and colonoscopy controls. Regression design rank 2/3 among 148 Task B donors. Zero overlap by acquisition. JGAD000785 remains controlled Type I, with no eligible donor count, overlap/assay confirmation or approval. No controlled material was accessed. See the registry and SAP. [Original methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4023701/) · [NBDC](https://humandbs-production.ddbj.nig.ac.jp/dataset/JGAD000785)

## 3. Scoring architecture

The transport refit uses only GSE44076 development, the annotation maps and a locked platform design. GSE41258 scores were sealed before the separate label CSV was created. The pin-based specimen roster comes from the previously analyzed endpoint. Bundle revision e60eba1ea6e092b3334c8237e9ffd7622966d1f4. Actual operations and input files are documented in the runbook, bundle and score manifest. Raw scoring rejects identity, endpoint, spec and component checksum errors. Research-grade canonical identity across studies still depends on trustworthy upstream identity harmonization. The new eligibility-to-legacy scoring path passed a synthetic CLI fixture with a development overlap rejection.

The shared hosted/self-hosted stage sequence is config/raw_stages.txt. Shell syntax passed locally. Hosted integration run 47674178280 exercised the shared launcher at 55215f1ceda2c7a4996e920b78f813422e39326f and passed 20 stages, 70 tests and 196 fresh output hashes. Later scorer, provenance and documentation revisions have separate CI and narrow raw-CEL checks. No labeled outcome is an input to the new fit or score operations. The legacy archived comparator has its own historical execution boundary.

## 4. Development run

DEV-PM-01 at 34d1598f63bc1eb598124ab21c510ce133d71bc8 executed `python experiments/development_pm/run.py /tmp/crc-pm results/DEV-PM-01`. PASS, 30 outer and 120 inner splits, 11,652 held-out prediction rows and 4,140 independently checked fold metrics. One native extraction used `python experiments/development_pm/prepare.py /tmp/crc-inputs/GSE44076_RAW.tar /tmp/crc-inputs/pd.hg.u219/inst/extdata/pd.hg.u219.sqlite /tmp/crc-pm --r-command /tmp/crc-Rscript`. It verified 246 CEL hashes and generated 49,386 probeset values per specimen. Fresh preparation took 139.8 s (Bash time), verified cache reuse took 1.54 s, and the Python nested analysis took 37.1 s with peak RSS 819,284 KiB and one BLAS thread. The original and generalized extractors produced equal per-sample payload hashes for all 246 CELs. Runtime environment and exact inputs are in the manifest and R/Python environment records. Native Windows evidence in the archive came from the historical experiment. See the feasibility note for fRMA/SCAN.

## 5. Validation and downstream replay

TRANSPORT-PM-01 produced 233 scores for 190 GSE41258 donors, including 181 tumor and 52 normal specimens. Independent sklearn replay verified 12 metrics and counts and 233 decisions from the sealed scores. The sealed-score evaluation reproduced the historical fixed-panel probabilities within 4.45e-16 and had zero changed classifications. For one verified real CEL, probability and decision were invariant to a companion, order reversal and a disjoint companion after serialization reload. Main results retain the conditional bootstrap and calibration valid-draw counts. Primary Task B independent validation remains BLOCKED. Group-aware permutation evidence comes from the historical analysis. Full-procedure resampling and a new permutation campaign were outside the measured comparisons.

## 6. Release checks

Python 3.12.14 locked dependencies, pip check, compileall, Ruff, synthetic smoke, 46 local no-data tests, R parse and both frozen and external replay passed. 28 full-data tests were deselected by the no-data command. Docker daemon was available. A local full build was cancelled during system packages as the 7.9 GB overlay filled. A base-image runtime attempt failed on disk capacity before R execution. The native R subset used R 4.5.1 and locked affyio/preprocessCore. The five current-GEO inputs passed the staging CLI, including 636 CEL streams. Applying the historical pin configuration to those current files failed safely on the GSE41258 archive digest. See current-geo-runs.csv for both hosted checks. Self-hosted and new native Windows execution remain unmeasured. The alias inventory retained byte-identical files with public or existing compatibility roles.

## 7. Draft and decision

| Gate | Status | Evidence and remaining requirement |
|---|---|---|
| Software readiness | PASS for hosted Linux research workflow | Audited baseline and integration analysis full-data runs passed. Local and GitHub test runs cover later code. New native Windows, full Docker image and self-hosted raw-CEL execution remain unverified. |
| Retrospective evidence readiness | PASS for measured scope | Raw-CEL development, retrospective fixed-panel transport, independent replays and figure row sources verified. This scope uses the documented conditional estimands and benchmark. |
| Task B acquisition-matched validation | BLOCKED | Verified Type I access and allowed outputs, eligible matched donors, canonical overlap review, SNORA12 and full-model scale/assay verification are required. |
| Submission readiness | BLOCKED | Waiting for author approval, domain review, publication disclosures and journal checklist review. The owner approved the MIT software license. English draft, supplement, reporting crosswalk and shortlist prepared. |

Issues #5, #6 and #7 remain open. #5 needs historical TAR or member evidence. #6 needs the controlled-data and assay gates. #7 needs an established single-array comparison and acceptance of the remaining development sensitivities.

## Hosted current-GEO acceptance and difference audit

Both full-data workflow runs passed the raw pipeline, the freshness gate and all artifact hash checks. Each used the five current-GEO pins and regenerated 196 fresh outputs. The historical exact archive produced by run 43846818826 also used current-GEO pins and remains a separately identified November execution. The original earlier TARs are still missing. [Current-GEO baseline](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/47672965215) · [Current-GEO integration](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/47674178280) · [Run and archive fingerprints](current-geo-runs.csv)

Artifact downloads through the workspace returned HTTP 403 on the signed storage redirect. The provider-hosted comparator downloaded all three zip archives, matched their signed export digests and replayed the baseline and integration bundles. On each new export the independent Phase II verifier checked 45 folds, 5,310 held-out predictions and 1,465 metric records.

| Compared exports | Exact bytes | Changed PDF/SVG with exact companion PNG | Provenance-only JSON | Manuscript wording or metadata | Other reports |
|---|---:|---:|---:|---:|---:|
| November original → December audited baseline | 127 | 55 | 6 | 5 | 3 |
| December audited baseline → December integration | 133 | 55 | 6 | 0 | 2 |

The main tables and metric CSVs matched numerically. The six JSON differences consisted of five model cards with only environment or revision fields changed, and the external report with only its evidence block changed. Remaining report differences occur in inventory and audit output, plus the historical-to-baseline publication-readiness summary. Companion PNG equality establishes raster parity. Individual vector internals were inventoried without attributing every differing byte to a specific renderer field. [Comparator and replays](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/47682072977) · [Comparison artifact](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/47682072977/artifacts/16000639418)
