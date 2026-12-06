# December 2026 execution record

## 0. Baseline

Git remote HEAD and main resolved to 7f4101a0e6b94e68ed2aa4f2f1a72ca45819a280. Clean clone plus separate study/integration worktree. No tracked AGENTS.md. Historical figures, results and models retain their original history. The inventory hashes Git object content. Producer attributions come from the historical manifest and literal consumers are a lower bound on dependencies. Byte inventory does not constitute scientific review.

Python 3.12.14 in an isolated venv installed requirements-lock.txt. Ran make quality test smoke and python scripts/verify_external_results.py. PASS, 26 passed, 28 full-data tests deselected, 96 synthetic predictions, locked historical external threshold 0.41 verified. Baseline manifest covers 698 paths. Of 579 historical entries 299 matched, 211 differed by newline conversion, 19 differed otherwise and 50 paths were absent. See baseline/*.csv.

Command for exact-revision raw verification: gh workflow run full-data.yml --ref main -f runner=github-hosted -f inputs=current-geo -f analysis_sha=7f4101a0e6b94e68ed2aa4f2f1a72ca45819a280. Run 47672965215. Original historical archive bytes unavailable. Current GEO archive hashes are independently pinned in results/ai_audit/current_geo_archive_pins.json. Historical replay run 43846818826 is a separate revision.
