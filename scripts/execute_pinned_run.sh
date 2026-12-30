#!/usr/bin/env bash
set -eu
set -o pipefail
cd "$RUN_BASE/raw-analysis"
logs="$RUN_BASE/raw-evidence"
# Record only run-setting environment values. Keep credentials outside evidence.
python - "$logs/runtime.json" <<'PYCODE'
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

locks = {name: hashlib.sha256(Path(name).read_bytes()).hexdigest()
         for name in ("requirements-lock.txt", "renv.lock", "config/analysis.yaml")}
record = {
    "schema_version": 1,
    "analysis_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
    "workflow_commit": os.environ.get("GITHUB_SHA"),
    "workflow_run_id": os.environ.get("GITHUB_RUN_ID"),
    "started_utc": datetime.now(timezone.utc).isoformat(),
    "os": platform.platform(),
    "python": platform.python_version(),
    "lock_sha256": locks,
    "threads": {key: os.environ.get(key) for key in (
        "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
    )},
}
Path(sys.argv[1]).write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
PYCODE
Rscript -e 'print(sessionInfo()); print(installed.packages()[,c("Package","Version")])' > "$logs/R-session.txt"
touch "$logs/pipeline-start"
printf 'stage,status,exit_code\n' > "$logs/stages.csv"
blocked=0
while read -r target; do
  # Replays of earlier commits lack stages that were added later.
  if ! grep -q "^$target:" Makefile; then continue; fi
  if (( blocked )); then
    printf '%s,BLOCKED,\n' "$target" >> "$logs/stages.csv"
    continue
  fi
  if make "$target" 2>&1 | tee "$logs/$target.log"; then
    printf '%s,PASS,0\n' "$target" >> "$logs/stages.csv"
  else
    printf '%s,FAIL,%s\n' "$target" "$?" >> "$logs/stages.csv"
    blocked=1
  fi
done < "${STAGES_FILE:-$GITHUB_WORKSPACE/config/raw_stages.txt}"
exit "$blocked"
