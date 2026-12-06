#!/usr/bin/env bash
set -eu
set -o pipefail
cd "$RUN_BASE/raw-analysis"
logs="$RUN_BASE/raw-evidence"
touch "$logs/pipeline-start"
printf 'stage,status,exit_code\n' > "$logs/stages.csv"
blocked=0
while read -r target; do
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
done < "$GITHUB_WORKSPACE/config/raw_stages.txt"
exit "$blocked"
