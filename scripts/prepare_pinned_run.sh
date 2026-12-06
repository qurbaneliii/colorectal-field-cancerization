#!/usr/bin/env bash
set -euo pipefail
analysis_sha="${ANALYSIS_SHA:-$GITHUB_SHA}"
[[ "$analysis_sha" =~ ^[0-9a-f]{40}$ ]]
if [[ "$analysis_sha" != "$GITHUB_SHA" ]]; then
  git fetch --no-tags --depth=1 origin "$analysis_sha"
fi
git worktree add --detach "$RUN_BASE/raw-analysis" "$analysis_sha"
cd "$RUN_BASE/raw-analysis"
test "$(git rev-parse HEAD)" = "$analysis_sha"
# Replays share caches only when their input pins and dependency locks agree.
for pin in data/metadata/data_manifest.csv results/ai_audit/current_geo_archive_pins.json \
    requirements-lock.txt renv.lock; do
  cmp "$GITHUB_WORKSPACE/$pin" "$pin"
done
cd "$GITHUB_WORKSPACE"
pins=()
if [[ "$ARCHIVE_IDENTITY" == current-geo ]]; then
  pins=(--alternate-pins results/ai_audit/current_geo_archive_pins.json)
fi
python scripts/stage_geo_inputs.py --download --cache "$GEO_CACHE" \
  --worktree "$RUN_BASE/raw-analysis" \
  --evidence "$RUN_BASE/raw-evidence/inputs.json" "${pins[@]}"
