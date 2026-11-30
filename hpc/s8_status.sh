#!/bin/bash
# s8_status.sh -- S8 Stage 2 progress from the replication files (bash only, login node):
#   hpc/s8_status.sh
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
S8_TASKS="${S8_TASKS:-$SCRATCH_BASE/tasks_s8}"
DIR="$S8_TASKS/sim"
DONE=$({ find "$DIR" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
ERR=$({ find "$DIR" -maxdepth 1 -name '*.err' 2>/dev/null || true; } | wc -l | tr -d ' ')
echo "S8 Stage 2: $DONE of 4800 replications done, $ERR with errors (in $DIR)"
if [ "$ERR" -gt 0 ]; then
  echo "errors by reason:"
  for f in "$DIR"/*.err; do sed -n 2p "$f" | cut -c1-80; done | sort | uniq -c | sort -rn | head -10
fi
echo "replications per cell:"
{ find "$DIR" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | sed 's|.*/c\([0-9]*\)_r.*|\1|' | sort | uniq -c | awk '{printf "  cell %s: %s\n", $2, $1}'
[ -f "$S8_TASKS/submissions.tsv" ] && { echo "submissions (job, array):"; cat "$S8_TASKS/submissions.tsv"; }
