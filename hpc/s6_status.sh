#!/bin/bash
# s6_status.sh -- S6 progress from the task files (bash only, login node):
#   hpc/s6_status.sh A      (or B, C)
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
PART="${1:?part A, B or C}"
S6_TASKS="${S6_TASKS:-$SCRATCH_BASE/tasks_s6}"
DIR="$S6_TASKS/$PART"
case "$PART" in
  A) EXPECTED=4800 ;; B) EXPECTED=20 ;;
  C) EXPECTED=$(tail -n +2 "$P3_BASE/report_v3/tables/s6_irw_sample.csv" | grep -c .) ;;
  *) echo "part must be A, B or C" >&2; exit 1 ;;
esac
DONE=$({ find "$DIR" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
ERR=$({ find "$DIR" -maxdepth 1 -name '*.err' 2>/dev/null || true; } | wc -l | tr -d ' ')
echo "S6 part $PART: $DONE of $EXPECTED tasks done, $ERR with errors (in $DIR)"
if [ "$ERR" -gt 0 ]; then
  echo "errors by reason:"
  for f in "$DIR"/*.err; do sed -n 2p "$f" | cut -c1-80; done | sort | uniq -c | sort -rn | head -10
fi
[ -f "$S6_TASKS/submissions.tsv" ] && { echo "submissions (job, part, array):"; cat "$S6_TASKS/submissions.tsv"; }
