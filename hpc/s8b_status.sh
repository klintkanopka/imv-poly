#!/bin/bash
# s8b_status.sh -- S8 Stage 2b progress from the replication files (bash only, login node):
#   hpc/s8b_status.sh [--all]    (--all: the fully crossed 96-cell design)
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
S8B_TASKS="${S8B_TASKS:-$SCRATCH_BASE/tasks_s8b}"
DIR="$S8B_TASKS/sim"
NCELLS=24; [ "${1:-}" = --all ] && NCELLS=96   # both designs share the folder; the 24 cells are part of the 96
DONE=$({ find "$DIR" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
ERR=$({ find "$DIR" -maxdepth 1 -name '*.err' 2>/dev/null || true; } | wc -l | tr -d ' ')
CELLS=$({ find "$S8B_TASKS/persons" -maxdepth 1 -name 'c*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
echo "S8 Stage 2b: $CELLS of $NCELLS cells done; $DONE of $((NCELLS * 200)) replications done, $ERR with errors (in $DIR)"
if [ "$ERR" -gt 0 ]; then
  echo "errors by reason:"
  for f in "$DIR"/*.err; do sed -n 2p "$f" | cut -c1-80; done | sort | uniq -c | sort -rn | head -10
fi
echo "replications per cell:"
{ find "$DIR" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | sed 's|.*/c\([0-9]*\)_r.*|\1|' | sort | uniq -c | awk '{printf "  cell %s: %s\n", $2, $1}'
[ -f "$S8B_TASKS/submissions.tsv" ] && { echo "submissions (job, array):"; cat "$S8B_TASKS/submissions.tsv"; }
