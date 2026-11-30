#!/bin/bash
# s23_status.sh -- progress of study S2 or S3 from its task files (bash only,
# for a login node):  hpc/s23_status.sh S2 200
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
STUDY="${1:?study S2 or S3}"; REPS="${2:?replications per cell}"
case "$STUDY" in S2) NCELLS=96 ;; S3) NCELLS=16 ;; *) echo "study must be S2 or S3" >&2; exit 1 ;; esac
DIR="${S23_TASKS:-$SCRATCH_BASE/tasks_v3}/$STUDY"
EXPECTED=$(( NCELLS * REPS ))
DONE=$({ find "$DIR" -name 'c*_r*.rds' -size +0 2>/dev/null || true; } | awk -F'_r' -v R="$REPS" '{sub(/\.rds$/,"",$NF); if ($NF+0 <= R) n++} END {print n+0}')
ERR=$({ find "$DIR" -name '*.err' 2>/dev/null || true; } | wc -l | tr -d ' ')
printf '%s: %d of %d tasks done (%.1f%%), %d with errors\n' "$STUDY" "$DONE" "$EXPECTED" "$(echo "100*$DONE/$EXPECTED" | bc -l)" "$ERR"
if [ "$ERR" -gt 0 ]; then
  echo "most recent errors:"
  ls -t "$DIR"/*.err 2>/dev/null | head -5 | while read -r f; do echo "  $(basename "$f"): $(tail -n 1 "$f")"; done
fi
