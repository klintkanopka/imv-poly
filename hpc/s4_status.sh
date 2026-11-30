#!/bin/bash
# s4_status.sh -- S4 progress from the table files (bash only, login node):
#   hpc/s4_status.sh
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
R="${S4_RESULTS:-$SCRATCH_BASE/s4_v3}"
done=$({ find "$R" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
err=$({ find "$R" -maxdepth 1 -name '*.rds.err' 2>/dev/null || true; } | wc -l | tr -d ' ')
echo "S4: $done of 1568 tables done, $err with errors (in $R)"
if [ "$err" -gt 0 ]; then
  echo "errors by reason:"
  for f in "$R"/*.rds.err; do sed -n 2p "$f" | cut -c1-80; done | sort | uniq -c | sort -rn | head -10
fi
[ -f "$R/submissions.tsv" ] && { echo "submissions (job, tier, offset, pass):"; cat "$R/submissions.tsv"; }
