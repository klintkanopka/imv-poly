#!/bin/bash
# s6_wrapup_notify.sbatch -- after an S6 wrap-up job ends (afterany), post its
# outcome to Slack (submitted by hpc/s6_wrapup_submit.sh, which sets MODE
# check or archive, S6_JOB and, for the archive, DEST). notify-slack is called
# by its full path.
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -uo pipefail
source hpc/config.sh
states=$(sacct -j "$S6_JOB" -X -n -o State 2>/dev/null | awk '{print $1}' | sort | uniq -c | awk '{printf "%s%s x%s", (NR > 1 ? ", " : ""), $2, $1}')
elapsed=$(sacct -j "$S6_JOB" -X -n -o Elapsed 2>/dev/null | head -1 | xargs)
if [ "$MODE" = "check" ]; then
  S="$P3_BASE/report_v3/tables/s6_partA_s2check_summary.csv"
  summary="no summary written by this job"
  if [ -f "$S" ] && [ "$S" -nt "$SCRATCH_BASE/logs/s6_check_started_$S6_JOB" ]; then
    summary=$(awk -F, 'NR == 2 {printf "%s of %s replications checked (S2 files missing: %s, errors: %s); %s estimate rows and %s fold-item rows compared, %s on one side only; largest |difference| %s (estimates), %s (fold items); replications above %s: %s", $2, $1, $3, $4, $5, $6, $7, $8, $9, $10, $11}' "$S")
  fi
  msg="imv-poly S6 wrap-up, Part A plug-in against stored S2, job $S6_JOB: ${states:-unknown state} ($elapsed). $summary. Tables: $P3_BASE/report_v3/tables/s6_partA_s2check*.csv. Log: $SCRATCH_BASE/logs/imv-s6-check-$S6_JOB.out."
else
  STATUS="$DEST/archive_status.txt"; lines="no status file"; ok=0
  [ -f "$STATUS" ] && ok=$(grep -c ' ok ' "$STATUS" || true)
  [ -f "$STATUS" ] && lines=$(awk '{printf "%s%s: %s (source %s files, tarball %s, checksum mismatches %s)", (NR > 1 ? "; " : ""), $1, $2, $3, $4, $5}' "$STATUS")
  msg="imv-poly S6 wrap-up, archive of $S6_TASKS, job $S6_JOB: ${states:-unknown state} ($elapsed). Tarballs verified: $ok of 1 expected. $lines. Archive: $DEST. Nothing was removed from scratch. Log: $SCRATCH_BASE/logs/imv-s6-archive-$S6_JOB.out."
fi
echo "$msg"
"$KANOPKALAB/bin/notify-slack" "$msg" </dev/null || echo "Slack post failed"
