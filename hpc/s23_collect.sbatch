#!/bin/bash
# s23_collect.sbatch -- after the S2 or S3 array ends (afterany), combine its
# task files into $S23_OUT and post the outcome to Slack: job states, tasks
# done of expected, errors, collected tables and where they are. The message
# is sent on exit whether or not collecting succeeded. notify-slack is called
# by its full path ($KANOPKALAB/bin/notify-slack, hpc/config.sh).
#SBATCH --job-name=imv-s23-collect
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -uo pipefail
source hpc/config.sh
STATUS="collect failed (log: $SCRATCH_BASE/logs/imv-$STUDY-collect-$SLURM_JOB_ID.out)"
notify() {
  case "$STUDY" in S2) n=96 ;; *) n=16 ;; esac
  done=$({ find "$S23_TASKS/$STUDY" -name 'c*_r*.rds' -size +0 2>/dev/null || true; } | awk -F'_r' -v R="$REPS" '{sub(/\.rds$/,"",$NF); if ($NF+0 <= R) k++} END {print k+0}')
  err=$({ find "$S23_TASKS/$STUDY" -name '*.err' 2>/dev/null || true; } | wc -l | tr -d ' ')
  states=$(sacct -j "$ARRAY_JOB" -X -n -o State 2>/dev/null | awk '{print $1}' | sort | uniq -c | awk '{printf "%s%s x%s", (NR > 1 ? ", " : ""), $2, $1}')
  cpu=$(sacct -j "$ARRAY_JOB" -X -n -P -o CPUTimeRAW 2>/dev/null | awk '{s += $1} END {printf "%.0f", s / 3600}')
  msg="imv-poly $STUDY (final rerun) on Torch, array $ARRAY_JOB: ${states:-unknown states}. Tasks done: $done of $((n * REPS)) expected; $err with errors; about $cpu CPU hours allocated. $STATUS. Task files: $S23_TASKS/$STUDY. Collected tables: $S23_OUT."
  echo "$msg"
  "$KANOPKALAB/bin/notify-slack" "$msg" </dev/null || echo "Slack post failed"
}
trap notify EXIT
hpc/rscript.sh s23/collect.R --study "$STUDY" --reps "$REPS" && STATUS="collected"
