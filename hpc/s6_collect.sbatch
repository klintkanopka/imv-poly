#!/bin/bash
# s6_collect.sbatch -- after an S6 array ends (afterany), summarise its task
# files (s6/collect.R) and post to Slack: job states, tasks done of expected,
# errors by reason, CPU hours, and where the task files and collected tables
# are. The message is sent on exit whether or not collecting succeeded;
# notify-slack is called by its full path.
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -uo pipefail
source hpc/config.sh
STATUS="collect failed (log: $S6_TASKS/logs/imv-s6-$PART-collect-$SLURM_JOB_ID.out)"
notify() {
  DIR="$S6_TASKS/$PART"
  done=$({ find "$DIR" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
  err=$({ find "$DIR" -maxdepth 1 -name '*.err' 2>/dev/null || true; } | wc -l | tr -d ' ')
  reasons=$(for f in "$DIR"/*.err; do [ -f "$f" ] && sed -n 2p "$f" | cut -c1-60; done | sort | uniq -c | sort -rn | head -5 | awk '{c=$1; $1=""; printf "%s%s x%s", (NR > 1 ? "; " : ""), substr($0, 2), c}')
  states=""; cpu=0
  for j in ${S6_JOBS//+/ }; do   # "+"-joined: sbatch --export splits on commas
    s=$(sacct -j "$j" -X -n -o State 2>/dev/null | awk '{print $1}' | sort | uniq -c | awk '{printf "%s%s x%s", (NR > 1 ? ", " : ""), $2, $1}')
    c=$(sacct -j "$j" -X -n -P -o CPUTimeRAW 2>/dev/null | awk '{s += $1} END {printf "%.0f", s / 3600}')
    cpu=$((cpu + c)); states="$states [array $j: ${s:-unknown}]"
  done
  msg="imv-poly S6 part $PART on Torch:$states. Tasks done: $done of $EXPECTED expected; $err with errors${reasons:+ ($reasons)}; about $cpu CPU hours allocated. $STATUS. Task files: $DIR. Collected tables: $P3_BASE/report_v3/tables/s6_part${PART}_*.csv. Resubmit what is missing: hpc/s6_submit.sh $PART."
  echo "$msg"
  "$KANOPKALAB/bin/notify-slack" "$msg" </dev/null || echo "Slack post failed"
}
trap notify EXIT
hpc/rscript.sh s6/collect.R --part "$PART" --cores "${SLURM_CPUS_PER_TASK:-1}" && STATUS="collected"
