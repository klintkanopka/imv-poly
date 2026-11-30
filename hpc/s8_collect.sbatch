#!/bin/bash
# s8_collect.sbatch -- after the S8 Stage 2 array ends (afterany), collect its
# replication files (s8/collect_sim.R: gates, cell means) and post to Slack:
# job states, replications done of expected, errors, the gate lines, CPU hours,
# and where the results are. The message is sent on exit whether or not
# collecting succeeded; notify-slack is called by its full path.
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -uo pipefail
source hpc/config.sh
STATUS="collect failed (log: $S8_TASKS/logs/imv-s8-collect-$SLURM_JOB_ID.out)"
OUT="$S8_TASKS/collect-$SLURM_JOB_ID.txt"
notify() {
  DIR="$S8_TASKS/sim"
  done=$({ find "$DIR" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
  err=$({ find "$DIR" -maxdepth 1 -name '*.err' 2>/dev/null || true; } | wc -l | tr -d ' ')
  states=$(sacct -j "$S8_JOBS" -X -n -o State 2>/dev/null | awk '{print $1}' | sort | uniq -c | awk '{printf "%s%s x%s", (NR > 1 ? ", " : ""), $2, $1}')
  cpu=$(sacct -j "$S8_JOBS" -X -n -P -o CPUTimeRAW 2>/dev/null | awk '{s += $1} END {printf "%.0f", s / 3600}')
  gates=$({ grep -E '^(Data gate|Quadrature gate)' "$OUT" 2>/dev/null || true; } | tr '\n' ' ')
  msg="imv-poly S8 Stage 2 on Torch [array $S8_JOBS: ${states:-unknown}]. Replications done: $done of $EXPECTED expected; $err with errors; about $cpu CPU hours allocated. $STATUS. ${gates}Task files: $DIR. Results: $P3_BASE/report_v3/tables/s8_ability_cells.csv, s8_sim_gates.csv, report_v3/data/s8_sim.rds. Resubmit what is missing: hpc/s8_submit.sh."
  echo "$msg"
  "$KANOPKALAB/bin/notify-slack" "$msg" </dev/null || echo "Slack post failed"
}
trap notify EXIT
hpc/rscript.sh s8/collect_sim.R 2>&1 | tee "$OUT"
[ "${PIPESTATUS[0]}" -eq 0 ] && STATUS="collected"
