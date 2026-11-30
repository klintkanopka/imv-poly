#!/bin/bash
# s8b_collect.sbatch -- after the S8 Stage 2b array ends (afterany), collect its
# replication files (s8/collect_truth.R: gates, correlations with true theta)
# and post to Slack: job states, cells done of 24, replications done, errors,
# the gate lines, the reflection count, CPU hours, and where the results are.
# S8B_DESIGN (s6a or all, from hpc/s8b_submit.sh) picks the design.
# The message is sent on exit whether or not collecting succeeded; notify-slack
# is called by its full path.
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -uo pipefail
source hpc/config.sh
STATUS="collect failed (log: $S8B_TASKS/logs/imv-s8b-collect-$SLURM_JOB_ID.out)"
OUT="$S8B_TASKS/collect-$SLURM_JOB_ID.txt"
S8B_DESIGN="${S8B_DESIGN:-s6a}"; NCELLS="${NCELLS:-24}"
if [ "$S8B_DESIGN" = all ]; then
  LABEL="S8 Stage 2b, fully crossed (96 cells)"
  RESULTS="$P3_BASE/report_v3/tables/s8_ability_truth_crossed_cells.csv, s8_ability_truth_crossed_byKprofile.csv, s8_ability_truth_crossed_margins.csv, s8_ability_truth_crossed_lm.csv, s8_truth_crossed_gates.csv, report_v3/data/s8_truth_crossed.rds"
  RESUB="hpc/s8b_submit.sh --all"
else
  LABEL="S8 Stage 2b"
  RESULTS="$P3_BASE/report_v3/tables/s8_ability_truth_cells.csv, s8_ability_truth_byK.csv, s8_truth_gates.csv, report_v3/data/s8_truth.rds"
  RESUB="hpc/s8b_submit.sh"
fi
notify() {
  DIR="$S8B_TASKS/sim"   # counts cover the whole folder (both designs share it); the collector's first line counts this design only
  cells=$({ find "$S8B_TASKS/persons" -maxdepth 1 -name 'c*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
  done=$({ find "$DIR" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
  err=$({ find "$DIR" -maxdepth 1 -name '*.err' 2>/dev/null || true; } | wc -l | tr -d ' ')
  states=$(sacct -j "$S8B_JOBS" -X -n -o State 2>/dev/null | awk '{print $1}' | sort | uniq -c | awk '{printf "%s%s x%s", (NR > 1 ? ", " : ""), $2, $1}')
  cpu=$(sacct -j "$S8B_JOBS" -X -n -P -o CPUTimeRAW 2>/dev/null | awk '{s += $1} END {printf "%.0f", s / 3600}')
  gates=$({ grep -E '^(Data gate|Quadrature gate|Reproduction gate|Reflected scales)' "$OUT" 2>/dev/null || true; } | tr '\n' ' ')
  msg="imv-poly $LABEL on Torch [array $S8B_JOBS: ${states:-unknown}]. Cells done: $cells of $NCELLS; replications $done of $EXPECTED; $err with errors; about $cpu CPU hours allocated. $STATUS. ${gates}Results: $RESULTS. Respondent-level files (scratch only): $S8B_TASKS/persons. Resubmit what is missing: $RESUB."
  echo "$msg"
  "$KANOPKALAB/bin/notify-slack" "$msg" </dev/null || echo "Slack post failed"
}
trap notify EXIT
hpc/rscript.sh s8/collect_truth.R 2>&1 | tee "$OUT"
[ "${PIPESTATUS[0]}" -eq 0 ] && STATUS="collected"
