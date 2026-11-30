#!/bin/bash
# s6_gates_notify.sbatch -- after the S6 gate job ends (afterany), post its
# outcome to Slack: job state, checks passed of checks run by gate, where the
# gate table and the Part C sample are. notify-slack is called by its full path.
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -uo pipefail
source hpc/config.sh
G="$P3_BASE/report_v3/tables/s6_gates.csv"
summary="no gate table written by this job"
for j in ${S6_JOBS//+/ }; do   # "+"-joined: sbatch --export splits on commas
  states=$(sacct -j "$j" -X -n -o State 2>/dev/null | awk '{print $1}' | sort | uniq -c | awk '{printf "%s%s x%s", (NR > 1 ? ", " : ""), $2, $1}')
  if [ -f "$G" ] && [ "$G" -nt "$S6_TASKS/logs/gates_started_$j" ]; then
    summary=$(awk -F, 'NR > 1 && $1 !~ /report/ {g = $1; gsub(/"/, "", g); n[g]++; if ($NF == "TRUE") p[g]++; else f++; t++; if ($NF == "TRUE") pt++}
      END {s = ""; for (k in n) s = s sprintf("%s%s %d of %d", (s == "" ? "" : ", "), k, p[k] + 0, n[k]); printf "%d of %d checks passed (%s)%s", pt + 0, t, s, (f > 0 ? "; GATES FAILED: do not submit the arrays" : "; all gates passed")}' "$G")
  fi
done
msg="imv-poly S6 gates on Torch, job $S6_JOBS: ${states:-unknown state}. $summary. Gate table: $G. Part C sample: $P3_BASE/report_v3/tables/s6_irw_sample.csv. Log: $S6_TASKS/logs/imv-s6-gates-$S6_JOBS.out."
echo "$msg"
"$KANOPKALAB/bin/notify-slack" "$msg" </dev/null || echo "Slack post failed"
