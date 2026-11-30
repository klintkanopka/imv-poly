#!/bin/bash
# s4_collect.sbatch -- after the S4 arrays end (afterany), combine the table
# files into $S4_OUT and post to Slack: tables done of 1,568, errors by reason,
# Slurm states (time-outs, out of memory) and peak memory (MaxRSS) by tier,
# CPU hours, and where the results are. The message is sent on exit whether or
# not collecting succeeded; notify-slack is called by its full path.
#SBATCH --job-name=imv-s4-collect
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -uo pipefail
source hpc/config.sh
STATUS="collect failed (log: $SCRATCH_BASE/logs/imv-s4-collect-$SLURM_JOB_ID.out)"
notify() {
  done=0; for f in "$S4_RESULTS"/*.rds; do [ -s "$f" ] && done=$((done + 1)); done
  err=$(ls "$S4_RESULTS"/*.rds.err 2>/dev/null | wc -l | tr -d ' ')
  reasons=$(for f in "$S4_RESULTS"/*.rds.err; do [ -f "$f" ] && sed -n 2p "$f" | cut -c1-60; done | sort | uniq -c | sort -rn | head -5 | awk '{c=$1; $1=""; printf "%s%s x%s", (NR > 1 ? "; " : ""), substr($0, 2), c}')
  bytier=""; cpu=0
  for jt in ${S4_JOBS//+/ }; do   # "+"-joined: sbatch --export splits on commas
    j=${jt%%:*}; t=${jt##*:}
    st=$(sacct -j "$j" -X -n -o State 2>/dev/null | awk '{print $1}' | sort | uniq -c | awk '{printf "%s%s x%s", (NR > 1 ? ", " : ""), $2, $1}')
    peak=$(sacct -j "$j" -n -P -o JobID,MaxRSS 2>/dev/null | awk -F'|' '$1 ~ /\.batch$/ && $2 != "" {v = $2; u = substr(v, length(v)); n = v + 0; mb = (u == "K") ? n / 1024 : (u == "M") ? n : (u == "G") ? n * 1024 : n / 1048576; if (mb > m) m = mb} END {printf "%.0f", m}')
    c=$(sacct -j "$j" -X -n -P -o CPUTimeRAW 2>/dev/null | awk '{s += $1} END {printf "%.0f", s / 3600}')
    cpu=$((cpu + c))
    bytier="$bytier [tier $t, array $j: ${st:-unknown}; peak MaxRSS ${peak:-?} MB]"
  done
  msg="imv-poly S4 (final rerun, $S4_PASS pass) on Torch: $done of 1568 tables done; $err with errors${reasons:+ ($reasons)}. By tier:$bytier. About $cpu CPU hours allocated. $STATUS. Table files: $S4_RESULTS. Collected tables: $S4_OUT. Time-outs: hpc/s4_submit.sh --resubmit TIMEOUT --time-minutes 720; out of memory: hpc/s4_submit.sh --resubmit OUT_OF_MEMORY --mem-factor 4."
  echo "$msg"
  "$KANOPKALAB/bin/notify-slack" "$msg" </dev/null || echo "Slack post failed"
}
trap notify EXIT
hpc/rscript.sh s4/collect.R --results "$S4_RESULTS" --out "$S4_OUT" --cores "${SLURM_CPUS_PER_TASK:-1}" && STATUS="collected"
