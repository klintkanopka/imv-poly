#!/bin/bash
# s6_submit.sh -- submit study S6 (s6/, plug-in against marginal predictions):
# the gate job, or one part's array plus a collect job (afterany) that posts to
# Slack through notify-slack by its full path.
#   hpc/s6_submit.sh gates [--dry-run]      gates M1-M3 and the Part C sample (s6/gates.R),
#                                           then a notify job (afterany)
#   hpc/s6_submit.sh A [--workers 14] [--dry-run]   Part A: 24 S2 cells x 200 replications
#   hpc/s6_submit.sh B [--dry-run]                  Part B: stress design, 20 replications
#   hpc/s6_submit.sh C [--dry-run]                  Part C: the IRW sample (s6_irw_sample.csv)
# A, B and C are refused unless report_v3/tables/s6_gates.csv shows that every
# check of M1, M2 and M3 passed. Login node, bash only. Safe to rerun: finished
# task files are skipped, so a resubmission runs only what is missing. Task
# files, temporary files and Slurm logs go to $S6_TASKS (default
# /scratch/$USER/imv-poly/tasks_s6); collected tables to report_v3/tables/s6_*.csv.
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
PART="${1:?gates, A, B or C}"; shift
DRY=0; WORKERS=""
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run) DRY=1 ;;
    --workers) WORKERS="$2"; shift ;;
    *) echo "unknown option $1" >&2; exit 1 ;;
  esac
  shift
done
[ "$TORCH_ACCOUNT" != "__SET_ME__" ] || { echo "set TORCH_ACCOUNT in hpc/config.sh" >&2; exit 1; }
[ -x "$KANOPKALAB/bin/notify-slack" ] || { echo "set KANOPKALAB in hpc/config.sh (no notify-slack at $KANOPKALAB/bin)" >&2; exit 1; }
S6_TASKS="${S6_TASKS:-$SCRATCH_BASE/tasks_s6}"
LOG="$S6_TASKS/logs"
cd "$P3_BASE"
PARTITION_OPT=(); [ -n "$TORCH_PARTITION" ] && PARTITION_OPT=(--partition "$TORCH_PARTITION")
COMMON=(--account "$TORCH_ACCOUNT" ${PARTITION_OPT[@]+"${PARTITION_OPT[@]}"} --chdir "$P3_BASE")
GATES="report_v3/tables/s6_gates.csv"
SAMPLE="report_v3/tables/s6_irw_sample.csv"

if [ "$PART" = "gates" ]; then
  echo "gate job: s6/gates.R on 8 cpus (2G each), limit 2 hours; writes $GATES, $SAMPLE; log in $LOG"
  [ $DRY -eq 1 ] && { echo "dry run: nothing submitted"; exit 0; }
  mkdir -p "$LOG"
  J=$(sbatch --parsable "${COMMON[@]}" --export "ALL,S6_TASKS=$S6_TASKS" --cpus-per-task 8 --mem-per-cpu 2G --time 02:00:00 \
      --job-name imv-s6-gates --output "$LOG/imv-s6-gates-%j.out" "$HPC_DIR/s6_gates.sbatch")
  echo "submitted gate job $J"
  N=$(sbatch --parsable "${COMMON[@]}" --dependency "afterany:$J" --export "ALL,S6_JOBS=$J,S6_TASKS=$S6_TASKS" \
      --cpus-per-task 1 --mem 1G --time 00:10:00 --job-name imv-s6-gates-notify --output "$LOG/imv-s6-gates-notify-%j.out" \
      "$HPC_DIR/s6_gates_notify.sbatch")
  echo "submitted notify job $N (after $J ends; posts to Slack via \$KANOPKALAB/bin/notify-slack)"
  exit 0
fi

# the gates must have passed: every row of M1, M2, M3 has pass = TRUE (the last column)
[ -f "$GATES" ] || { echo "no $GATES: run hpc/s6_submit.sh gates first" >&2; exit 1; }
GOK=$(awk -F, 'NR > 1 && $1 ~ /^"M[123]"$/ {g[$1]++; if ($NF != "TRUE") bad++}
               NR > 1 && $1 ~ /error/ {bad++}
               END {print (bad == 0 && g["\"M1\""] > 0 && g["\"M2\""] > 0 && g["\"M3\""] > 0) ? "yes" : "no"}' "$GATES")
[ "$GOK" = "yes" ] || { echo "gates did not all pass ($GATES): not submitting" >&2; exit 1; }

case "$PART" in
  A) DIR="$S6_TASKS/A"; EXPECTED=4800; CPUS=8; MEMC=2G; WALL=02:00:00 ;;
  B) DIR="$S6_TASKS/B"; EXPECTED=20; CPUS=4; MEMC=2G; WALL=01:00:00 ;;
  C) DIR="$S6_TASKS/C"; [ -f "$SAMPLE" ] || { echo "no $SAMPLE" >&2; exit 1; }
     EXPECTED=$(tail -n +2 "$SAMPLE" | grep -c .); CPUS=1; MEMC=6G; WALL=04:00:00 ;;
  *) echo "part must be gates, A, B or C" >&2; exit 1 ;;
esac
DONE=$({ find "$DIR" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
echo "S6 part $PART: $DONE of $EXPECTED tasks done (in $DIR)"
[ "$DONE" -ge "$EXPECTED" ] && { echo "nothing to submit"; exit 0; }
if [ "$PART" = "C" ]; then
  # elements (last column of the sample) that still have a table without a file
  ARRAY=$(tail -n +2 "$SAMPLE" | tr -d '"' | awk -F, '{print $1, $NF}' | while read -r tab el; do
      if [ ! -s "$DIR/$tab.rds" ]; then echo "$el"; fi
    done | sort -nu | paste -sd, -)
  echo "array: elements $ARRAY (tables packed to about 30 minutes), 1 cpu, $MEMC, limit $WALL"
else
  if [ -z "$WORKERS" ]; then
    # Part A: about 30-minute elements at S6A_SECONDS per replication (from the gate timing)
    if [ "$PART" = "A" ]; then
      SEC="${S6A_SECONDS:-45}"
      WORKERS=$(( ((EXPECTED - DONE) * SEC + CPUS * 1800 - 1) / (CPUS * 1800) ))
    else
      WORKERS=1
    fi
  fi
  ARRAY="0-$((WORKERS - 1))"
  echo "array: $WORKERS elements x $CPUS cpus, $MEMC per cpu, limit $WALL"
fi
echo "task files in $DIR; Slurm logs in $LOG; collected tables to $P3_BASE/report_v3/tables/s6_part${PART}_*.csv"
[ $DRY -eq 1 ] && { echo "dry run: nothing submitted"; exit 0; }

mkdir -p "$LOG" "$DIR"
ENV="ALL,PART=$PART,S6_TASKS=$S6_TASKS"
J=$(sbatch --parsable "${COMMON[@]}" --export "$ENV" --array "${ARRAY}%${MAX_CONCURRENT:-200}" \
    --cpus-per-task "$CPUS" --mem-per-cpu "$MEMC" --time "$WALL" \
    --job-name "imv-s6-$PART" --output "$LOG/imv-s6-$PART-%A_%a.out" "$HPC_DIR/s6_worker.sbatch")
printf '%s\t%s\t%s\n' "$J" "$PART" "$ARRAY" >> "$S6_TASKS/submissions.tsv"
echo "submitted array $J"
CJ=$(sbatch --parsable "${COMMON[@]}" --dependency "afterany:$J" \
    --export "$ENV,S6_JOBS=$J,EXPECTED=$EXPECTED" --cpus-per-task 4 --mem-per-cpu 4G --time 01:00:00 \
    --job-name "imv-s6-$PART-collect" --output "$LOG/imv-s6-$PART-collect-%j.out" "$HPC_DIR/s6_collect.sbatch")
echo "submitted collect and notify job $CJ (after $J ends; posts to Slack via \$KANOPKALAB/bin/notify-slack)"
echo "progress: hpc/s6_status.sh $PART"
