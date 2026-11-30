#!/bin/bash
# s8_submit.sh -- submit S8 Stage 2 (s8/sim_worker.R,
# simulation arm): an array of 24 elements, one per S6 Part A cell (200
# replications each, about 30 minutes), plus a collect job (afterany) that runs
# s8/collect_sim.R and posts to Slack through notify-slack by its full path.
#   hpc/s8_submit.sh [--dry-run]
# Login node, bash only. Safe to rerun: finished replication files are skipped,
# and only cells with missing replications are submitted. Task files and Slurm
# logs go to $S8_TASKS (default /scratch/$USER/imv-poly/tasks_s8); collected
# results to report_v3/data/s8_sim.rds and report_v3/tables/s8_ability_cells.csv,
# s8_sim_gates.csv. The collector needs S2's report_v3/data/s2_merge.rds,
# s2_fits.rds and s2_estimates.rds; this script refuses to submit without them.
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
DRY=0
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run) DRY=1 ;;
    *) echo "unknown option $1" >&2; exit 1 ;;
  esac
  shift
done
[ "$TORCH_ACCOUNT" != "__SET_ME__" ] || { echo "set TORCH_ACCOUNT in hpc/config.sh" >&2; exit 1; }
[ -x "$KANOPKALAB/bin/notify-slack" ] || { echo "no notify-slack at $KANOPKALAB/bin" >&2; exit 1; }
S8_TASKS="${S8_TASKS:-$SCRATCH_BASE/tasks_s8}"
DIR="$S8_TASKS/sim"; LOG="$S8_TASKS/logs"
cd "$P3_BASE"
for f in s2_merge.rds s2_fits.rds s2_estimates.rds; do
  [ -s "report_v3/data/$f" ] || { echo "missing report_v3/data/$f (the collector compares with S2): copy it first" >&2; exit 1; }
done
PARTITION_OPT=(); [ -n "$TORCH_PARTITION" ] && PARTITION_OPT=(--partition "$TORCH_PARTITION")
COMMON=(--account "$TORCH_ACCOUNT" ${PARTITION_OPT[@]+"${PARTITION_OPT[@]}"} --chdir "$P3_BASE")
CELLS=(13 15 18 19 21 24 37 39 42 43 45 48 61 63 66 67 69 72 85 87 90 91 93 96)   # s6_cells_A()$cell, element = position
EXPECTED=4800; CPUS=2; MEMC=2G; WALL=02:00:00

DONE=$({ find "$DIR" -maxdepth 1 -name '*.rds' -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
echo "S8 Stage 2: $DONE of $EXPECTED replications done (in $DIR)"
[ "$DONE" -ge "$EXPECTED" ] && { echo "nothing to submit"; exit 0; }
EL=()
for i in "${!CELLS[@]}"; do
  n=$({ find "$DIR" -maxdepth 1 -name "$(printf 'c%03d_r*.rds' "${CELLS[$i]}")" -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
  [ "$n" -lt 200 ] && EL+=("$i")
done
ARRAY=$(IFS=,; echo "${EL[*]}")
echo "array: elements $ARRAY (one cell each), $CPUS cpus, $MEMC per cpu, limit $WALL"
echo "task files in $DIR; Slurm logs in $LOG; collected results to $P3_BASE/report_v3/{data/s8_sim.rds,tables/s8_ability_cells.csv,tables/s8_sim_gates.csv}"
[ $DRY -eq 1 ] && { echo "dry run: nothing submitted"; exit 0; }

mkdir -p "$LOG" "$DIR"
ENV="ALL,S8_TASKS=$S8_TASKS"
J=$(sbatch --parsable "${COMMON[@]}" --export "$ENV" --array "${ARRAY}%${MAX_CONCURRENT:-200}" \
    --cpus-per-task "$CPUS" --mem-per-cpu "$MEMC" --time "$WALL" \
    --job-name imv-s8-sim --output "$LOG/imv-s8-sim-%A_%a.out" "$HPC_DIR/s8_worker.sbatch")
printf '%s\t%s\n' "$J" "$ARRAY" >> "$S8_TASKS/submissions.tsv"
echo "submitted array $J"
CJ=$(sbatch --parsable "${COMMON[@]}" --dependency "afterany:$J" \
    --export "$ENV,S8_JOBS=$J,EXPECTED=$EXPECTED" --cpus-per-task 1 --mem 8G --time 00:30:00 \
    --job-name imv-s8-collect --output "$LOG/imv-s8-collect-%j.out" "$HPC_DIR/s8_collect.sbatch")
echo "submitted collect and notify job $CJ (after $J ends; posts to Slack via \$KANOPKALAB/bin/notify-slack)"
echo "progress: hpc/s8_status.sh"
