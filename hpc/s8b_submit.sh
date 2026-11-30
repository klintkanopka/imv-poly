#!/bin/bash
# s8b_submit.sh -- submit S8 Stage 2b (s8/truth_worker.R):
# an array of 24 elements, one per S6 Part A cell (200
# replications each, about 30 minutes), plus a collect job (afterany) that runs
# s8/collect_truth.R and posts to Slack through notify-slack by its full path.
#   hpc/s8b_submit.sh [--all] [--dry-run]
# --all: the fully crossed design, all 96 S2 cells (element = cell - 1), in the
# same task folder, so the 24 cells already run are skipped; results go under
# _crossed names (s8_truth_crossed.rds, s8_ability_truth_crossed_*.csv,
# s8_truth_crossed_gates.csv) and the 24-cell results are kept.
# Login node, bash only. Safe to rerun: finished replication files are skipped,
# and only cells with missing replications are submitted. Task files and Slurm
# logs go to $S8B_TASKS (default /scratch/$USER/imv-poly/tasks_s8b), with one
# respondent-level file per cell in $S8B_TASKS/persons (stays on scratch); collected
# results to report_v3/data/s8_truth.rds and report_v3/tables/s8_ability_truth_cells.csv,
# s8_ability_truth_byK.csv, s8_truth_gates.csv. The collector needs S2's report_v3/data/s2_merge.rds,
# s2_fits.rds and Stage 2's s8_sim.rds; this script refuses to submit without them.
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
DRY=0; DESIGN=s6a
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run) DRY=1 ;;
    --all) DESIGN=all ;;
    *) echo "unknown option $1" >&2; exit 1 ;;
  esac
  shift
done
[ "$TORCH_ACCOUNT" != "__SET_ME__" ] || { echo "set TORCH_ACCOUNT in hpc/config.sh" >&2; exit 1; }
[ -x "$KANOPKALAB/bin/notify-slack" ] || { echo "no notify-slack at $KANOPKALAB/bin" >&2; exit 1; }
S8B_TASKS="${S8B_TASKS:-$SCRATCH_BASE/tasks_s8b}"
DIR="$S8B_TASKS/sim"; LOG="$S8B_TASKS/logs"
cd "$P3_BASE"
for f in s2_merge.rds s2_fits.rds s8_sim.rds; do
  [ -s "report_v3/data/$f" ] || { echo "missing report_v3/data/$f (the collector compares with S2 and Stage 2): copy it first" >&2; exit 1; }
done
PARTITION_OPT=(); [ -n "$TORCH_PARTITION" ] && PARTITION_OPT=(--partition "$TORCH_PARTITION")
COMMON=(--account "$TORCH_ACCOUNT" ${PARTITION_OPT[@]+"${PARTITION_OPT[@]}"} --chdir "$P3_BASE")
if [ "$DESIGN" = all ]; then
  CELLS=($(seq 1 96))   # cells_A()$cell, element = position = cell - 1
  RESULTS="report_v3/{data/s8_truth_crossed.rds,tables/s8_ability_truth_crossed_cells.csv,tables/s8_ability_truth_crossed_byKprofile.csv,tables/s8_ability_truth_crossed_margins.csv,tables/s8_ability_truth_crossed_lm.csv,tables/s8_truth_crossed_gates.csv}"
else
  CELLS=(13 15 18 19 21 24 37 39 42 43 45 48 61 63 66 67 69 72 85 87 90 91 93 96)   # s6_cells_A()$cell, element = position
  RESULTS="report_v3/{data/s8_truth.rds,tables/s8_ability_truth_cells.csv,tables/s8_ability_truth_byK.csv,tables/s8_truth_gates.csv}"
fi
NCELLS=${#CELLS[@]}; EXPECTED=$((NCELLS * 200)); CPUS=2; MEMC=2G; WALL=02:00:00

DONE=0; PDONE=0; EL=()
for i in "${!CELLS[@]}"; do   # a cell is done when its 200 replications and its respondent-level file exist
  n=$({ find "$DIR" -maxdepth 1 -name "$(printf 'c%03d_r*.rds' "${CELLS[$i]}")" -size +0 2>/dev/null || true; } | wc -l | tr -d ' ')
  DONE=$((DONE + n))
  if [ -s "$(printf '%s/persons/c%03d.rds' "$S8B_TASKS" "${CELLS[$i]}")" ]; then PDONE=$((PDONE + 1)); fi
  if [ "$n" -lt 200 ] || [ ! -s "$(printf '%s/persons/c%03d.rds' "$S8B_TASKS" "${CELLS[$i]}")" ]; then EL+=("$i"); fi
done
echo "S8 Stage 2b ($DESIGN design): $PDONE of $NCELLS cells done; $DONE of $EXPECTED replications done (in $DIR)"
[ ${#EL[@]} -eq 0 ] && { echo "nothing to submit"; exit 0; }
ARRAY=$(IFS=,; echo "${EL[*]}")
echo "array: elements $ARRAY (one cell each), $CPUS cpus, $MEMC per cpu, limit $WALL"
echo "task files in $DIR; Slurm logs in $LOG; respondent-level files in $S8B_TASKS/persons; collected results to $P3_BASE/$RESULTS"
[ $DRY -eq 1 ] && { echo "dry run: nothing submitted"; exit 0; }

mkdir -p "$LOG" "$DIR"
ENV="ALL,S8B_TASKS=$S8B_TASKS,S8B_DESIGN=$DESIGN"
J=$(sbatch --parsable "${COMMON[@]}" --export "$ENV" --array "${ARRAY}%${MAX_CONCURRENT:-200}" \
    --cpus-per-task "$CPUS" --mem-per-cpu "$MEMC" --time "$WALL" \
    --job-name imv-s8b-sim --output "$LOG/imv-s8b-sim-%A_%a.out" "$HPC_DIR/s8b_worker.sbatch")
printf '%s\t%s\t%s\n' "$J" "$DESIGN" "$ARRAY" >> "$S8B_TASKS/submissions.tsv"
echo "submitted array $J"
CJ=$(sbatch --parsable "${COMMON[@]}" --dependency "afterany:$J" \
    --export "$ENV,S8B_JOBS=$J,EXPECTED=$EXPECTED,NCELLS=$NCELLS" --cpus-per-task 1 --mem 8G --time 00:30:00 \
    --job-name imv-s8b-collect --output "$LOG/imv-s8b-collect-%j.out" "$HPC_DIR/s8b_collect.sbatch")
echo "submitted collect and notify job $CJ (after $J ends; posts to Slack via \$KANOPKALAB/bin/notify-slack)"
echo "progress: hpc/s8b_status.sh$([ "$DESIGN" = all ] && echo " --all")"
