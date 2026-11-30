#!/bin/bash
# s23_submit.sh -- submit (or resubmit) study S2 or S3 of the final rerun as a
# Slurm array, plus a collect job that runs afterany and posts to Slack
# (hpc/s23_collect.sbatch; notify-slack by its full path).
#   hpc/s23_submit.sh S2 200 --dry-run     # counts, array shape; submits nothing
#   hpc/s23_submit.sh S2 200               # array size from the pilot (below)
#   hpc/s23_submit.sh S3 200 6             # explicit number of array elements
# Login node, bash only. Safe to rerun: completed task files are skipped, so a
# resubmission runs only what is missing. Task files and Slurm logs go to
# scratch ($S23_TASKS, $SCRATCH_BASE/logs); collected tables to
# $P3_BASE/report_v3/data.
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
STUDY="${1:?study S2 or S3}"; REPS="${2:?replications per cell}"; WORKERS="${3:-}"
DRY=0; for a in "$@"; do [ "$a" = "--dry-run" ] && DRY=1; done
[ "$WORKERS" = "--dry-run" ] && WORKERS=""
[ "$TORCH_ACCOUNT" != "__SET_ME__" ] || { echo "set TORCH_ACCOUNT in hpc/config.sh" >&2; exit 1; }
[ -x "$KANOPKALAB/bin/notify-slack" ] || { echo "set KANOPKALAB in hpc/config.sh (no notify-slack at $KANOPKALAB/bin)" >&2; exit 1; }

# run shape from the local pilot; override in config.sh
S23_TASKS="${S23_TASKS:-$SCRATCH_BASE/tasks_v3}"
S23_OUT="${S23_OUT:-$P3_BASE/report_v3/data}"
case "$STUDY" in
  S2) NCELLS=96; DEFAULT_WORKERS="${WORKERS_S2:-80}" ;;
  S3) NCELLS=16; DEFAULT_WORKERS="${WORKERS_S3:-10}" ;;
  *) echo "study must be S2 or S3" >&2; exit 1 ;;
esac
CPUS="${S23_CPUS:-8}"; MEM="${S23_MEM_PER_CPU:-2G}"; WALL="${S23_WALLTIME:-02:00:00}"
EXPECTED=$(( NCELLS * REPS ))
TDIR="$S23_TASKS/$STUDY"
DONE=$({ find "$TDIR" -name 'c*_r*.rds' -size +0 2>/dev/null || true; } | awk -F'_r' -v R="$REPS" '{sub(/\.rds$/,"",$NF); if ($NF+0 <= R) n++} END {print n+0}')
echo "$STUDY: $DONE of $EXPECTED tasks done (in $TDIR)"
[ "$DONE" -ge "$EXPECTED" ] && { echo "nothing to submit"; exit 0; }
if [ -z "$WORKERS" ]; then
  WORKERS="$DEFAULT_WORKERS"
  case "$WORKERS" in *[!0-9]*) echo "no array size for $STUDY: give it as the third argument" >&2; exit 1 ;; esac
  WORKERS=$(( (WORKERS * (EXPECTED - DONE) + EXPECTED - 1) / EXPECTED )); [ "$WORKERS" -ge 1 ] || WORKERS=1
fi
echo "array: $WORKERS elements x $CPUS cpus, $MEM per cpu, limit $WALL; tasks in $TDIR; collected tables to $S23_OUT"
echo "Slurm logs: $SCRATCH_BASE/logs"
[ $DRY -eq 1 ] && { echo "dry run: nothing submitted"; exit 0; }

mkdir -p "$TDIR" "$SCRATCH_BASE/logs" "$S23_OUT"
PARTITION_OPT=(); [ -n "$TORCH_PARTITION" ] && PARTITION_OPT=(--partition "$TORCH_PARTITION")
COMMON=(--account "$TORCH_ACCOUNT" ${PARTITION_OPT[@]+"${PARTITION_OPT[@]}"})
ENV="ALL,STUDY=$STUDY,REPS=$REPS,S23_TASKS=$S23_TASKS,S23_OUT=$S23_OUT"
JOB=$(sbatch --parsable "${COMMON[@]}" --export "$ENV" --chdir "$P3_BASE" \
  --array "0-$((WORKERS - 1))%${MAX_CONCURRENT:-200}" \
  --cpus-per-task "$CPUS" --mem-per-cpu "$MEM" --time "$WALL" \
  --output "$SCRATCH_BASE/logs/imv-$STUDY-%A_%a.out" "$HPC_DIR/s23_worker.sbatch")
echo "submitted array $JOB"
CJOB=$(sbatch --parsable "${COMMON[@]}" --export "$ENV,ARRAY_JOB=$JOB" --chdir "$P3_BASE" --dependency "afterany:$JOB" \
  --cpus-per-task "$CPUS" --mem-per-cpu "${S23_COLLECT_MEM_PER_CPU:-6G}" --time "${S23_COLLECT_TIME:-02:00:00}" \
  --output "$SCRATCH_BASE/logs/imv-$STUDY-collect-%j.out" "$HPC_DIR/s23_collect.sbatch")
echo "submitted collect and notify job $CJOB (runs after $JOB ends; posts to Slack via \$KANOPKALAB/bin/notify-slack)"
echo "progress: hpc/s23_status.sh $STUDY $REPS"
