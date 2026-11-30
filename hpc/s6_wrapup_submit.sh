#!/bin/bash
# s6_wrapup_submit.sh -- the Torch jobs of the S6 wrap-up, each followed by a
# notify job (afterany, hpc/s6_wrapup_notify.sbatch) that posts to Slack
# through notify-slack by its full path.
#   hpc/s6_wrapup_submit.sh check [--dry-run]    task A: S6 plug-in values of all 4,800 Part A
#                                                replications against the stored S2 task files
#   hpc/s6_wrapup_submit.sh archive [--dry-run]  task D: $S6_TASKS into one verified tarball in
#                                                $P3_BASE/archive_s6_<date>/ (nothing removed)
# Login node, bash only. Slurm logs go to $SCRATCH_BASE/logs, outside the folder
# being archived, so the two jobs can run side by side (both only read $S6_TASKS).
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
WHAT="${1:?check or archive}"; DRY=0; [ "${2:-}" = "--dry-run" ] && DRY=1
[ "$TORCH_ACCOUNT" != "__SET_ME__" ] || { echo "set TORCH_ACCOUNT in hpc/config.sh" >&2; exit 1; }
[ -x "$KANOPKALAB/bin/notify-slack" ] || { echo "set KANOPKALAB in hpc/config.sh (no notify-slack at $KANOPKALAB/bin)" >&2; exit 1; }
S6_TASKS="${S6_TASKS:-$SCRATCH_BASE/tasks_s6}"
LOG="$SCRATCH_BASE/logs"
cd "$P3_BASE"
PARTITION_OPT=(); [ -n "$TORCH_PARTITION" ] && PARTITION_OPT=(--partition "$TORCH_PARTITION")
COMMON=(--account "$TORCH_ACCOUNT" ${PARTITION_OPT[@]+"${PARTITION_OPT[@]}"} --chdir "$P3_BASE")
count() { { find "$1" "${@:2}" 2>/dev/null || true; } | wc -l | tr -d ' '; }

case "$WHAT" in
  check)
    echo "== sources"
    echo "S6 Part A task files: $(count "$S6_TASKS/A" -name 'c*_r*.rds' -size +0) of 4800 expected ($S6_TASKS/A)"
    echo "S2 task files:        $(count "$SCRATCH_BASE/tasks_v3/S2" -name 'c*_r*.rds' -size +0) ($SCRATCH_BASE/tasks_v3/S2; all 96 cells)"
    echo "job: s6/check_partA.R on 8 cpus (2G each), limit 1 hour; writes report_v3/tables/s6_partA_s2check*.csv; log in $LOG"
    [ $DRY -eq 1 ] && { echo "dry run: nothing submitted"; exit 0; }
    mkdir -p "$LOG"
    J=$(sbatch --parsable "${COMMON[@]}" --export "ALL,S6_TASKS=$S6_TASKS" --cpus-per-task 8 --mem-per-cpu 2G --time 01:00:00 \
        --job-name imv-s6-check --output "$LOG/imv-s6-check-%j.out" "$HPC_DIR/s6_check.sbatch")
    EXP=(--export "ALL,MODE=check,S6_JOB=$J,S6_TASKS=$S6_TASKS") ;;
  archive)
    DEST="$P3_BASE/archive_s6_$(date +%Y%m%d)"
    [ -d "$S6_TASKS" ] || { echo "$S6_TASKS not found" >&2; exit 1; }
    [ -e "$DEST" ] && { echo "$DEST already exists; choose another day or move it first" >&2; exit 1; }
    echo "== source (scratch): $S6_TASKS"
    for d in A B C logs; do echo "  $d: $(count "$S6_TASKS/$d" -type f) files"; done
    echo "  total: $(count "$S6_TASKS" -type f) files, $(du -sh "$S6_TASKS" | cut -f1)"
    echo "== lab folder quota (the archive adds 4 files)"
    myquota 2>/dev/null || echo "(myquota not available)"
    echo "== destination: $DEST"
    [ $DRY -eq 1 ] && { echo "dry run: nothing submitted"; exit 0; }
    mkdir -p "$DEST" "$LOG"
    J=$(sbatch --parsable "${COMMON[@]}" --export "ALL,DEST=$DEST,S6_TASKS=$S6_TASKS" --cpus-per-task 1 --mem 4G --time 04:00:00 \
        --job-name imv-s6-archive --output "$LOG/imv-s6-archive-%j.out" "$HPC_DIR/s6_archive.sbatch")
    EXP=(--export "ALL,MODE=archive,S6_JOB=$J,DEST=$DEST,S6_TASKS=$S6_TASKS") ;;
  *) echo "usage: hpc/s6_wrapup_submit.sh check|archive [--dry-run]" >&2; exit 1 ;;
esac
echo "submitted $WHAT job $J"
N=$(sbatch --parsable "${COMMON[@]}" --dependency "afterany:$J" "${EXP[@]}" --cpus-per-task 1 --mem 1G --time 00:10:00 \
    --job-name "imv-s6-$WHAT-notify" --output "$LOG/imv-s6-$WHAT-notify-%j.out" "$HPC_DIR/s6_wrapup_notify.sbatch")
echo "submitted notify job $N (after $J ends; posts to Slack via \$KANOPKALAB/bin/notify-slack)"
echo "$(date '+%F %T')	$WHAT	$J	$N" >> "$LOG/s6_wrapup_submissions.tsv"   # not in $S6_TASKS, which is being archived
