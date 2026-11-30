#!/bin/bash
# s4_submit.sh -- submit study S4 of the final rerun (the IRW tables through
# s4/run_table.R): one Slurm array per tier of phase4/manifest.csv, then a
# collect job (afterany on every array) that posts to Slack, with peak memory by
# tier from sacct (hpc/s4_collect.sbatch; notify-slack by its full path).
#
#   hpc/s4_submit.sh --dry-run            what would be submitted
#   hpc/s4_submit.sh                      first pass: every table without a result
#   hpc/s4_submit.sh --resubmit TIMEOUT --time-minutes 720
#                                         second pass: only tables whose last run
#                                         timed out (from sacct), 12 hours each
#   hpc/s4_submit.sh --resubmit OUT_OF_MEMORY --mem-factor 4
#                                         tables that ran out of memory, with
#                                         4 x the October tier memory
# Login node, bash only. A table's result is one file, $S4_RESULTS/<table>.rds;
# a table without one is rerun from the start (no resume within a table).
# Every submission is appended to $S4_RESULTS/submissions.tsv (job, tier,
# index offset, pass), which --resubmit reads.
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
DRY=0; RESUB=""; TMIN=""; MEMF=2
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run) DRY=1 ;;
    --resubmit) RESUB="$2"; shift ;;
    --time-minutes) TMIN="$2"; shift ;;
    --mem-factor) MEMF="$2"; shift ;;
    *) echo "unknown option $1" >&2; exit 1 ;;
  esac
  shift
done
[ "$TORCH_ACCOUNT" != "__SET_ME__" ] || { echo "set TORCH_ACCOUNT in hpc/config.sh" >&2; exit 1; }
[ -x "$KANOPKALAB/bin/notify-slack" ] || { echo "set KANOPKALAB in hpc/config.sh (no notify-slack at $KANOPKALAB/bin)" >&2; exit 1; }
S4_RESULTS="${S4_RESULTS:-$SCRATCH_BASE/s4_v3}"
S4_OUT="${S4_OUT:-$P3_BASE/report_v3/data}"
LOG="$SCRATCH_BASE/logs"
SUBS="$S4_RESULTS/submissions.tsv"
cd "$P3_BASE"

# time limits per tier (stage 2 pilot, approved 13 November); memory = factor x October
tier_minutes() { case "$1" in small) echo 30 ;; medium) echo 150 ;; large) echo 240 ;; *) echo 240 ;; esac; }
MAN="phase4/manifest.csv"
read -r -a COLS <<< "$(head -1 "$MAN" | tr -d '"' | tr ',' ' ')"
col() { for i in "${!COLS[@]}"; do [ "${COLS[$i]}" = "$1" ] && echo $((i + 1)); done; true; }
CT=$(col table); CI=$(col include); CR=$(col tier); CX=$(col task_index); CG=$(col tier_mem_mb)
ROWS=$(tail -n +2 "$MAN" | tr -d '"' | awk -F, -v t="$CT" -v i="$CI" -v r="$CR" -v x="$CX" -v g="$CG" '$i == "TRUE" {print $r, $x, $t, $g}')
echo "manifest: $(echo "$ROWS" | wc -l | tr -d ' ') included tables"

# the tables to run: "tier index table"
if [ -z "$RESUB" ]; then
  TODO=$(echo "$ROWS" | while read -r tier idx tab mem; do [ -s "$S4_RESULTS/$tab.rds" ] || echo "$tier $idx $tab"; done)
  PASS="first"
else
  [ -f "$SUBS" ] || { echo "no $SUBS: nothing was submitted yet" >&2; exit 1; }
  # array tasks whose last state is $RESUB, mapped back to (tier, task_index)
  TODO=$(while read -r job tier off pass; do
      sacct -j "$job" -X -n -P -o JobID,State 2>/dev/null | awk -F'|' -v S="$RESUB" '$1 ~ /_[0-9]+$/ && $2 ~ S {sub(/.*_/, "", $1); print $1}' |
        while read -r k; do echo "$tier $((k + off))"; done
    done < "$SUBS" | sort -u | while read -r tier idx; do
      tab=$(echo "$ROWS" | awk -v T="$tier" -v X="$idx" '$1 == T && $2 == X {print $3}')
      if [ -n "$tab" ] && [ ! -s "$S4_RESULTS/$tab.rds" ]; then echo "$tier $idx $tab"; fi   # an if: a false && list would end the script (set -e)
    done)
  PASS="resubmit-$RESUB"
fi
NTODO=$(echo "$TODO" | grep -c . || true)
echo "$PASS pass: $NTODO tables to run; results to $S4_RESULTS; collected tables to $S4_OUT; logs to $LOG"
[ "$NTODO" -gt 0 ] || { echo "nothing to submit"; exit 0; }
for tier in $(echo "$TODO" | awk '{print $1}' | sort -u); do
  n=$(echo "$TODO" | awk -v T="$tier" '$1 == T' | wc -l | tr -d ' ')
  mem=$(echo "$ROWS" | awk -v T="$tier" '$1 == T && !d {print $4; d = 1}')
  echo "  tier $tier: $n tables, ${TMIN:-$(tier_minutes "$tier")} min, $((mem * MEMF)) MB each (${MEMF} x October $mem MB)"
done
[ $DRY -eq 1 ] && { echo "dry run: nothing submitted"; exit 0; }

mkdir -p "$S4_RESULTS" "$LOG" "$S4_OUT"
PARTITION_OPT=(); [ -n "$TORCH_PARTITION" ] && PARTITION_OPT=(--partition "$TORCH_PARTITION")
COMMON=(--account "$TORCH_ACCOUNT" ${PARTITION_OPT[@]+"${PARTITION_OPT[@]}"} --chdir "$P3_BASE")
JOBS=()
for tier in $(echo "$TODO" | awk '{print $1}' | sort -u); do
  MIN="${TMIN:-$(tier_minutes "$tier")}"
  MEM=$(( $(echo "$ROWS" | awk -v T="$tier" '$1 == T && !d {print $4; d = 1}') * MEMF ))
  IDX=$(echo "$TODO" | awk -v T="$tier" '$1 == T {print $2}')
  # Slurm caps array indices (MaxArraySize): chunks of at most 1,000 indices,
  # S4_INDEX_OFFSET restores the manifest's task_index inside the job
  for CH in $(echo "$IDX" | awk '{print int(($1 - 1) / 1000)}' | sort -un); do
    OFF=$((CH * 1000))
    CIDX=$(echo "$IDX" | awk -v c="$CH" -v o="$OFF" 'int(($1 - 1) / 1000) == c {print $1 - o}' | sort -n | paste -sd, -)
    J=$(sbatch --parsable "${COMMON[@]}" --export "ALL,TIER=$tier,S4_INDEX_OFFSET=$OFF,S4_RESULTS=$S4_RESULTS" \
        --array "${CIDX}%${MAX_CONCURRENT:-200}" --cpus-per-task 1 --mem "${MEM}M" \
        --time "$(printf '%d:%02d:00' $((MIN / 60)) $((MIN % 60)))" \
        --job-name "imv-s4-$tier" --output "$LOG/imv-s4-$tier-%A_%a.out" "$HPC_DIR/s4_worker.sbatch")
    printf '%s\t%s\t%s\t%s\n' "$J" "$tier" "$OFF" "$PASS" >> "$SUBS"
    echo "tier $tier: submitted array $J ($(echo "$CIDX" | tr ',' '\n' | wc -l | tr -d ' ') tables, offset $OFF)"
    JOBS+=("$J:$tier")
  done
done
CJ=$(sbatch --parsable "${COMMON[@]}" --dependency "afterany:$(printf '%s\n' "${JOBS[@]}" | cut -d: -f1 | paste -sd: -)" \
    --export "ALL,S4_JOBS=$(IFS=+; echo "${JOBS[*]}"),S4_PASS=$PASS,S4_RESULTS=$S4_RESULTS,S4_OUT=$S4_OUT" \
    --cpus-per-task 4 --mem 32G --time 02:00:00 --output "$LOG/imv-s4-collect-%j.out" "$HPC_DIR/s4_collect.sbatch")
echo "submitted collect and notify job $CJ (after every array above; posts to Slack via \$KANOPKALAB/bin/notify-slack)"
echo "progress: hpc/s4_status.sh"
