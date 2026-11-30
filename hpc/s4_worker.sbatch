#!/bin/bash
# s4_worker.sbatch -- one IRW table of study S4 (s4/run_table.R). Submitted by
# hpc/s4_submit.sh with one array per tier; the array index plus
# S4_INDEX_OFFSET is the table's task_index in phase4/manifest.csv. One CPU per
# table; time and memory come from the tier.
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
echo "host $(hostname), tier ${TIER}, task ${SLURM_ARRAY_TASK_ID} + offset ${S4_INDEX_OFFSET:-0}"
hpc/rscript.sh s4/run_table.R --tier "$TIER" --out "$S4_RESULTS"
