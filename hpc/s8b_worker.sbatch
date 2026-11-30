#!/bin/bash
# s8b_worker.sbatch -- one array element of S8 Stage 2b (s8/truth_worker.R): the
# 200 replications of one cell, then the cell's respondent-level file.
# Submitted by hpc/s8b_submit.sh, which sets account, array, CPUs, memory, time,
# log file and working directory, and passes S8B_TASKS.
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
echo "host $(hostname), S8 Stage 2b, array task ${SLURM_ARRAY_TASK_ID}, ${SLURM_CPUS_PER_TASK} cpus"
hpc/rscript.sh s8/truth_worker.R --element "$SLURM_ARRAY_TASK_ID" --cores "$SLURM_CPUS_PER_TASK"
