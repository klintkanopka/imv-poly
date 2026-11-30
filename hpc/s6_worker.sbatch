#!/bin/bash
# s6_worker.sbatch -- one array element of study S6 (s6/worker.R). Submitted
# by hpc/s6_submit.sh, which sets account, array, CPUs, memory, time, log file
# and working directory, and passes PART and S6_TASKS.
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
echo "host $(hostname), S6 part ${PART}, array task ${SLURM_ARRAY_TASK_ID} of ${SLURM_ARRAY_TASK_COUNT}, ${SLURM_CPUS_PER_TASK} cpus"
hpc/rscript.sh s6/worker.R --part "$PART"
