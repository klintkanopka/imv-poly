#!/bin/bash
# s23_worker.sbatch -- one array element of study S2 or S3. Submitted by
# hpc/s23_submit.sh, which sets account, array, CPUs, memory, time, log file
# and working directory, and passes STUDY, REPS, S23_TASKS and S23_OUT.
#SBATCH --job-name=imv-s23
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
echo "host $(hostname), array task ${SLURM_ARRAY_TASK_ID} of ${SLURM_ARRAY_TASK_COUNT}, ${SLURM_CPUS_PER_TASK} cpus, ${STUDY}, reps ${REPS}"
hpc/rscript.sh s23/worker.R --study "$STUDY" --reps "$REPS"
