#!/bin/bash
# s6_gates.sbatch -- study S6 validation gates M1-M3 and the Part C sample
# (s6/gates.R). Submitted by hpc/s6_submit.sh gates; hpc/s6_gates_notify.sbatch
# runs afterany and posts the outcome to Slack.
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
touch "$S6_TASKS/logs/gates_started_$SLURM_JOB_ID"   # the notify job checks that the gate table is newer
echo "host $(hostname), S6 gates, ${SLURM_CPUS_PER_TASK} cpus"
hpc/rscript.sh s6/gates.R --cores "$SLURM_CPUS_PER_TASK"
