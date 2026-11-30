#!/bin/bash
# s6_check.sbatch -- S6 wrap-up, task A: the S6 plug-in values of all 4,800
# Part A replications against the stored S2 task files (s6/check_partA.R).
# Submitted by hpc/s6_wrapup_submit.sh check; hpc/s6_wrapup_notify.sbatch runs
# afterany and posts the outcome to Slack.
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
source hpc/config.sh
touch "$SCRATCH_BASE/logs/s6_check_started_$SLURM_JOB_ID"   # the notify job checks that the summary is newer
echo "host $(hostname), S6 Part A check against S2, ${SLURM_CPUS_PER_TASK} cpus"
hpc/rscript.sh s6/check_partA.R --cores "$SLURM_CPUS_PER_TASK"
