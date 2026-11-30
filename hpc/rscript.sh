#!/bin/bash
# rscript.sh -- run Rscript in the configured environment (module or
# container) with the project library. All hpc/ scripts call R through this.
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
export R_LIBS_USER="$R_LIBS_DIR"
mkdir -p "$TMPDIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [ "$R_MODE" = "module" ]; then
  # make `module` available in non-interactive batch shells
  if ! command -v module >/dev/null 2>&1; then
    for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do
      [ -f "$f" ] && source "$f" && break
    done
  fi
  module purge
  module load "$R_MODULE"
  exec Rscript "$@"
elif [ "$R_MODE" = "apptainer" ]; then
  [ -f "$SIF" ] || { echo "container $SIF not found: run hpc/setup_env.sh first" >&2; exit 1; }
  export APPTAINERENV_R_LIBS_USER="$R_LIBS_DIR"
  export APPTAINERENV_P3_OUT="${P3_OUT:-}" APPTAINERENV_P3_TASKS="${P3_TASKS:-}" APPTAINERENV_P4_RESULTS="${P4_RESULTS:-}" APPTAINERENV_MIRT_VERSION="$MIRT_VERSION"
  export APPTAINERENV_P4_INDEX_OFFSET="${P4_INDEX_OFFSET:-0}" APPTAINERENV_P5_INDEX_OFFSET="${P5_INDEX_OFFSET:-0}"
  export APPTAINERENV_OMEGA_OUT="${OMEGA_OUT:-}" APPTAINERENV_OMEGA_TEST_STATUS="${OMEGA_TEST_STATUS:-}" APPTAINERENV_OMEGA_MODE="${OMEGA_MODE:-}" APPTAINERENV_OMEGA_NULL="${OMEGA_NULL:-}" APPTAINERENV_OMEGA_INDEX_OFFSET="${OMEGA_INDEX_OFFSET:-}"
  # P3_BASE may be a symlinked path (~/kanopkalab -> lab folder): bind the real
  # directory at both its own path and the symlinked one
  REAL_BASE="$(readlink -f "$P3_BASE")"
  BINDS="$REAL_BASE"; [ "$REAL_BASE" != "$P3_BASE" ] && BINDS="$BINDS,$REAL_BASE:$P3_BASE"
  [ -d "$SCRATCH_BASE" ] && BINDS="$BINDS,$SCRATCH_BASE"
  exec apptainer exec --cleanenv --bind "$BINDS" \
    --env OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1 \
    --env SLURM_ARRAY_TASK_ID="${SLURM_ARRAY_TASK_ID:-}",SLURM_ARRAY_TASK_MIN="${SLURM_ARRAY_TASK_MIN:-}" \
    --env SLURM_ARRAY_TASK_COUNT="${SLURM_ARRAY_TASK_COUNT:-}",SLURM_CPUS_PER_TASK="${SLURM_CPUS_PER_TASK:-}" \
    "$SIF" Rscript "$@"
else
  echo "R_MODE must be apptainer or module (got '$R_MODE')" >&2; exit 1
fi
