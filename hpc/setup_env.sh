#!/bin/bash
# setup_env.sh -- one-time environment setup on Torch. Run from the
# repository copy on the cluster, inside an interactive allocation (Torch's R
# module needs node-local temp space that login nodes lack):
#   srun --account=<your Slurm account> --cpus-per-task=8 --mem=16G --time=01:00:00 --pty /bin/bash
#   bash hpc/setup_env.sh
# Installs mirt (pinned) into $R_LIBS_DIR, then runs one small Part A task as a
# smoke test. Set ALLOW_LOGIN=1 to try it on a login node anyway.
set -euo pipefail
HPC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HPC_DIR/config.sh"
if [ "$R_MODE" = "module" ] && [ -z "${SLURM_JOB_ID:-}" ] && [ "${ALLOW_LOGIN:-0}" != "1" ]; then
  cat <<MSG
setup_env.sh should run inside a Slurm allocation: the $R_MODULE module is a
container wrapper that needs node-local temp space that login nodes do not have.
Start an interactive session and re-run:

  srun --account=$TORCH_ACCOUNT --cpus-per-task=8 --mem=16G --time=01:00:00 --pty /bin/bash
  cd $P3_BASE && bash hpc/setup_env.sh

(or ALLOW_LOGIN=1 bash hpc/setup_env.sh to try on the login node)
MSG
  exit 1
fi
cd "$P3_BASE"
mkdir -p "$P3_BASE/env" "$R_LIBS_DIR" "$P3_BASE/logs" "$TMPDIR"

if [ "$R_MODE" = "apptainer" ] && [ ! -f "$SIF" ]; then
  echo "pulling $R_IMAGE -> $SIF"
  export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-$P3_BASE/env/apptainer-cache}"
  apptainer pull "$SIF" "$R_IMAGE"
fi

echo "installing packages into $R_LIBS_DIR"
MIRT_VERSION="$MIRT_VERSION" "$HPC_DIR/rscript.sh" "$HPC_DIR/install_packages.R"

echo "checking that R can see the project directory and the library"
"$HPC_DIR/rscript.sh" -e 'p <- Sys.getenv("P3_BASE", getwd()); stopifnot(file.exists(file.path(getwd(), "R", "multi_item.R"))); cat("R sees", getwd(), "; libraries:", paste(.libPaths(), collapse = " : "), "\n")' \
  || { echo "R cannot see $P3_BASE: the module container may not mount /projects; see hpc/README.md" >&2; exit 1; }

echo "smoke test: one Part A task (smallest cell) into a temporary directory"
SMOKE="$P3_BASE/env/smoke"; rm -rf "$SMOKE"; mkdir -p "$SMOKE"
P3_OUT="$SMOKE" "$HPC_DIR/rscript.sh" -e '
  P3_ROOT <- getwd(); source("phase3/design.R"); suppressMessages(library(mirt))
  t <- tasks("A", 1)[1, ]; t0 <- proc.time()[[3]]
  print(run_task("A", t)); cat(sprintf("smoke task: %.1f s\n", proc.time()[[3]] - t0))
  r <- readRDS(t$file); print(r$fits[, c("model", "converged", "seconds")])'
echo "environment ready"
