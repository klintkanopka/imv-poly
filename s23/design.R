# design.R -- task design of studies S2 and S3 of the final rerun.
# Shared by s23/worker.R, collect.R, plan.R and
# pilot.R. S23_ROOT must be set first.
#
# Cells, replications and seeds are those of Phase 3 (phase3/design.R): S2 is
# Part A (96 cells), S3 is Parts B and B0 (16 cells, one task doing both); the
# seed of replication r in cell c is 1e7 * part + 1e4 * c + r (A = 1, B = 2).
# Task files: $S23_TASKS/<S2|S3>/cCCC_rRRRR.rds (default
# /scratch/$USER/imv-poly/tasks_v3 on Torch, set by hpc/config.sh; locally
# report_v3/data/tasks), never the Phase 3 task folders.

if (!exists("S23_ROOT")) stop("S23_ROOT must be set before sourcing s23/design.R")
P3_ROOT <- S23_ROOT
local({
  old <- Sys.getenv(c("P3_OUT", "P3_TASKS"))
  Sys.unsetenv(c("P3_OUT", "P3_TASKS"))   # phase3/design.R reads them; S2/S3 use their own folders
  source(file.path(S23_ROOT, "phase3", "design.R"), local = FALSE)
  for (v in names(old)) if (nzchar(old[[v]])) do.call(Sys.setenv, as.list(old[v]))
})
source(file.path(S23_ROOT, "R", "imv_pkg.R"))
source(file.path(S23_ROOT, "R", "cv_imv.R"))
source(file.path(S23_ROOT, "R", "sparse_merge.R"))
load_imv_pkg(S23_ROOT)
source(file.path(S23_ROOT, "s23", "reps.R"))

S23_TASKS <- Sys.getenv("S23_TASKS")
if (!nzchar(S23_TASKS)) S23_TASKS <- file.path(S23_ROOT, "report_v3", "data", "tasks")   # locally: under the ignored data/
S23_OUT <- Sys.getenv("S23_OUT")                          # collected results
if (!nzchar(S23_OUT)) S23_OUT <- file.path(S23_ROOT, "report_v3", "data")
S23_NCYCLES <- 2000

#' Task table: one row per (cell, rep), reps 1..R, with seed and file.
s23_tasks <- function(study, R) {
  part <- c(S2 = "A", S3 = "B")[[study]]
  t <- tasks(part, R)                                     # phase3/design.R: same cells and seeds
  t$file <- file.path(S23_TASKS, study, sprintf("c%03d_r%04d.rds", t$cell, t$rep))
  t
}

#' Run one task and write its file atomically; skip a task whose file exists.
#' Errors go to <file>.err and leave the task to be retried.
s23_run_task <- function(study, row) {
  if (isTRUE(file.size(row$file) > 0)) return("skipped")
  dir.create(dirname(row$file), showWarnings = FALSE, recursive = TRUE)
  res <- tryCatch({
    if (study == "S2") s2_rep(as.list(row[c("dgm", "N", "J", "K", "profile")]), row$seed, S23_NCYCLES)
    else s3_rep(as.list(row[c("departure", "N")]), row$seed, partB_targets(), S23_NCYCLES)
  }, error = function(e) e)
  if (inherits(res, "error")) {
    writeLines(c(format(Sys.time()), conditionMessage(res)), paste0(row$file, ".err"))
    return("error")
  }
  res$task <- row
  tmp <- paste0(row$file, ".tmp", Sys.getpid())
  saveRDS(res, tmp)
  file.rename(tmp, row$file)
  if (file.exists(paste0(row$file, ".err"))) file.remove(paste0(row$file, ".err"))
  "done"
}
