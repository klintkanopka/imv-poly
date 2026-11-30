# common.R -- shared definitions of study S6 (plug-in against marginal
# predictions of the cross-validated IMV): sources, settings, task tables and
# the task runner. Sourced by s6/worker.R, gates.R and collect.R; S6_ROOT must
# be set first.
#
# Task files: $S6_TASKS/<A|B|C>/... (on Torch /scratch/$USER/imv-poly/tasks_s6,
# set by hpc/s6_submit.sh; locally report_v3/data/tasks_s6), one file per
# task, written atomically, skipped when it exists. The Part C sample is
# report_v3/tables/s6_irw_sample.csv, drawn by s6/gates.R.

if (!exists("S6_ROOT")) stop("S6_ROOT must be set before sourcing s6/common.R")
S23_ROOT <- S6_ROOT
source(file.path(S6_ROOT, "s23", "design.R"))   # S2 cells and seeds, D4 merge, imv, cv_imv helpers
P4_ROOT <- S6_ROOT
source(file.path(S6_ROOT, "phase4", "common.R"))   # table_seed, P4_DATA
source(file.path(S6_ROOT, "s6", "cv_imv_s6.R"))
source(file.path(S6_ROOT, "s6", "parts.R"))
suppressPackageStartupMessages(library(mirt))

S6_THRESHOLD <- 5       # D4, as S2 to S4
S6_NCYCLES <- 2000
S6_REPS_A <- 200
S6_REPS_B <- 20
S6_B_SEED <- 6e7        # Part B: seed of replication r = S6_B_SEED + r; folds at seed + 1e6
S6_C_SEED <- 606        # Part C sample
S6_C_PER_STRATUM <- 12
S6_TASKS <- Sys.getenv("S6_TASKS")
if (!nzchar(S6_TASKS)) S6_TASKS <- file.path(S6_ROOT, "report_v3", "data", "tasks_s6")
S6_SAMPLE <- file.path(S6_ROOT, "report_v3", "tables", "s6_irw_sample.csv")

#' The 24 Part A cells of the S2 grid (phase3/design.R cells_A, same cell
#' numbers and so the same seeds): GRM and GPCM data, N = 500 and 2,500, J =
#' 10 and 25, profiles K = 3 symmetric, K = 5 symmetric, K = 7 skewed.
s6_cells_A <- function() {
  g <- cells_A()
  g[g$N %in% c(500, 2500) & ((g$K %in% c(3, 5) & g$profile == "symmetric") | (g$K == 7 & g$profile == "skewed")), ]
}

#' Task table of a part: one row per task with its output file.
s6_tasks <- function(part) {
  if (part == "A") {
    t <- tasks("A", S6_REPS_A)
    t <- t[t$cell %in% s6_cells_A()$cell, ]
    t$file <- file.path(S6_TASKS, "A", sprintf("c%03d_r%04d.rds", t$cell, t$rep))
  } else if (part == "B") {
    t <- data.frame(rep = seq_len(S6_REPS_B), seed = S6_B_SEED + seq_len(S6_REPS_B))
    t$file <- file.path(S6_TASKS, "B", sprintf("r%04d.rds", t$rep))
  } else if (part == "C") {
    if (!file.exists(S6_SAMPLE)) stop("no Part C sample (", S6_SAMPLE, "): run s6/gates.R first")
    t <- utils::read.csv(S6_SAMPLE, stringsAsFactors = FALSE)
    t$file <- file.path(S6_TASKS, "C", paste0(t$table, ".rds"))
  } else stop("part must be A, B or C")
  rownames(t) <- NULL
  t
}

#' Run one task and write its file atomically; skip a task whose file exists.
#' Errors go to <file>.err and leave the task to be retried.
s6_run_task <- function(part, row) {
  if (isTRUE(file.size(row$file) > 0)) return("skipped")
  dir.create(dirname(row$file), showWarnings = FALSE, recursive = TRUE)
  res <- tryCatch(switch(part,
    A = s6_partA_rep(as.list(row[c("dgm", "N", "J", "K", "profile")]), row$seed, S6_NCYCLES),
    B = s6_partB_rep(row$seed),
    C = s6_partC_table(row$table)), error = function(e) e)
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
