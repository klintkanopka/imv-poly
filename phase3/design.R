# design.R -- Phase 3 task design shared by the worker, status and collect
# scripts. Defines the Part A and Part B cells, the task list, seeds and
# output paths. Every (part, cell, replication) is one task with its own
# seed, so results do not depend on how tasks are scheduled.

P3_ROOT <- get0("P3_ROOT", ifnotfound = NULL)
if (is.null(P3_ROOT)) stop("P3_ROOT must be set before sourcing design.R")
for (f in c("imv_core.R", "imv_poly.R", "simulators.R", "information.R", "irw_pipeline.R", "multi_item.R")) {
  source(file.path(P3_ROOT, "R", f))
}

P3_OUT <- Sys.getenv("P3_OUT")
if (!nzchar(P3_OUT)) P3_OUT <- file.path(P3_ROOT, "report", "data")   # unset or empty
P3_TASKS <- Sys.getenv("P3_TASKS")                                     # per-task files (scratch on Torch)
if (!nzchar(P3_TASKS)) P3_TASKS <- P3_OUT
P3_NCYCLES <- 2000

cells_A <- function() {
  g <- expand.grid(profile = c("symmetric", "skewed"), K = c(3, 5, 7), J = c(10, 25),
                   N = c(250, 500, 1000, 2500), dgm = c("grm", "gpcm"), stringsAsFactors = FALSE)
  g <- g[, c("dgm", "N", "J", "K", "profile")]
  g$cell <- seq_len(nrow(g))
  # the one cell that also runs the four-fold response-level scheme
  g$fourfold <- g$dgm == "grm" & g$N == 1000 & g$J == 25 & g$K == 5 & g$profile == "symmetric"
  g
}

cells_B <- function() {
  g <- expand.grid(departure = c("D0", "D1", "D2", "D3"), N = c(250, 500, 1000, 2500), stringsAsFactors = FALSE)
  g$cell <- seq_len(nrow(g))
  g
}

#' Task table for a part: one row per (cell, rep), reps 1..R. Seeds are
#' 1e7 * part + 1e4 * cell + rep (part A = 1, B = 2), so a task's seed and
#' file name do not change with R: a pilot's replications are the first
#' replications of the full run.
tasks <- function(part, R) {
  # part B0 (Phase 4 Part 0) re-runs the Part B replications with the same
  # cells and seeds and bootstraps their boundary IMVs
  cl <- if (part == "A") cells_A() else cells_B()
  t <- merge(cl, data.frame(rep = seq_len(R)), by = NULL)
  t <- t[order(t$cell, t$rep), ]
  t$seed <- (if (part == "A") 1e7 else 2e7) + 1e4 * t$cell + t$rep   # B0 shares B's seeds
  t$file <- file.path(P3_TASKS, paste0("part", part), sprintf("c%03d_r%04d.rds", t$cell, t$rep))
  rownames(t) <- NULL
  t
}

#' Fixed Part B target items (D2, D3), built once and cached. The information
#' target is the mean expected information of clean items drawn from the
#' Part B generator (K = 5, symmetric), estimated from 4,000 draws.
partB_targets <- function() {
  f <- file.path(P3_ROOT, "report_v3", "inputs", "partB_targets.rds")   # copied unchanged from report/data
  if (file.exists(f)) return(readRDS(f))
  set.seed(20250)
  clean <- draw_grm_test(4000, 5, 0)
  info <- vapply(clean, function(it) item_moments("grm", it)$info, 0)
  tg <- partB_target_items(mean(info))
  tg$clean_info_mean <- mean(info)
  tg$clean_info_sd <- stats::sd(info)
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(f, ".tmp", Sys.getpid())
  saveRDS(tg, tmp); file.rename(tmp, f)
  tg
}

#' Run one task and write its file atomically (temporary file, then rename),
#' so a killed job never leaves a partial result. Errors are written to
#' <file>.err (text) and the task stays incomplete, so a rerun retries it.
run_task <- function(part, row) {
  if (isTRUE(file.size(row$file) > 0)) return("skipped")   # an empty file (interrupted write) is redone
  dir.create(dirname(row$file), showWarnings = FALSE, recursive = TRUE)
  res <- tryCatch({
    if (part == "A") {
      partA_rep(as.list(row[c("dgm", "N", "J", "K", "profile")]), row$seed, fourfold = row$fourfold,
                ncycles = P3_NCYCLES)
    } else if (part == "B") {
      partB_rep(as.list(row[c("departure", "N")]), row$seed, partB_targets(), ncycles = P3_NCYCLES)
    } else {
      r <- partB_rep(as.list(row[c("departure", "N")]), row$seed, partB_targets(), ncycles = P3_NCYCLES,
                     return_predictions = TRUE)
      set.seed(row$seed + 5e6)
      bb <- partB_boundary_bootstrap(r$predictions)
      list(cell = r$cell, seed = r$seed, items = r$items, boot = bb, timing = r$timing)
    }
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
