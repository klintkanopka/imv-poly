# check_partA.R -- S6 wrap-up, task A: gate M2 for every Part A replication.
# The plug-in values of each S6 task file ($S6_TASKS/A/c<cell>_r<rep>.rds) are
# compared with the stored S2 task file of the same cell and replication
# ($SCRATCH_BASE/tasks_v3/S2/c<cell>_r<rep>.rds), as in s6/gates.R:
#   estimates   package default and pooled, every comparison, both indices
#               (c and t), both scopes (all items, polytomous items);
#   fold_items  every fold, item, comparison and index (values and n).
# Runs on Torch through hpc/s6_check.sbatch (hpc/s6_wrapup_submit.sh check).
#
# Usage: Rscript s6/check_partA.R [--cores 8] [--tol 1e-10]
# Writes report_v3/tables/s6_partA_s2check.csv (one row per replication: rows
# compared, rows present on one side only, largest absolute difference, and
# whether the replication is above the tolerance) and
# report_v3/tables/s6_partA_s2check_summary.csv (one row: replications checked,
# missing files, largest differences, replications above the tolerance).
# Exits 1 when a file is missing or any replication is above the tolerance.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
cores <- as.integer(opt("cores", Sys.getenv("SLURM_CPUS_PER_TASK", "2")))
tol <- as.numeric(opt("tol", "1e-10"))
root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), ".."))
TB <- file.path(root, "report_v3", "tables")
SB <- Sys.getenv("SCRATCH_BASE")
S6_TASKS <- Sys.getenv("S6_TASKS", file.path(SB, "tasks_s6"))
S2_DIR <- file.path(SB, "tasks_v3", "S2")
if (!nzchar(SB)) stop("SCRATCH_BASE is not set (hpc/config.sh)")

files <- sort(list.files(file.path(S6_TASKS, "A"), pattern = "^c[0-9]{3}_r[0-9]{4}\\.rds$"))
message(length(files), " S6 Part A task files in ", file.path(S6_TASKS, "A"), "; S2 task files from ", S2_DIR)

# largest |difference| over rows matched on `by`; rows on one side only are counted
cmp <- function(a, b, by, cols) {
  m <- merge(a, b, by = by, suffixes = c(".s6", ".s2"), all = TRUE)
  d <- unlist(lapply(cols, function(cl) {
    x <- as.numeric(m[[paste0(cl, ".s6")]]); y <- as.numeric(m[[paste0(cl, ".s2")]])
    ok <- is.finite(x) & is.finite(y)
    c(abs(x[ok] - y[ok]), if (any(is.finite(x) != is.finite(y))) Inf)   # NA on one side only counts as a mismatch
  }))
  c(n = nrow(m), only_one = sum(is.na(m[[paste0(cols[1], ".s6")]]) != is.na(m[[paste0(cols[1], ".s2")]])),
    max = if (length(d)) max(d) else NA_real_)
}

check <- function(f) {
  s2f <- file.path(S2_DIR, f)
  if (!file.exists(s2f)) return(data.frame(file = f, s2_file = FALSE, est_n = NA, est_only_one = NA, est_max = NA,
                                           fold_n = NA, fold_only_one = NA, fold_max = NA))
  s6 <- readRDS(file.path(S6_TASKS, "A", f)); s2 <- readRDS(s2f)
  k <- c("comparison", "index", "scope", "estimator")
  pe <- s6$estimates[s6$estimates$prediction == "plugin", c(k, "value")]
  se <- s2$estimates[s2$estimates$estimator %in% c("default", "pooled"), c(k, "value")]
  e <- cmp(pe, se, k, "value")
  kf <- c("fold", "item", "comparison", "type")
  pf <- s6$fold_items[s6$fold_items$prediction == "plugin", c(kf, "n", "value")]
  fi <- cmp(pf, s2$fold_items[, c(kf, "n", "value")], kf, c("value", "n"))
  data.frame(file = f, s2_file = TRUE, est_n = e[["n"]], est_only_one = e[["only_one"]], est_max = e[["max"]],
             fold_n = fi[["n"]], fold_only_one = fi[["only_one"]], fold_max = fi[["max"]])
}

res <- parallel::mclapply(files, function(f) tryCatch(check(f), error = function(e)
  data.frame(file = f, s2_file = NA, est_n = NA, est_only_one = NA, est_max = NA, fold_n = NA, fold_only_one = NA, fold_max = NA,
             error = conditionMessage(e))), mc.cores = cores)
res <- do.call(rbind, lapply(res, function(r) { if (is.null(r$error)) r$error <- NA_character_; r }))
res$cell <- as.integer(substr(res$file, 2, 4)); res$rep <- as.integer(substr(res$file, 7, 10))
res$above_tol <- !(res$s2_file %in% TRUE) | !is.na(res$error) | res$est_only_one > 0 | res$fold_only_one > 0 |
  !(res$est_max <= tol) | !(res$fold_max <= tol)
res <- res[, c("cell", "rep", "file", "s2_file", "est_n", "est_only_one", "est_max", "fold_n", "fold_only_one", "fold_max", "above_tol", "error")]
dir.create(TB, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(res, file.path(TB, "s6_partA_s2check.csv"), row.names = FALSE)

fin <- function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
sm <- data.frame(expected = 4800, s6_files = length(files), s2_missing = sum(!(res$s2_file %in% TRUE)), errors = sum(!is.na(res$error)),
                 estimate_rows = sum(res$est_n, na.rm = TRUE), fold_item_rows = sum(res$fold_n, na.rm = TRUE),
                 rows_one_side_only = sum(res$est_only_one + res$fold_only_one, na.rm = TRUE),
                 max_abs_diff_estimates = fin(res$est_max), max_abs_diff_fold_items = fin(res$fold_max),
                 tolerance = tol, reps_above_tol = sum(res$above_tol))
utils::write.csv(sm, file.path(TB, "s6_partA_s2check_summary.csv"), row.names = FALSE)
print(sm, row.names = FALSE)
if (any(res$above_tol)) print(utils::head(res[res$above_tol, ], 20), row.names = FALSE)
message("wrote report_v3/tables/s6_partA_s2check.csv and s6_partA_s2check_summary.csv")
if (length(files) != 4800 || any(res$above_tol)) quit(status = 1)
