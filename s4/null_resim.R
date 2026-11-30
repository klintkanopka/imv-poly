# null_resim.R -- the Index 5 null (Phase 5 Part 2) re-simulated after the
# sparse-category rule (D4, threshold 5) for every sampled item in a table where
# any item merged (an earlier pass covered only the tables with a merged
# sampled item). Same procedure as phase5/run_task.R --kind null, applied to
# the table after D4: refit the full-data GRM (all items), draw n_sims response
# matrices from it at the table's N and missingness (same seeds), fit the GPCM
# and then the NRM from the GPCM solution, and record the reversal-invariant
# Index 5 of every sampled item of the table. Items merged to one category are
# dropped by D4, and items merged to two categories have no Index 5; both are
# listed as not re-simulated.
#
# Usage: Rscript s4/null_resim.R [--cores 7]
# Writes report_v3/index5_null/<table>.rds (one per table, atomically; a table
# with a file is skipped) and report_v3/tables/index5_null_resim.csv: one row per
# sampled item of those tables (merged or not), old and new null share. Sampled
# items in tables without a merged item keep the October simulations.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("P4_ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
source(file.path(P4_ROOT, "phase5", "common.R"))
source(file.path(P4_ROOT, "R", "sparse_merge.R"))
suppressPackageStartupMessages(library(mirt))
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
cores <- as.integer(opt("cores", max(1L, parallel::detectCores() - 1L)))
OUT <- file.path(P4_ROOT, "report_v3", "index5_null"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

samp <- utils::read.csv(file.path(P4_ROOT, "report_v3", "inputs", "null_sample.csv"), stringsAsFactors = FALSE)
tasks <- utils::read.csv(file.path(P4_ROOT, "phase5", "tasks_null.csv"), stringsAsFactors = FALSE)
plans <- lapply(setNames(nm = unique(samp$table)), function(t) {
  st <- readRDS(file.path(P4_DATA, paste0(t, ".rds")))
  apply_sparse_rule(st$X, st$items$K, 5)
})
samp$K_final <- mapply(function(t, i) { r <- plans[[t]]$record; r$K_final[r$item == i] }, samp$table, samp$item)
samp$merged <- mapply(function(t, i) { r <- plans[[t]]$record; r$merged[r$item == i] != "" }, samp$table, samp$item)
samp$table_merged <- vapply(samp$table, function(t) any(plans[[t]]$record$merged != ""), TRUE)
tabs <- unique(samp$table[samp$table_merged])
message(sprintf("%d of %d sampled items merge at threshold 5, in %d tables; %d sampled items in %d tables with any merged item",
                sum(samp$merged), nrow(samp), length(unique(samp$table[samp$merged])), sum(samp$table_merged), length(tabs)))

one_table <- function(table) {
  out <- file.path(OUT, paste0(table, ".rds"))
  if (isTRUE(file.size(out) > 0)) return("skipped")
  t0 <- proc.time()[["elapsed"]]
  X <- plans[[table]]$X; N <- nrow(X); J <- ncol(X)
  targets <- samp$item[samp$table == table & samp$K_final > 2]
  n_sims <- tasks$n_sims[tasks$table == table]
  grm <- fit_mirt(as.data.frame(X), "graded", P4_NCYCLES)
  if (!grm$ok) { writeLines(c(format(Sys.time()), grm$error), paste0(out, ".err")); return("error") }
  obs <- !is.na(X)
  sims <- list()
  for (s in seq_len(n_sims)) {
    set.seed(as.integer((as.numeric(table_seed(table)) + 100003 * s) %% 2147483647))   # as phase5/run_task.R
    th <- stats::rnorm(N)
    Xs <- matrix(NA_integer_, N, J, dimnames = dimnames(X))
    for (j in seq_len(J)) {
      P <- mirt::probtrace(mirt::extract.item(grm$model, j), matrix(th))
      xj <- sample_multinomial(P)
      Xs[obs[, j], j] <- xj[obs[, j]]
    }
    keep <- vapply(seq_len(J), function(j) length(unique(Xs[!is.na(Xs[, j]), j])) >= 2, TRUE)
    Xd <- as.data.frame(Xs[, keep, drop = FALSE])
    ft <- fit_phase4_nrm(Xd)
    sims[[s]] <- do.call(rbind, lapply(targets, function(nm) {
      i5 <- NA_real_
      if (ft$nrm$ok && nm %in% names(Xd)) {
        cf <- mirt::coef(ft$nrm$model, IRTpars = TRUE)[[nm]]
        i5 <- index5_inv(cf[1, grep("^a", colnames(cf))])
      }
      data.frame(sim = s, item = nm, index5 = i5, nrm_ok = ft$nrm$ok,
                 nrm_converged = if (ft$nrm$ok) ft$nrm$converged else NA)
    }))
  }
  res <- list(table = table, targets = targets, n_sims = n_sims, grm_converged = grm$converged,
              sims = do.call(rbind, sims), seconds = proc.time()[["elapsed"]] - t0)
  tmp <- paste0(out, ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, out)
  "done"
}
ord <- tabs[order(-tasks$pred_minutes[match(tabs, tasks$table)])]    # longest first
st <- parallel::mclapply(ord, function(t) tryCatch(one_table(t), error = function(e) conditionMessage(e)),
                         mc.cores = cores, mc.preschedule = FALSE)
print(table(unlist(st)))

old <- utils::read.csv(file.path(P4_ROOT, "report", "data", "phase5", "index5_null_items.csv"), stringsAsFactors = FALSE)
rows <- do.call(rbind, lapply(tabs, function(t) {
  f <- file.path(OUT, paste0(t, ".rds")); if (!file.exists(f)) return(NULL)
  r <- readRDS(f)$sims; if (is.null(r)) return(NULL)   # no target left after D4
  do.call(rbind, lapply(split(r, r$item), function(d) { v <- d$index5[is.finite(d$index5)]
    data.frame(table = t, item = d$item[1], n_sims_new = length(v), null_share_new = mean(v < 0), null_mean_new = mean(v)) }))
}))
s <- samp[samp$table %in% tabs, c("table", "item", "K", "K_final", "merged")]
s <- merge(s, rows, by = c("table", "item"), all.x = TRUE)
s <- merge(s, old[, c("table", "item", "n_sims", "index5_null_share", "index5_null_mean")], by = c("table", "item"), all.x = TRUE)
names(s)[names(s) %in% c("n_sims", "index5_null_share", "index5_null_mean")] <- c("n_sims_old", "null_share_old", "null_mean_old")
s$status <- ifelse(s$K_final < 2, "dropped by D4 (one category)", ifelse(s$K_final == 2, "dichotomous after D4 (no Index 5)",
             ifelse(s$merged, "merged: re-simulated", "not merged (table has a merged item): re-simulated")))
utils::write.csv(s, file.path(P4_ROOT, "report_v3", "tables", "index5_null_resim.csv"), row.names = FALSE)
print(table(s$status))
