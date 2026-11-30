# g1b_merged_mixed.R -- gate G1 repeated on the IRW tables G1 left out (stage 2,
# task E): tables with categories merged by the sparse-category rule (D4) and
# tables that mix dichotomous and polytomous items. Same check as
# gates/g1_cv_imv.R: cv_imv() against imv(m0, m1, type, seed, whole.matrix =
# FALSE) for the six comparisons and both indices, fold values and their
# mean, SD and interval, to 1e-8. Both functions see the table after D4. For
# mixed tables the all-item value is the one imv() returns; the polytomous-only
# value (D5) is reported beside it.
#
# Tables: the 4 smallest included tables (by observed responses) with at least
# one item merged at threshold 5 and every item polytomous after merging, and
# the 4 smallest with both dichotomous and polytomous items after merging
# (report_v3/s4_pilot/d4_items.csv, from s4/d4_counts.R).
#
# Usage: Rscript gates/g1b_merged_mixed.R    (writes report_v3/gates/g1b_*.csv)

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("ROOT", normalizePath(file.path(here, "..")), envir = globalenv())
})
setwd(ROOT)
for (f in c("imv_pkg.R", "cv_imv.R", "sparse_merge.R")) source(file.path(ROOT, "R", f))
load_imv_pkg(ROOT)
suppressPackageStartupMessages(library(mirt))
OUT <- file.path(ROOT, "report_v3", "gates")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
N_CORES <- max(1L, parallel::detectCores() - 1L)
TOL <- 1e-8
table_seed <- function(name) {
  h <- 0
  for (code in utf8ToInt(name)) h <- (h * 131 + code) %% 2147483629
  as.integer(h)
}

man <- utils::read.csv(file.path(ROOT, "phase4", "manifest.csv"), stringsAsFactors = FALSE)
d4 <- utils::read.csv(file.path(ROOT, "report_v3", "s4_pilot", "d4_items.csv"), stringsAsFactors = FALSE)
d4 <- d4[d4$threshold == 5 & !d4$dropped, ]
per <- aggregate(cbind(merged = merged != "", dich = K_final == 2, poly = K_final > 2) ~ table, d4, sum)
per <- merge(per, man[, c("table", "n_obs", "N", "J")], by = "table")
per <- per[order(per$n_obs, per$table), ]
pick_merged <- head(per$table[per$merged > 0 & per$dich == 0], 4)
pick_mixed <- head(per$table[per$dich > 0 & per$poly > 0 & !per$table %in% pick_merged], 4)
datasets <- lapply(c(pick_merged, pick_mixed), function(tb) {
  st <- readRDS(file.path(ROOT, "data", "irw", paste0(tb, ".rds")))
  sr <- apply_sparse_rule(st$X, st$items$K, 5)
  list(name = tb, kind = if (tb %in% pick_merged) "merged" else "mixed", seed = table_seed(tb), X = sr$X,
       n_merged = sum(sr$record$merged != ""), K = sr$record$K_final[!sr$record$dropped])
})
ds_tab <- do.call(rbind, lapply(datasets, function(d) data.frame(
  dataset = d$name, kind = d$kind, seed = d$seed, N = nrow(d$X), J = ncol(d$X), J_dich = sum(d$K == 2),
  items_merged = d$n_merged, K = paste(sort(unique(d$K)), collapse = ","),
  min_category_count = min(apply(d$X, 2, function(v) min(table(v)))), response_rate = mean(!is.na(d$X)))))
utils::write.csv(ds_tab, file.path(OUT, "g1b_datasets.csv"), row.names = FALSE)
print(ds_tab)

one_dataset <- function(d) {
  dat <- as.data.frame(d$X)
  cv <- cv_imv(dat, seed = d$seed)
  # spelled out: imv() refits each model by re-evaluating its stored mirt call,
  # so the itemtype must be a literal, not a loop variable
  full <- list(grm = mirt(data = dat, model = 1, itemtype = "graded", verbose = FALSE, technical = list(NCYCLES = 2000)),
               gpcm = mirt(data = dat, model = 1, itemtype = "gpcm", verbose = FALSE, technical = list(NCYCLES = 2000)),
               nrm = mirt(data = dat, model = 1, itemtype = "nominal", verbose = FALSE, technical = list(NCYCLES = 2000)))
  rows <- list()
  for (cn in names(CV_COMPARISONS)) for (type in c("c", "t")) {
    a <- CV_COMPARISONS[[cn]][1]; b <- CV_COMPARISONS[[cn]][2]
    r <- quiet_imv(suppressMessages(
      if (a == "ctt") imv(full[[b]], seed = d$seed, whole.matrix = FALSE, type = type)
      else imv(full[[a]], full[[b]], seed = d$seed, whole.matrix = FALSE, type = type)))$value
    f <- cv$folds[cv$folds$comparison == cn & cv$folds$type == type & cv$folds$scope == "all", ]
    tb <- cv$table[cv$table$comparison == cn & cv$table$type == type, ]
    ta <- tb[tb$scope == "all", ]; tp <- tb[tb$scope == "poly", ]
    rows[[length(rows) + 1]] <- data.frame(
      dataset = d$name, kind = d$kind, comparison = cn, index = paste0("omega_", type),
      imv_mean = r$mean, cv_mean_all = ta$mean, cv_mean_poly = tp$mean,
      max_abs_diff = max(abs(r$mean - ta$mean), abs(r$folds - f$value[order(f$fold)]),
                         abs(r$sd - ta$sd), abs(r$ci - c(ta$lower, ta$upper))))
  }
  res <- do.call(rbind, rows)
  attr(res, "info") <- data.frame(dataset = d$name, fold_tries = cv$settings$tries, n_refit = sum(cv$fits$refit),
                                  n_nonconverged = sum(!cv$fits$converged, na.rm = TRUE))
  res
}
res <- parallel::mclapply(datasets, function(d) tryCatch(one_dataset(d), error = function(e) e),
                          mc.cores = N_CORES, mc.preschedule = FALSE)
err <- vapply(res, inherits, TRUE, "error")
for (i in which(err)) message("dataset ", datasets[[i]]$name, " failed: ", conditionMessage(res[[i]]))
cmp <- do.call(rbind, res[!err])
cmp$pass <- cmp$max_abs_diff < TOL
utils::write.csv(cmp, file.path(OUT, "g1b_comparisons.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, lapply(res[!err], attr, "info")), file.path(OUT, "g1b_info.csv"), row.names = FALSE)
print(aggregate(max_abs_diff ~ kind + comparison + index, cmp, max))
message(sprintf("G1b: %d tables compared (%d failed to run); %d of %d cells agree to %g; largest difference %.2e",
                sum(!err), sum(err), sum(cmp$pass), nrow(cmp), TOL, max(cmp$max_abs_diff)))
