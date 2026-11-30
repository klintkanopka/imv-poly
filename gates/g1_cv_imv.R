# g1_cv_imv.R -- gate G1: cv_imv() against
# imv(m0, m1, type, seed, whole.matrix = FALSE) of imv 0.4.0 (commit ff9cb67).
#
# 20 datasets: 10 simulated (K in {3, 5, 7}, GRM and GPCM tests drawn as in
# Phase 3 Part A, two with responses missing at random) and the 10 staged IRW
# tables with the fewest responses among those whose items are all polytomous
# with every category holding at least 10 responses (phase4/manifest.csv:
# include, J = J_poly, n_sparse_items = 0, J <= 12, N <= 1500). For each
# dataset, each of the six comparisons and both indices, the five fold values
# and their mean from cv_imv() are compared with imv(); the gate passes when
# every difference is below 1e-8. The full-data models are fit with the call
# cv_imv() uses in every fold (Phases 3 and 4: up to 2,000 EM cycles), which
# imv() then repeats in its folds.
#
# Usage: Rscript gates/g1_cv_imv.R    (writes report_v3/gates/g1_*.csv)

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("ROOT", normalizePath(file.path(here, "..")), envir = globalenv())
})
setwd(ROOT)
for (f in c("imv_core.R", "imv_poly.R", "simulators.R", "information.R", "multi_item.R", "imv_pkg.R", "cv_imv.R")) {
  source(file.path(ROOT, "R", f))
}
load_imv_pkg(ROOT)
suppressPackageStartupMessages(library(mirt))
OUT <- file.path(ROOT, "report_v3", "gates")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
N_CORES <- max(1L, parallel::detectCores() - 1L)
TOL <- 1e-8

#' Table seed of Phase 4 (phase4/common.R, table_seed), so that the IRW tables
#' use the seed S4 will use.
table_seed <- function(name) {
  h <- 0
  for (code in utf8ToInt(name)) h <- (h * 131 + code) %% 2147483629
  as.integer(h)
}

# --- datasets ------------------------------------------------------------------
sim_design <- data.frame(
  name = sprintf("sim%02d", 1:10),
  dgm = c("grm", "grm", "gpcm", "grm", "grm", "gpcm", "grm", "grm", "gpcm", "grm"),
  K = c(3, 3, 3, 5, 5, 5, 5, 7, 7, 7),
  mu = c(0, 1.5, 0, 0, 1.5, 0, 0, 0, 0, 0.5),
  N = c(500, 500, 500, 500, 500, 500, 300, 500, 500, 800),
  J = c(10, 10, 10, 10, 10, 10, 10, 10, 10, 6),
  missing = c(0, 0, 0, 0, 0, 0.1, 0.1, 0, 0, 0),
  stringsAsFactors = FALSE)

sim_data <- function(i) {
  d <- sim_design[i, ]
  set.seed(9100 + i)
  items <- draw_grm_test(d$J, d$K, d$mu)
  if (d$dgm == "gpcm") items <- to_gpcm_test(items)
  theta <- stats::rnorm(d$N)
  X <- vapply(items, function(it) sample_multinomial(item_prob(it, theta)), numeric(d$N))
  if (d$missing > 0) X[matrix(stats::runif(length(X)) < d$missing, nrow(X))] <- NA
  colnames(X) <- sprintf("i%02d", seq_len(d$J))
  X[rowSums(!is.na(X)) > 0, , drop = FALSE]
}

man <- utils::read.csv(file.path(ROOT, "phase4", "manifest.csv"), stringsAsFactors = FALSE)
cand <- man[man$include & man$J == man$J_poly & man$n_sparse_items == 0 & man$J <= 12 & man$N <= 1500, ]
irw_tables <- cand$table[order(cand$n_obs, cand$table)][1:10]

datasets <- c(
  lapply(seq_len(nrow(sim_design)), function(i) list(name = sim_design$name[i], source = "simulated", seed = 9200 + i,
                                                     X = sim_data(i))),
  lapply(irw_tables, function(tb) list(name = tb, source = "irw", seed = table_seed(tb),
                                       X = readRDS(file.path(ROOT, "data", "irw", paste0(tb, ".rds")))$X)))
ds_tab <- do.call(rbind, lapply(datasets, function(d) {
  K <- apply(d$X, 2, function(v) length(unique(v[!is.na(v)])))
  minc <- min(apply(d$X, 2, function(v) min(table(v))))
  data.frame(dataset = d$name, source = d$source, seed = d$seed, N = nrow(d$X), J = ncol(d$X),
             K = paste(sort(unique(K)), collapse = ","), min_category_count = minc,
             response_rate = mean(!is.na(d$X)))
}))
utils::write.csv(ds_tab, file.path(OUT, "g1_datasets.csv"), row.names = FALSE)
print(ds_tab)
if (any(ds_tab$min_category_count < 5)) stop("a G1 dataset has a category with fewer than 5 responses")

# --- one dataset: cv_imv() against imv() ------------------------------------------
one_dataset <- function(d) {
  t0 <- proc.time()[["elapsed"]]
  dat <- as.data.frame(d$X)
  cv <- cv_imv(dat, seed = d$seed)
  t_cv <- proc.time()[["elapsed"]] - t0
  full <- list(grm = mirt(data = dat, model = 1, itemtype = "graded", verbose = FALSE,
                               technical = list(NCYCLES = 2000)),
               gpcm = mirt(data = dat, model = 1, itemtype = "gpcm", verbose = FALSE,
                               technical = list(NCYCLES = 2000)),
               nrm = mirt(data = dat, model = 1, itemtype = "nominal", verbose = FALSE,
                               technical = list(NCYCLES = 2000)))
  rows <- list()
  for (cn in names(CV_COMPARISONS)) for (type in c("c", "t")) {
    a <- CV_COMPARISONS[[cn]][1]; b <- CV_COMPARISONS[[cn]][2]
    r <- quiet_imv(suppressMessages(
      if (a == "ctt") imv(full[[b]], seed = d$seed, whole.matrix = FALSE, type = type)
      else imv(full[[a]], full[[b]], seed = d$seed, whole.matrix = FALSE, type = type)))$value
    f <- cv$folds[cv$folds$comparison == cn & cv$folds$type == type & cv$folds$scope == "all", ]
    tb <- cv$table[cv$table$comparison == cn & cv$table$type == type & cv$table$scope == "all", ]
    rows[[length(rows) + 1]] <- data.frame(
      dataset = d$name, source = d$source, comparison = cn, index = paste0("omega_", type),
      imv_mean = r$mean, cv_mean = tb$mean, diff_mean = abs(r$mean - tb$mean),
      max_diff_folds = max(abs(r$folds - f$value[order(f$fold)])),
      diff_sd = abs(r$sd - tb$sd), diff_ci = max(abs(r$ci - c(tb$lower, tb$upper))))
  }
  res <- do.call(rbind, rows)
  attr(res, "info") <- data.frame(dataset = d$name, fold_tries = cv$settings$tries, seconds_cv = t_cv,
                                  seconds_total = proc.time()[["elapsed"]] - t0,
                                  n_fits = nrow(cv$fits), n_nonconverged = sum(!cv$fits$converged, na.rm = TRUE),
                                  n_refit = sum(cv$fits$refit), n_ood = cv$settings$n_ood)
  res
}

res <- parallel::mclapply(datasets, function(d) tryCatch(one_dataset(d), error = function(e) e),
                          mc.cores = N_CORES, mc.preschedule = FALSE)
err <- vapply(res, inherits, TRUE, "error")
if (any(err)) {
  for (i in which(err)) message("dataset ", datasets[[i]]$name, " failed: ", conditionMessage(res[[i]]))
}
cmp <- do.call(rbind, res[!err])
info <- do.call(rbind, lapply(res[!err], attr, "info"))
cmp$max_abs_diff <- pmax(cmp$diff_mean, cmp$max_diff_folds, cmp$diff_sd, cmp$diff_ci)
cmp$pass <- cmp$max_abs_diff < TOL
utils::write.csv(cmp, file.path(OUT, "g1_comparisons.csv"), row.names = FALSE)
utils::write.csv(info, file.path(OUT, "g1_timing.csv"), row.names = FALSE)

by_ci <- aggregate(max_abs_diff ~ comparison + index, cmp, max)
print(by_ci)
message(sprintf("G1: %d datasets compared (%d failed to run); %d of %d (dataset, comparison, index) cells agree to %g; largest difference %.2e",
                sum(!err), sum(err), sum(cmp$pass), nrow(cmp), TOL, max(cmp$max_abs_diff)))
sink(file.path(OUT, "g1_session.txt")); print(sessionInfo()); sink()
