# run_table.R -- study S4 of the final rerun (IRW application):
# the analysis of one staged IRW table with the imv package.
#
# Usage:
#   Rscript s4/run_table.R --table lee_2024_swls [--out dir]
#   Rscript s4/run_table.R --tier small [--out dir]   # Slurm array: the table with
#     task_index = SLURM_ARRAY_TASK_ID + S4_INDEX_OFFSET in that tier of phase4/manifest.csv
# Reads data/irw/<table>.rds (as Phase 4 staged it: subsampled to 10,000
# respondents, recoded to 0..K-1) and writes one file, <out>/<table>.rds
# (default $S4_RESULTS, else report_v3/s4_pilot/tables), atomically; a table
# whose file exists is skipped. Steps:
#   1. the sparse-category rule (D4, R/sparse_merge.R) at 5 responses; items
#      left with two categories are dichotomous (kept for ability estimation,
#      left out of the polytomous summaries, D5), items left with one dropped;
#   2. cv_imv() with the table seed (phase4/common.R table_seed) for GRM, GPCM
#      and NRM and the six comparisons: fold values, fold-by-item values, and
#      the table values over all items (= imv()) and polytomous items (D5);
#   3. tier 2: pooled out-of-fold item values with components, and boundary
#      IMVs for CTT -> GRM and CTT -> NRM with a 200-resample bootstrap;
#   4. full-data fits as in Phase 4 (NRM started from the GPCM): AIC, BIC, the
#      likelihood ratio test, Indices 5 and 6, and the in-sample IMV(CTT, GRM)
#      for Overfit.
# A table that fails (no valid fold assignment, a model error) writes
# <table>.err with the reason and no result.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("P4_ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
source(file.path(P4_ROOT, "phase4", "common.R"))
for (f in c("imv_pkg.R", "cv_imv.R", "sparse_merge.R")) source(file.path(P4_ROOT, "R", f))
load_imv_pkg(P4_ROOT)
suppressPackageStartupMessages(library(mirt))
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
S4_THRESHOLD <- 5
S4_NCYCLES <- 2000
S4_BOOT <- 200

table <- opt("table", NA)
if (is.na(table)) {
  tier <- opt("tier", NA); if (is.na(tier)) stop("--table or --tier is required")
  idx <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", NA)) + as.integer(Sys.getenv("S4_INDEX_OFFSET", "0"))
  man <- utils::read.csv(P4_MANIFEST, stringsAsFactors = FALSE)
  hit <- which(man$include & man$tier == tier & man$task_index == idx)
  if (length(hit) != 1) stop(sprintf("no unique table with tier %s and task_index %s in the manifest", tier, idx))
  table <- man$table[hit]
}
out_dir <- opt("out", Sys.getenv("S4_RESULTS"))
if (!nzchar(out_dir)) out_dir <- file.path(P4_ROOT, "report_v3", "s4_pilot", "tables")
file <- file.path(out_dir, paste0(table, ".rds"))
if (isTRUE(file.size(file) > 0)) { message(table, ": already done"); quit(status = 0) }
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
t_start <- proc.time()[["elapsed"]]
invisible(gc(reset = TRUE))
# peak of the R heap in MB: the last column of gc() (6 columns on Linux, 7 where
# R reports a memory limit)
peak_mb <- function() { g <- gc(); sum(g[, ncol(g)]) }
message(sprintf("[%s] %s: start", format(Sys.time()), table))
fail <- function(reason) {
  writeLines(c(format(Sys.time()), reason), paste0(file, ".err"))
  message(table, ": ", reason); quit(status = 1)
}

st <- readRDS(file.path(P4_DATA, paste0(table, ".rds")))
seed <- table_seed(table)

# 1. sparse-category rule
sr <- apply_sparse_rule(st$X, st$items$K, S4_THRESHOLD)
merge <- cbind(table = table, sr$record)
items <- st$items[!sr$record$dropped, ]
items$K_orig <- items$K
items$K <- sr$record$K_final[!sr$record$dropped]
items$polytomous <- items$K > 2
X <- sr$X
J <- ncol(X); N <- nrow(X)
# Item names that are exactly 1..J (35 of the 1,568 tables) are renamed: imv's
# makeresponse() turns them into item_<name> in every fold, then imv() and
# cv_imv() look the old names up in the refitted model and stop. Renaming first
# gives both the same matrix; the original names stay in items$item_name.
items$item_name <- colnames(X)
renamed <- all(colnames(X) %in% seq_len(J))
if (renamed) colnames(X) <- paste0("item_", colnames(X))
merge$item_name <- merge$item
mi <- match(merge$item, items$item_name)
merge$item[!is.na(mi)] <- colnames(X)[mi[!is.na(mi)]]

# 2. cross-validated values (tier 1)
t_cv <- proc.time()[["elapsed"]]
cv <- tryCatch(cv_imv(X, seed, mirt_args = list(model = 1, verbose = FALSE, technical = list(NCYCLES = S4_NCYCLES))),
               error = function(e) e)
if (inherits(cv, "error")) {
  fail(if (grepl("Could not find folds", conditionMessage(cv))) paste("no valid fold assignment:", conditionMessage(cv))
       else paste("cv_imv error:", conditionMessage(cv)))
}
t_cv <- proc.time()[["elapsed"]] - t_cv

# 3. item level (tier 2) and boundaries
ci <- cv_item_imv(cv)
set.seed(seed + 1L)
bnd <- list()
for (o in cv$oof) {
  if (o$K < 3 || is.null(o$cells)) next
  for (m in c("grm", "nrm")) {
    # responses with a prediction (as cv_item_imv: a respondent with no
    # training responses, or a failed fit, has none)
    cols <- function(mm) paste0(mm, ".", seq_len(o$K) - 1L)
    cl <- o$cells[stats::complete.cases(o$cells[, c(cols("ctt"), cols(m))]), ]
    if (!nrow(cl)) next
    x <- cl$x; n <- length(x)
    idx <- cbind(seq_len(n), replicate(S4_BOOT, sample.int(n, n, replace = TRUE)))
    P <- function(mm) as.matrix(cl[cols(mm)])
    P1 <- P(m)
    one <- function(s, k) {
      s <- s[x[s] %in% c(k, k + 1)]
      if (!length(s)) return(NA_real_)
      q <- function(Q) { v <- Q[s, k + 1] / (Q[s, k + 1] + Q[s, k + 2]); v[!is.finite(v)] <- 0.5; v }
      pkg_imv_bin(as.numeric(x[s] == k), q(P("ctt")), q(P1))
    }
    for (k in 0:(o$K - 2)) {
      b <- apply(idx, 2, one, k = k)
      bnd[[length(bnd) + 1]] <- data.frame(table = table, item = o$item, model = m, k = k, kp = k + 1, imv = b[1],
                                           lo = unname(stats::quantile(b[-1], 0.025, na.rm = TRUE)),
                                           hi = unname(stats::quantile(b[-1], 0.975, na.rm = TRUE)), n_boot_ok = sum(!is.na(b[-1])))
    }
  }
}
bnd <- do.call(rbind, bnd)

# 4. full-data fits (as phase4/run_table.R)
types <- c(grm = "graded", gpcm = "gpcm", nrm = "nominal")
full <- list()
t_full <- proc.time()[["elapsed"]]
for (m in names(types)) {
  start <- NULL
  if (m == "nrm" && isTRUE(full$gpcm$ok)) start <- tryCatch(nrm_start_from_gpcm(as.data.frame(X), mirt::mod2values(full$gpcm$model)), error = function(e) NULL)
  full[[m]] <- fit_mirt(as.data.frame(X), types[[m]], S4_NCYCLES, pars = start)
  full[[m]]$nrm_start <- if (m == "nrm") (if (is.null(start)) "mirt default" else "from GPCM") else NA_character_
}
t_full <- proc.time()[["elapsed"]] - t_full
ins <- NULL; idx56 <- NULL
if (full$grm$ok) {
  th <- as.vector(mirt::fscores(full$grm$model, method = "EAP"))
  ins <- do.call(rbind, lapply(which(items$polytomous), function(j) {
    r <- which(!is.na(X[, j]))
    P <- mirt::probtrace(mirt::extract.item(full$grm$model, j), matrix(th[r]))
    v <- pkg_polytomous_imv(X[r, j], tabulate(X[r, j] + 1L, items$K[j]) / length(r), P, items$K[j])
    data.frame(item = colnames(X)[j], insample_c1 = v$omega_c1, insample_c2 = v$omega_c2, insample_t = v$omega_t)
  }))
}
if (full$nrm$ok) {
  th <- as.vector(mirt::fscores(full$nrm$model, method = "EAP"))
  # a respondent with no responses gets EAP NA (pisa2018_read), and one NA
  # makes index6() NA for every item: Index 6 uses respondents with an ability
  th <- th[is.finite(th)]
  cf <- mirt::coef(full$nrm$model, IRTpars = TRUE)
  idx56 <- do.call(rbind, lapply(which(items$polytomous), function(j) {
    sl <- cf[[j]][1, grep("^a", colnames(cf[[j]]))]
    P <- mirt::probtrace(mirt::extract.item(full$nrm$model, j), matrix(th))
    i5 <- c(index5(sl), index5(rev(sl))); i6 <- c(index6(P, th), index6(P[, ncol(P):1, drop = FALSE], th))
    data.frame(item = colnames(X)[j], nrm_slopes = paste(sprintf("%.4f", sl), collapse = ","),
               reversed = i5[2] > i5[1], index5 = max(i5), index6 = max(i6))
  }))
}
full_tab <- do.call(rbind, lapply(names(types), function(m) {
  f <- full[[m]]
  data.frame(model = m, ok = f$ok, converged = if (f$ok) f$converged else NA, iterations = if (f$ok) f$iterations else NA,
             seconds = f$seconds, logLik = if (f$ok) f$logLik else NA, AIC = if (f$ok) f$AIC else NA,
             BIC = if (f$ok) f$BIC else NA, npar = if (f$ok) f$npar else NA, n_warnings = length(f$warnings),
             error = if (f$ok) NA_character_ else f$error, nrm_start = f$nrm_start)
}))

# item table: pooled values (wide), merge record, overfit, Indices 5 and 6
iv <- ci$items
w <- reshape(iv[, c("item", "comparison", "omega_c1", "omega_c2", "omega_t")], idvar = "item", timevar = "comparison", direction = "wide")
names(w) <- sub("^omega_(c1|c2|t)\\.(.*)$", "\\2_\\1", names(w))
it <- data.frame(table = table, item = colnames(X), K = items$K, K_orig = items$K_orig, polytomous = items$polytomous,
                 n_oof = vapply(cv$oof, function(o) nrow(o$cells), 0L)[colnames(X)])
it <- merge(it, merge[, c("item", "merged", "counts_before", "counts_after")], by = "item", all.x = TRUE, sort = FALSE)
it <- merge(it, w, by = "item", all.x = TRUE, sort = FALSE)
if (!is.null(ins)) {
  it <- merge(it, ins, by = "item", all.x = TRUE, sort = FALSE)
  for (ix in c("c1", "c2", "t")) it[[paste0("overfit_", ix)]] <- it[[paste0("insample_", ix)]] - it[[paste0("ctt_grm_", ix)]]
}
if (!is.null(idx56)) it <- merge(it, idx56, by = "item", all.x = TRUE, sort = FALSE)

lrt <- if (isTRUE(full$gpcm$ok) && isTRUE(full$nrm$ok)) 2 * (full$nrm$logLik - full$gpcm$logLik) else NA_real_
lrt_df <- if (!is.na(lrt)) full$nrm$npar - full$gpcm$npar else NA_real_
cap <- cv$fits$iterations >= S4_NCYCLES
tab_row <- data.frame(
  table = table, N = N, J = J, J_poly = sum(items$polytomous), mean_K = mean(items$K[items$polytomous]),
  items_merged = sum(merge$merged != ""), items_dichotomized = sum(merge$dichotomized), items_dropped = sum(merge$dropped),
  responses_recoded = sum(merge$n_recoded), fold_tries = cv$settings$tries,
  n_fold_refit = sum(cv$fits$refit), n_fold_failed = sum(!is.na(cv$fits$error)),
  n_fold_cap = sum(cap, na.rm = TRUE), n_fold_nonconverged = sum(!cv$fits$converged %in% TRUE),
  n_full_cap = sum(full_tab$iterations >= S4_NCYCLES, na.rm = TRUE), n_full_failed = sum(!full_tab$ok),
  # a failed full-data fit has no BIC or AIC (goldberg_2018_sbo, goldberg_2018_pda360): NA, as for the LRT
  dBIC = if (isTRUE(full$grm$ok) && isTRUE(full$gpcm$ok)) full$grm$BIC - full$gpcm$BIC else NA_real_,
  dAIC = if (isTRUE(full$grm$ok) && isTRUE(full$gpcm$ok)) full$grm$AIC - full$gpcm$AIC else NA_real_,
  lrt_gpcm_nrm = lrt, lrt_df = lrt_df, lrt_p = if (!is.na(lrt)) stats::pchisq(lrt, lrt_df, lower.tail = FALSE) else NA_real_,
  items_renamed = renamed, cv_seconds = t_cv, full_seconds = t_full, run_seconds = proc.time()[["elapsed"]] - t_start,
  peak_mb_r = peak_mb(), seed = seed)   # R heap peak (MB); Slurm's MaxRSS is the process peak

res <- list(table = tab_row, values = cv$table, folds = cv$folds, fold_items = cbind(table = table, cv$fold_items),
            items = it, components = cbind(table = table, ci$components), boundaries = bnd, merge = merge,
            cv_fits = cbind(table = table, cv$fits), full_fits = cbind(table = table, full_tab),
            settings = c(cv$settings[c("seed", "nfold", "tries", "imv_version", "imv_sha", "sigma", "n_ood")],
                         list(threshold = S4_THRESHOLD, ncycles = S4_NCYCLES, boot = S4_BOOT)))
tmp <- paste0(file, ".tmp", Sys.getpid())
saveRDS(res, tmp); file.rename(tmp, file)
if (file.exists(paste0(file, ".err"))) file.remove(paste0(file, ".err"))
message(sprintf("[%s] %s: done in %.0f s (cv %.0f s, full fits %.0f s; %d items merged, %d fold refits, %d fold fits at the cycle cap)",
                format(Sys.time()), table, tab_row$run_seconds, t_cv, t_full, tab_row$items_merged,
                tab_row$n_fold_refit, tab_row$n_fold_cap))
