# collect.R -- combine the S6 task files of one part and summarise them.
#
# Usage: Rscript s6/collect.R --part A|B|C [--cores 8]
# Reads $S6_TASKS/<part>/ and writes replicate-level results to report_v3/data/
# (s6_part<X>_*.rds, gitignored) and summaries to report_v3/tables/ (s6_part<X>_*.csv):
#   every part   s6_part<X>_status.csv  tasks expected, done, with errors; errors by reason
#   A  s6_partA_cells.csv   cell x role x index x scope x estimator: plug-in and
#                           marginal means with Monte Carlo SEs, the paired
#                           difference and its SE, the relative difference
#                           (marginal - plug-in) / |plug-in|, shares of
#                           replications above 0, the share favouring the
#                           generating model, and whether the mean changes sign
#      s6_partA_by_JN.csv   the same by J x N (mean of the six cell means; SE
#                           from the cell SEs)
#      s6_partA_fits.csv    fold fits by model: fits, refits, at the cycle cap, failed
#      s6_partA_ability.csv mean training responses and posterior SD by cell
#      Roles: ctt_true = IMV(CTT, generating model), wrong_true = IMV(other
#      ordered model, generating model), true_nrm = IMV(generating model, NRM),
#      gpcm_grm = IMV(GPCM, GRM).
#   B  s6_partB_items.csv   item (and all items) x prediction x index x
#                           estimator (default = mean over folds, pooled): mean
#                           and SE over replications of IMV(true, misspecified),
#                           and the share of replications above 0 (the
#                           misspecified model predicts better)
#   C  s6_partC_values.csv  table values under both predictions
#      s6_partC_plugin_check.csv  plug-in table values against the stored S4 values
#      s6_partC_headline.csv      the Section 6 headline quantities (head6 of
#                                 s5/analyze.R) on the sampled tables under each
#                                 prediction, the difference, and its bootstrap SE
#      s6_partC_items_vs_slope.csv, s6_partC_items_vs_J.csv  item-level
#                                 differences (marginal - plug-in, pooled values,
#                                 polytomous items) by GRM slope and by J_poly
#      s6_partC_fits.csv          fold fits by model
#      report_v3/data/s6_partC_items.csv  the item-level values and statistics

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
part <- opt("part", NA)
if (!part %in% c("A", "B", "C")) stop("--part must be A, B or C")
cores <- as.integer(opt("cores", Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("S6_ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
source(file.path(S6_ROOT, "s6", "common.R"))
D <- file.path(S6_ROOT, "report_v3", "data"); TB <- file.path(S6_ROOT, "report_v3", "tables")
dir.create(TB, showWarnings = FALSE, recursive = TRUE)
wcsv <- function(x, f) utils::write.csv(x, file.path(TB, f), row.names = FALSE)
se <- function(v) { v <- v[is.finite(v)]; if (length(v) > 1) stats::sd(v) / sqrt(length(v)) else NA_real_ }

tt <- s6_tasks(part)
done <- !is.na(file.size(tt$file)) & file.size(tt$file) > 0
errf <- paste0(tt$file, ".err")
reason <- vapply(errf, function(f) if (file.exists(f)) substr(readLines(f)[2], 1, 120) else NA_character_, "", USE.NAMES = FALSE)
st <- data.frame(part = part, expected = nrow(tt), done = sum(done), errors = sum(!done & !is.na(reason)),
                 missing = sum(!done & is.na(reason)))
er <- if (any(!done & !is.na(reason))) as.data.frame(table(reason = reason[!done & !is.na(reason)]), stringsAsFactors = FALSE) else NULL
wcsv(if (is.null(er)) st else merge(st, er, by = NULL), paste0("s6_part", part, "_status.csv"))
message(sprintf("S6 part %s: %d of %d tasks done, %d with errors, %d missing", part, st$done, st$expected, st$errors, st$missing))
tt <- tt[done, ]
rs <- parallel::mclapply(tt$file, readRDS, mc.cores = cores)
tag <- function(d, i, cols) if (is.null(d) || !NROW(d)) NULL else cbind(tt[rep(i, nrow(d)), cols, drop = FALSE], d, row.names = NULL)
bind <- function(name, cols) do.call(rbind, lapply(seq_along(rs), function(i) tag(rs[[i]][[name]], i, cols)))
fit_counts <- function(f) do.call(rbind, lapply(split(f, f$model), function(d) data.frame(model = d$model[1], fits = nrow(d),
  refits = sum(d$refit), at_cap = sum(is.na(d$error) & d$iterations >= S6_NCYCLES, na.rm = TRUE), failed = sum(!is.na(d$error)))))

# summary of paired plug-in / marginal values (one row per replication or table)
pair_summary <- function(d) data.frame(
  reps = sum(is.finite(d$plugin) & is.finite(d$marginal)),
  mean_plugin = mean(d$plugin, na.rm = TRUE), se_plugin = se(d$plugin),
  mean_marginal = mean(d$marginal, na.rm = TRUE), se_marginal = se(d$marginal),
  mean_diff = mean(d$marginal - d$plugin, na.rm = TRUE), se_diff = se(d$marginal - d$plugin),
  share_pos_plugin = mean(d$plugin > 0, na.rm = TRUE), share_pos_marginal = mean(d$marginal > 0, na.rm = TRUE))
wide_pred <- function(d, by) {
  p <- d[d$prediction == "plugin", ]; m <- d[d$prediction == "marginal", ]
  w <- merge(p[, c(by, "value")], m[, c(by, "value")], by = by, suffixes = c(".p", ".m"))
  names(w)[names(w) == "value.p"] <- "plugin"; names(w)[names(w) == "value.m"] <- "marginal"
  w
}

if (part == "A") {
  key <- c("cell", "rep", "dgm", "N", "J", "K", "profile")
  est <- bind("estimates", key)
  saveRDS(est, file.path(D, "s6_partA_estimates.rds"))
  saveRDS(bind("item_imv", key), file.path(D, "s6_partA_item_imv.rds"))
  fits <- bind("cv_fits", key); saveRDS(fits, file.path(D, "s6_partA_cv_fits.rds"))
  wcsv(fit_counts(fits), "s6_partA_fits.csv")
  ab <- bind("ability", key)
  wcsv(stats::aggregate(cbind(ntr, psd_grm, psd_gpcm, psd_nrm) ~ cell + dgm + N + J + K + profile, ab, mean), "s6_partA_ability.csv")

  other <- c(grm = "gpcm", gpcm = "grm")
  est$role <- NA_character_
  est$role[est$comparison == paste0("ctt_", est$dgm)] <- "ctt_true"
  est$role[est$comparison == paste0(other[est$dgm], "_", est$dgm)] <- "wrong_true"
  est$role[est$comparison == paste0(est$dgm, "_nrm")] <- "true_nrm"
  e2 <- est[!is.na(est$role), ]
  e2 <- rbind(e2, transform(est[est$comparison == "gpcm_grm", ], role = "gpcm_grm"))
  w <- wide_pred(e2, c(key, "role", "index", "scope", "estimator"))
  # favouring the generating model: wrong_true > 0, true_nrm < 0, gpcm_grm > 0 on GRM data and < 0 on GPCM data
  fav <- function(v, role, dgm) ifelse(role == "wrong_true", v > 0, ifelse(role == "true_nrm", v < 0,
                                ifelse(role == "gpcm_grm", ifelse(dgm == "grm", v > 0, v < 0), NA)))
  w$fav_p <- fav(w$plugin, w$role, w$dgm); w$fav_m <- fav(w$marginal, w$role, w$dgm)
  cells <- do.call(rbind, lapply(split(w, list(w$cell, w$role, w$index, w$scope, w$estimator), drop = TRUE), function(d)
    cbind(d[1, c("cell", "dgm", "N", "J", "K", "profile", "role", "index", "scope", "estimator")], pair_summary(d),
          favors_generating_plugin = mean(d$fav_p, na.rm = TRUE), favors_generating_marginal = mean(d$fav_m, na.rm = TRUE))))
  cells$rel_diff <- cells$mean_diff / abs(cells$mean_plugin)
  cells$sign_change <- sign(cells$mean_plugin) != sign(cells$mean_marginal)
  rownames(cells) <- NULL
  wcsv(cells, "s6_partA_cells.csv")
  byjn <- do.call(rbind, lapply(split(cells, list(cells$J, cells$N, cells$role, cells$index, cells$scope, cells$estimator), drop = TRUE), function(d) {
    rt <- function(s) sqrt(sum(s^2, na.rm = TRUE)) / nrow(d)
    data.frame(d[1, c("J", "N", "role", "index", "scope", "estimator")], cells = nrow(d), reps = sum(d$reps),
               mean_plugin = mean(d$mean_plugin), se_plugin = rt(d$se_plugin), mean_marginal = mean(d$mean_marginal),
               se_marginal = rt(d$se_marginal), mean_diff = mean(d$mean_diff), se_diff = rt(d$se_diff),
               rel_diff = mean(d$mean_diff) / abs(mean(d$mean_plugin)),
               favors_generating_plugin = mean(d$favors_generating_plugin), favors_generating_marginal = mean(d$favors_generating_marginal),
               cells_sign_change = sum(d$sign_change, na.rm = TRUE))
  }))
  rownames(byjn) <- NULL
  wcsv(byjn, "s6_partA_by_JN.csv")
}

if (part == "B") {
  fi <- bind("fold_items", c("rep", "seed")); po <- bind("pooled", c("rep", "seed"))
  saveRDS(list(fold_items = fi, pooled = po, ability = bind("ability", c("rep", "seed"))), file.path(D, "s6_partB_reps.rds"))
  long <- function(d, cols) do.call(rbind, lapply(c("c", "t"), function(ix) data.frame(d[, cols], index = ix, value = d[[ix]])))
  # package default: per item, the mean over folds of the fold values; all items: per fold the
  # response-weighted mean over items, then the mean over folds (as cv_imv)
  fl <- long(fi, c("rep", "fold", "item", "prediction", "n"))
  dflt <- rbind(
    stats::aggregate(value ~ rep + item + prediction + index, fl, mean),
    transform(stats::aggregate(value ~ rep + prediction + index,
                               stats::aggregate(cbind(nv = n * value, n) ~ rep + fold + prediction + index, fl, sum) |>
                                 transform(value = nv / n), mean), item = "all")[, c("rep", "item", "prediction", "index", "value")])
  pl <- long(po, c("rep", "item", "prediction", "n"))
  pool <- rbind(pl[, c("rep", "item", "prediction", "index", "value")],
                transform(stats::aggregate(cbind(nv = n * value, n) ~ rep + prediction + index, pl, sum) |>
                            transform(value = nv / n), item = "all")[, c("rep", "item", "prediction", "index", "value")])
  all <- rbind(cbind(estimator = "default", dflt), cbind(estimator = "pooled", pool))
  items <- do.call(rbind, lapply(split(all, list(all$item, all$prediction, all$index, all$estimator), drop = TRUE), function(d)
    data.frame(d[1, c("item", "prediction", "index", "estimator")], reps = nrow(d), mean = mean(d$value), se = se(d$value),
               share_mis_better = mean(d$value > 0))))
  items$slope_true <- c(S6B_A, NA)[match(items$item, c(as.character(seq_along(S6B_A)), "all"))]
  items$slope_mis <- c(replace(S6B_A, 5, S6B_A_MIS5), NA)[match(items$item, c(as.character(seq_along(S6B_A)), "all"))]
  rownames(items) <- NULL
  wcsv(items[order(items$estimator, items$index, items$item, items$prediction), ], "s6_partB_items.csv")
}

if (part == "C") {
  tbl <- bind("table", c("J_stratum", "N_stratum", "element"))
  vals <- bind("values", "table")
  wcsv(vals, "s6_partC_values.csv")
  fits <- bind("cv_fits", "table"); wcsv(fit_counts(fits), "s6_partC_fits.csv")
  # plug-in against the stored S4 values (gate M2 on every sampled table)
  v4 <- utils::read.csv(file.path(D, "s4_values.csv"), stringsAsFactors = FALSE)
  pv <- vals[vals$prediction == "plugin", ]
  m <- merge(pv, v4, by = c("table", "comparison", "type", "scope"), suffixes = c(".s6", ".s4"))
  ok <- is.finite(m$mean.s6) & is.finite(m$mean.s4)
  wcsv(data.frame(tables = length(unique(m$table)), values = sum(ok), na_mismatch = sum(is.finite(m$mean.s6) != is.finite(m$mean.s4)),
                  max_abs_diff = max(abs(m$mean.s6[ok] - m$mean.s4[ok]))), "s6_partC_plugin_check.csv")

  # items: pooled values (wide by comparison and index) under each prediction, with the item statistics
  iv <- bind("items", "table")
  ist <- bind("item_stats", "table")
  it <- ist
  for (p in S6_PREDICTIONS) for (cn in names(CV_COMPARISONS)) for (ix in c("c1", "c2", "t")) {
    d <- iv[iv$prediction == p & iv$comparison == cn, ]
    it[[paste0(p, "_", cn, "_", ix)]] <- d[[paste0("omega_", ix)]][match(paste(it$table, it$item), paste(d$table, d$item))]
  }
  it <- merge(it, tbl[, c("table", "J_poly", "N", "J_stratum", "N_stratum")], by = "table")
  s4i <- readRDS(file.path(D, "s4_items.rds"))
  it$insample_t <- s4i$insample_t[match(paste(it$table, it$item), paste(s4i$table, s4i$item))]
  it$insample_c1 <- s4i$insample_c1[match(paste(it$table, it$item), paste(s4i$table, s4i$item))]
  utils::write.csv(it, file.path(D, "s6_partC_items.csv"), row.names = FALSE)

  # headline quantities: head6() of s5/analyze.R on a table frame with each prediction's values
  head6 <- function(d) c(
    median_ctt_grm_t = stats::median(d$mean_ctt_grm_t, na.rm = TRUE), median_ctt_grm_c1 = stats::median(d$mean_ctt_grm_c1, na.rm = TRUE),
    tables_ctt_grm_t_above_0075 = sum(d$mean_ctt_grm_t > 0.075, na.rm = TRUE), share_ctt_grm_t_above_0075 = mean(d$mean_ctt_grm_t > 0.075, na.rm = TRUE),
    median_overfit_t = stats::median(d$overfit_t, na.rm = TRUE),
    share_dBIC_gt10 = mean(abs(d$dBIC) > 10, na.rm = TRUE), share_grm_preferred_bic = mean(d$dBIC < 0, na.rm = TRUE),
    median_gain_per_1000 = stats::median(1000 * d$mean_gpcm_grm_t, na.rm = TRUE), q90_gain_per_1000 = unname(stats::quantile(1000 * d$mean_gpcm_grm_t, 0.9, na.rm = TRUE)),
    share_grm_predicts_better = mean(d$mean_gpcm_grm_t > 0, na.rm = TRUE),
    tables_dBIC_gt10_gain_lt1 = sum(abs(d$dBIC) > 10 & 1000 * abs(d$mean_gpcm_grm_t) < 1, na.rm = TRUE),
    share_dBIC_gt10_gain_lt1 = mean(abs(d$dBIC) > 10 & 1000 * abs(d$mean_gpcm_grm_t) < 1, na.rm = TRUE),
    tables_lrt_reject = sum(d$lrt_p < 0.05, na.rm = TRUE), share_lrt_reject = mean(d$lrt_p < 0.05, na.rm = TRUE),
    tables_grm_nrm_t_pos = sum(d$mean_grm_nrm_t > 0, na.rm = TRUE), share_grm_nrm_t_pos = mean(d$mean_grm_nrm_t > 0, na.rm = TRUE),
    share_grm_nrm_t_pos_below_N1000 = mean(d$mean_grm_nrm_t[d$N < 1000] > 0, na.rm = TRUE),
    share_grm_nrm_t_pos_above_N3000 = mean(d$mean_grm_nrm_t[d$N > 3000] > 0, na.rm = TRUE),
    median_grm_nrm_t = stats::median(d$mean_grm_nrm_t, na.rm = TRUE), q90_grm_nrm_t = unname(stats::quantile(d$mean_grm_nrm_t, 0.9, na.rm = TRUE)),
    q90_grm_nrm_c1 = unname(stats::quantile(d$mean_grm_nrm_c1, 0.9, na.rm = TRUE)),
    median_gpcm_grm_t = stats::median(d$mean_gpcm_grm_t, na.rm = TRUE), median_gpcm_grm_c1 = stats::median(d$mean_gpcm_grm_c1, na.rm = TRUE))
  t4 <- utils::read.csv(file.path(D, "s4_tables.csv"), stringsAsFactors = FALSE)
  frame <- function(p) {
    d <- t4[match(tbl$table, t4$table), c("table", "N", "dBIC", "lrt_p")]
    vp <- vals[vals$prediction == p & vals$scope == "poly", ]
    for (cn in names(CV_COMPARISONS)) for (ix in c("c", "t"))
      d[[paste0("mean_", cn, "_", if (ix == "c") "c1" else "t")]] <- vp$mean[match(paste(d$table, cn, ix), paste(vp$table, vp$comparison, vp$type))]
    # Overfit: in-sample IMV(CTT, GRM) of the full-data GRM (S4) minus the pooled out-of-fold value, polytomous items
    pi <- it[it$polytomous, ]
    d$overfit_t <- vapply(d$table, function(t) mean(pi$insample_t[pi$table == t] - pi[[paste0(p, "_ctt_grm_t")]][pi$table == t], na.rm = TRUE), 0)
    d
  }
  fr <- lapply(stats::setNames(S6_PREDICTIONS, S6_PREDICTIONS), frame)
  h <- lapply(fr, head6)
  set.seed(6)
  bd <- replicate(500, { s <- sample.int(nrow(fr$plugin), replace = TRUE); head6(fr$marginal[s, ]) - head6(fr$plugin[s, ]) })
  wcsv(data.frame(quantity = names(h$plugin), tables = nrow(fr$plugin), plugin = h$plugin, marginal = h$marginal,
                  difference = h$marginal - h$plugin, bootstrap_se_difference = apply(bd, 1, stats::sd, na.rm = TRUE)), "s6_partC_headline.csv")

  # item-level differences (marginal - plug-in), polytomous items, pooled values
  pi <- it[it$polytomous, ]
  dl <- do.call(rbind, lapply(names(CV_COMPARISONS), function(cn) do.call(rbind, lapply(c("c1", "t"), function(ix) {
    data.frame(table = pi$table, item = pi$item, comparison = cn, index = ix, slope_grm = pi$slope_grm, J_poly = pi$J_poly,
               J_stratum = pi$J_stratum, ntr = pi$ntr, psd_grm = pi$psd_grm, plugin = pi[[paste0("plugin_", cn, "_", ix)]],
               marginal = pi[[paste0("marginal_", cn, "_", ix)]])
  }))))
  dl$diff <- dl$marginal - dl$plugin
  dl$slope_bin <- cut(dl$slope_grm, c(-Inf, 1, 1.5, 2, 3, Inf), labels = c("<1", "1-1.5", "1.5-2", "2-3", ">3"), right = FALSE)
  by_bin <- function(d, bin) do.call(rbind, lapply(split(d, list(d$comparison, d$index, d[[bin]]), drop = TRUE), function(x)
    data.frame(comparison = x$comparison[1], index = x$index[1], bin = as.character(x[[bin]][1]), items = sum(is.finite(x$diff)),
               tables = length(unique(x$table)), mean_plugin = mean(x$plugin, na.rm = TRUE), mean_marginal = mean(x$marginal, na.rm = TRUE),
               mean_diff = mean(x$diff, na.rm = TRUE), se_diff = se(x$diff), median_diff = stats::median(x$diff, na.rm = TRUE),
               mean_psd_grm = mean(x$psd_grm, na.rm = TRUE), mean_ntr = mean(x$ntr, na.rm = TRUE))))
  cor_rows <- function(d, v) do.call(rbind, lapply(split(d, list(d$comparison, d$index), drop = TRUE), function(x) {
    ok <- is.finite(x$diff) & is.finite(x[[v]])
    data.frame(comparison = x$comparison[1], index = x$index[1], bin = paste("Spearman correlation with", v), items = sum(ok),
               tables = length(unique(x$table[ok])), mean_plugin = NA, mean_marginal = NA,
               mean_diff = if (sum(ok) > 2) stats::cor(x$diff[ok], x[[v]][ok], method = "spearman") else NA_real_,
               se_diff = NA, median_diff = NA, mean_psd_grm = NA, mean_ntr = NA)
  }))
  wcsv(rbind(by_bin(dl, "slope_bin"), cor_rows(dl, "slope_grm"), cor_rows(dl, "psd_grm")), "s6_partC_items_vs_slope.csv")
  wcsv(rbind(by_bin(dl, "J_stratum"), cor_rows(dl, "J_poly"), cor_rows(dl, "ntr")), "s6_partC_items_vs_J.csv")
}
message("collected S6 part ", part)
