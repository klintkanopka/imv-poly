# analyze.R -- study S5 of the final rerun (analyses of the S4
# output). No model is
# refitted except the full-data GRM of the worked-example table (its slopes are
# not stored by S4).
#
# Usage: Rscript s5/analyze.R [--data report_v3/data] [--tables report_v3/tables]
# Reads the collected S4 tables (s4/collect.R: s4_*.csv, s4_*.rds), the S2
# replication summary, the Index 5 null (report/data/phase5, with the items
# re-simulated by s4/null_resim.R replaced), and writes
#   to --data, in the layout the figure scripts read (figures/README.md):
#     phase4_items.csv, phase4_tables.csv, phase4_fits.csv, phase4_boundaries.csv,
#     phase4_components.rds, phase4_funnel.csv, phase5/exemplars.csv,
#     phase5/index5_excess_by_K.csv, phase5/index5_rule_of_thumb.csv,
#     phase5/index5_null_items.csv, phase5/sign_rule_by_bin.csv,
#     phase5/appendixB_items.csv, phase5/nonconvergence_sensitivity.csv
#   to --tables, the S5 results (s5_*.csv; see the end of this file).
# Table-level values are the package default (cv_imv: mean over folds of
# response-weighted item means), polytomous items only (D5); the column names
# mean_<comparison>_<c1|t> of phase4_tables.csv keep the old names for the
# figure scripts. Item-level values are pooled out-of-fold values (D2).

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("P4_ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
source(file.path(P4_ROOT, "phase4", "common.R"))
D <- file.path(P4_ROOT, opt("data", "report_v3/data"))
TB <- file.path(P4_ROOT, opt("tables", "report_v3/tables"))
P5 <- file.path(D, "phase5")
dir.create(P5, showWarnings = FALSE, recursive = TRUE); dir.create(TB, showWarnings = FALSE, recursive = TRUE)
wcsv <- function(x, dir, f) utils::write.csv(x, file.path(dir, f), row.names = FALSE)
CMP <- c("ctt_grm", "ctt_gpcm", "ctt_nrm", "gpcm_grm", "grm_nrm", "gpcm_nrm")
key <- function(d) paste(d$table, d$item, sep = "\r")
pct <- function(x) stats::quantile(x, c(0.1, 0.25, 0.5, 0.75, 0.9), na.rm = TRUE)

# ======================= the S4 results in the Phase 4 layout ===========================
man <- utils::read.csv(P4_MANIFEST, stringsAsFactors = FALSE); man <- man[man$include, ]
st4 <- utils::read.csv(file.path(D, "s4_status.csv"), stringsAsFactors = FALSE)
t4 <- utils::read.csv(file.path(D, "s4_tables.csv"), stringsAsFactors = FALSE)
v4 <- utils::read.csv(file.path(D, "s4_values.csv"), stringsAsFactors = FALSE)
cvf <- utils::read.csv(file.path(D, "s4_cv_fits.csv"), stringsAsFactors = FALSE)
fuf <- utils::read.csv(file.path(D, "s4_full_fits.csv"), stringsAsFactors = FALSE)
mg <- utils::read.csv(file.path(D, "s4_merge.csv"), stringsAsFactors = FALSE)
it0 <- readRDS(file.path(D, "s4_items.rds"))
cp <- readRDS(file.path(D, "s4_components.rds"))
bd <- readRDS(file.path(D, "s4_boundaries.rds"))
fi <- readRDS(file.path(D, "s4_fold_items.rds"))

# items: polytomous items, pooled values, merge record, sign rule, boundary flags
it <- it0[it0$polytomous %in% TRUE, ]
for (cn in CMP) for (ix in c("c1", "c2", "t")) if (!paste0(cn, "_", ix) %in% names(it)) it[[paste0(cn, "_", ix)]] <- NA_real_
it$cat_freq <- it$counts_after
cnt <- lapply(strsplit(it$cat_freq, "/"), as.numeric)
it$min_cat <- vapply(cnt, min, 0); it$min_prop <- it$min_cat / vapply(cnt, sum, 0)
it$mean_cat_std <- vapply(cnt, function(f) { K <- length(f); (sum((0:(K - 1)) * f) / sum(f) - (K - 1) / 2) / ((K - 1) / 2) }, 0)
it$mean_abs_cat_std <- abs(it$mean_cat_std)
it$merged_item <- !is.na(it$merged) & it$merged != ""
g <- cp[cp$comparison == "ctt_grm" & cp$weight > 0, ]
g$mp <- pmin(g$indicator_prev, 1 - g$indicator_prev)
wm <- function(d) sum(d$weight * d$mp) / sum(d$weight)
w5 <- do.call(rbind, lapply(split(g, key(g)), function(d) data.frame(k = key(d)[1],
  wmp_pairs = wm(d[d$component_type == "pair", ]), wmp_thresholds = wm(d[d$component_type == "threshold", ]))))
it <- cbind(it, w5[match(key(it), w5$k), c("wmp_pairs", "wmp_thresholds")])
it$sign_rule_pred <- sign(it$wmp_pairs - it$wmp_thresholds)
it$sign_obs <- sign(it$ctt_grm_c1 - it$ctt_grm_t)
gb <- bd[bd$model == "grm", ]; nb <- bd[bd$model == "nrm", ]
it$neg_boundary_grm <- as.logical(tapply(gb$hi < 0, key(gb), any)[key(it)])
it$weak_boundary_nrm <- as.logical(tapply(nb$lo <= 0 & nb$hi >= 0, key(nb), any)[key(it)])
wcsv(it, D, "phase4_items.csv")

# tables: package-default table values (polytomous items), fits, descriptives
vp <- v4[v4$scope == "poly", ]; va <- v4[v4$scope == "all", ]
tb <- t4
for (cn in CMP) for (ix in c("c", "t")) {
  nm <- paste0("mean_", cn, "_", if (ix == "c") "c1" else "t")
  tb[[nm]] <- vp$mean[match(paste(tb$table, cn, ix), paste(vp$table, vp$comparison, vp$type))]
  tb[[paste0(nm, "_all")]] <- va$mean[match(paste(tb$table, cn, ix), paste(va$table, va$comparison, va$type))]
  tb[[paste0("fold_sd_", cn, "_", ix)]] <- vp$sd[match(paste(tb$table, cn, ix), paste(vp$table, vp$comparison, vp$type))]
}
# item means of the pooled out-of-fold values, weighted by held-out responses (the pooled estimator of S2)
pm <- function(d, col) { ok <- is.finite(d[[col]]); if (!any(ok)) NA_real_ else sum(d$n_oof[ok] * d[[col]][ok]) / sum(d$n_oof[ok]) }
for (cn in CMP) for (ix in c("c1", "t")) {
  col <- paste0(cn, "_", ix)
  s <- vapply(split(it, it$table), pm, 0, col = col)
  tb[[paste0("pooled_", col)]] <- unname(s[tb$table])
}
okf <- aggregate(cbind(ok = is.na(error)) ~ table + model, cvf, sum)
for (m in c("grm", "gpcm", "nrm")) tb[[paste0("n_folds_ok_", m)]] <- okf$ok[match(paste(tb$table, m), paste(okf$table, okf$model))]
tb <- merge(tb, man[, c("table", "response_rate", "n_raw")], by = "table", all.x = TRUE)
tb$n_subsampled <- ifelse(tb$n_raw > P4_MAX_N, P4_MAX_N, NA)
tb$n_fits_nonconverged <- tb$n_fold_nonconverged + vapply(tb$table, function(t) sum(fuf$ok[fuf$table == t] & !fuf$converged[fuf$table == t] %in% TRUE), 0L)
tb$overfit_t <- vapply(split(it, it$table), function(d) mean(d$overfit_t, na.rm = TRUE), 0)[tb$table]
tb$overfit_c1 <- vapply(split(it, it$table), function(d) mean(d$overfit_c1, na.rm = TRUE), 0)[tb$table]
wcsv(tb, D, "phase4_tables.csv")
fits <- rbind(data.frame(table = cvf$table, scope = paste0("fold", cvf$fold), model = cvf$model, ok = is.na(cvf$error),
                         converged = cvf$converged, iterations = cvf$iterations, refit = cvf$refit),
              data.frame(table = fuf$table, scope = "full", model = fuf$model, ok = fuf$ok, converged = fuf$converged,
                         iterations = fuf$iterations, refit = FALSE))
wcsv(fits, D, "phase4_fits.csv")
wcsv(bd, D, "phase4_boundaries.csv")
saveRDS(cp, file.path(D, "phase4_components.rds"))
invisible(file.copy(file.path(P4_ROOT, "report_v3", "inputs", "phase4_funnel.csv"), file.path(D, "phase4_funnel.csv"), overwrite = TRUE))

usable <- tb$table[tb$n_folds_ok_grm >= 3 & is.finite(tb$mean_ctt_grm_c1)]
tbu <- tb[tb$table %in% usable, ]; itu <- it[it$table %in% usable, ]
bdu <- bd[bd$table %in% usable & paste(bd$table, bd$item) %in% paste(itu$table, itu$item), ]
fitsu <- fits[fits$table %in% usable, ]

# ======================= counts on the full set (S5: "all counts on usable tables") ======
counts <- data.frame(
  quantity = c("tables included", "tables done in S4", "tables usable", "polytomous items (usable tables)",
               "items merged (usable tables)", "items made dichotomous", "items dropped", "responses recoded",
               "responses (all items)", "model fits", "fits failed", "fits not converged (cycle cap)", "fold fits refitted (D7)",
               "tables with any fit not converged", "tables with items renamed (1..J)", "tables subsampled to 10,000"),
  value = c(nrow(man), nrow(t4), nrow(tbu), nrow(itu),
            sum(mg$merged != "" & mg$table %in% usable), sum(mg$dichotomized & mg$table %in% usable), sum(mg$dropped & mg$table %in% usable),
            sum(mg$n_recoded[mg$table %in% usable]), sum(mg$n[mg$table %in% usable]),
            nrow(fitsu), sum(!fitsu$ok), sum(fitsu$ok & !fitsu$converged %in% TRUE), sum(fitsu$refit),
            length(unique(fitsu$table[fitsu$ok & !fitsu$converged %in% TRUE])), sum(tbu$items_renamed %in% TRUE),
            sum(!is.na(tbu$n_subsampled))))
desc <- do.call(rbind, lapply(c("N", "J", "J_poly", "mean_K", "response_rate"), function(v)
  data.frame(quantity = v, median = stats::median(tbu[[v]], na.rm = TRUE), q10 = stats::quantile(tbu[[v]], 0.1, na.rm = TRUE),
             q90 = stats::quantile(tbu[[v]], 0.9, na.rm = TRUE), row.names = NULL)))
wcsv(counts, TB, "s5_counts.csv"); wcsv(desc, TB, "s5_descriptives.csv")

# ======================= headline values (Section 6) ===================================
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
hl <- head6(tbu)
wcsv(data.frame(quantity = names(hl), value = unname(hl)), TB, "s5_headline.csv")

# non-convergence sensitivity (Phase 5 Part 5), bootstrap SE over tables
nc_tabs <- unique(fitsu$table[fitsu$ok & !fitsu$converged %in% TRUE])
set.seed(5)
hq <- c("median_ctt_grm_c1", "median_ctt_grm_t", "share_dBIC_gt10", "share_dBIC_gt10_gain_lt1", "share_grm_nrm_t_pos",
        "share_grm_nrm_t_pos_above_N3000", "median_gpcm_grm_t", "median_gpcm_grm_c1")
boot <- replicate(1000, head6(tbu[sample.int(nrow(tbu), replace = TRUE), ])[hq])
drop <- head6(tbu[!tbu$table %in% nc_tabs, ])[hq]
sens <- data.frame(quantity = hq, all_tables = hl[hq], without_nonconverged = drop, difference = drop - hl[hq],
                   bootstrap_se = apply(boot, 1, stats::sd))
sens$difference_in_se <- sens$difference / sens$bootstrap_se
wcsv(sens, P5, "nonconvergence_sensitivity.csv"); wcsv(cbind(tables_dropped = length(nc_tabs), sens), TB, "s5_nonconvergence.csv")

# headline values with merged items excluded (sparse-category sensitivity): the package
# default recomputed from the fold-item values without the merged items
mk <- paste(itu$table, itu$item)[itu$merged_item]
fiu <- fi[fi$table %in% usable & fi$K > 2, ]
fold_mean <- function(d) {
  f <- do.call(rbind, lapply(split(d, list(d$table, d$comparison, d$type, d$fold), drop = TRUE), function(x) {
    ok <- is.finite(x$value) & x$n > 0
    data.frame(table = x$table[1], comparison = x$comparison[1], type = x$type[1], fold = x$fold[1],
               value = if (any(ok)) sum(x$n[ok] * x$value[ok]) / sum(x$n[ok]) else NA_real_)
  }))
  aggregate(value ~ table + comparison + type, f, mean)
}
# check: with no item excluded the recomputation must reproduce the package default
chk <- fold_mean(fiu[fiu$comparison == "ctt_grm", ])
dchk <- max(abs(chk$value - vp$mean[match(paste(chk$table, chk$comparison, chk$type), paste(vp$table, vp$comparison, vp$type))]), na.rm = TRUE)
if (dchk > 1e-10) stop("fold-item recomputation does not reproduce the table values (max difference ", dchk, ")")
message(sprintf("fold-item recomputation reproduces the package default to %.1e", dchk))
nm_vals <- fold_mean(fiu[!paste(fiu$table, fiu$item) %in% mk & fiu$comparison %in% c("ctt_grm", "gpcm_grm", "grm_nrm"), ])
tbx <- tbu
for (cn in c("ctt_grm", "gpcm_grm", "grm_nrm")) for (ix in c("c", "t")) {
  nm <- paste0("mean_", cn, "_", if (ix == "c") "c1" else "t")
  tbx[[nm]] <- nm_vals$value[match(paste(tbx$table, cn, ix), paste(nm_vals$table, nm_vals$comparison, nm_vals$type))]
}
hx <- head6(tbx)
mex <- data.frame(quantity = names(hl), all_items = hl, merged_items_excluded = hx[names(hl)], difference = hx[names(hl)] - hl,
                  tables_with_merged_items = length(unique(itu$table[itu$merged_item])), items_excluded = length(mk))
wcsv(mex, TB, "s5_merged_excluded.csv")

# default against pooled, per table, and the relative difference by N
dp <- data.frame(table = tbu$table, N = tbu$N, J_poly = tbu$J_poly,
                 default_t = tbu$mean_ctt_grm_t, pooled_t = tbu$pooled_ctt_grm_t, default_c = tbu$mean_ctt_grm_c1, pooled_c = tbu$pooled_ctt_grm_c1)
dp$rel_t <- (dp$default_t - dp$pooled_t) / dp$pooled_t; dp$rel_c <- (dp$default_c - dp$pooled_c) / dp$pooled_c
wcsv(dp, TB, "s5_default_vs_pooled.csv")
dp$N_bin <- cut(dp$N, c(0, 750, 1000, 2000, 5000, Inf), c("500-749", "750-999", "1,000-1,999", "2,000-4,999", "5,000-10,000"), right = FALSE)
dpn <- do.call(rbind, lapply(c("t", "c"), function(ix) do.call(rbind, lapply(split(dp, dp$N_bin, drop = TRUE), function(d) {
  q <- pct(d[[paste0("rel_", ix)]])
  data.frame(index = c(t = "omega_t", c = "omega_c")[[ix]], N_bin = d$N_bin[1], tables = nrow(d),
             q10 = q[[1]], q25 = q[[2]], median = q[[3]], q75 = q[[4]], q90 = q[[5]],
             share_abs_gt_5pct = mean(abs(d[[paste0("rel_", ix)]]) > 0.05, na.rm = TRUE))
}))))
wcsv(dpn, TB, "s5_default_vs_pooled_by_N.csv")

# table-level IMV(CTT, GRM) against the number of polytomous items
jb <- cut(tbu$J_poly, c(0, 5, 10, 20, 50, Inf), c("5", "6-10", "11-20", "21-50", "more than 50"))
byJ <- do.call(rbind, lapply(c("t", "c1"), function(ix) do.call(rbind, lapply(split(tbu, jb), function(d) {
  v <- d[[paste0("mean_ctt_grm_", ix)]]; q <- pct(v)
  data.frame(index = c(t = "omega_t", c1 = "omega_c")[[ix]], J_bin = jb[match(d$table[1], tbu$table)], tables = nrow(d),
             q25 = q[[2]], median = q[[3]], q75 = q[[4]],
             median_N = stats::median(d$N), median_K = stats::median(d$mean_K))
}))))
byJ$spearman_with_J <- c(stats::cor(tbu$mean_ctt_grm_t, tbu$J_poly, method = "spearman", use = "complete.obs"),
                         stats::cor(tbu$mean_ctt_grm_c1, tbu$J_poly, method = "spearman", use = "complete.obs"))[match(byJ$index, c("omega_t", "omega_c"))]
wcsv(byJ, TB, "s5_imv_by_J.csv")
wcsv(tbu[, c("table", "N", "J_poly", "mean_K", "mean_ctt_grm_t", "mean_ctt_grm_c1")], TB, "s5_imv_vs_J_tables.csv")

# benchmark ratio against S2 GRM cells, both at the package default
w2 <- readRDS(file.path(D, "partA_replication_summary.rds"))
bench <- aggregate(cbind(sim_c1 = c1.ctt_true, sim_t = t.ctt_true) ~ N + J + K, w2[w2$dgm == "grm", ], mean)   # profiles averaged
benchp <- aggregate(cbind(sim_c1 = c1.ctt_true, sim_t = t.ctt_true) ~ N + J + K + profile, w2[w2$dgm == "grm", ], mean)
sk <- aggregate(mean_abs_cat_std ~ table, itu, mean)
mg2 <- readRDS(file.path(D, "s2_merge.rds"))
mg2$skew <- vapply(strsplit(mg2$counts_after, "/"), function(f) { f <- as.numeric(f); K <- length(f)
  abs((sum((0:(K - 1)) * f) / sum(f) - (K - 1) / 2) / ((K - 1) / 2)) }, 0)
cskew <- aggregate(skew ~ N + J + K + profile, mg2[mg2$dgm == "grm", ], mean)
benchp <- merge(benchp, cskew, by = c("N", "J", "K", "profile"))
near <- do.call(rbind, lapply(seq_len(nrow(tbu)), function(i) {
  x <- tbu[i, ]
  d3 <- (log(bench$N) - log(x$N))^2 + (log(bench$J) - log(x$J_poly))^2 + ((bench$K - x$mean_K) / 2)^2
  b <- bench[which.min(d3), ]
  s <- sk$mean_abs_cat_std[sk$table == x$table]
  d4 <- (log(benchp$N) - log(x$N))^2 + (log(benchp$J) - log(x$J_poly))^2 + ((benchp$K - x$mean_K) / 2)^2 + ((benchp$skew - s) / 0.25)^2
  b4 <- benchp[which.min(d4), ]
  data.frame(table = x$table, N = x$N, J_poly = x$J_poly, mean_K = x$mean_K,
             cell = sprintf("N=%d J=%d K=%d", b$N, b$J, b$K), emp_t = x$mean_ctt_grm_t, sim_t = b$sim_t, ratio_t = x$mean_ctt_grm_t / b$sim_t,
             emp_c1 = x$mean_ctt_grm_c1, sim_c1 = b$sim_c1, ratio_c1 = x$mean_ctt_grm_c1 / b$sim_c1,
             cell_with_skew = sprintf("N=%d J=%d K=%d %s", b4$N, b4$J, b4$K, b4$profile),
             ratio_t_with_skew = x$mean_ctt_grm_t / b4$sim_t, ratio_c1_with_skew = x$mean_ctt_grm_c1 / b4$sim_c1)
}))
wcsv(near, TB, "s5_benchmark_ratio_tables.csv")
br <- do.call(rbind, lapply(c("ratio_t", "ratio_c1", "ratio_t_with_skew", "ratio_c1_with_skew"), function(v) {
  q <- pct(near[[v]]); data.frame(ratio = v, tables = sum(is.finite(near[[v]])), q25 = q[[2]], median = q[[3]], q75 = q[[4]])
}))
br$match <- ifelse(grepl("with_skew", br$ratio), "N, J, K and skewness (as before)", "N, J and K (profiles averaged)")
wcsv(br, TB, "s5_benchmark_ratio.csv")

# ======================= Part 1: boundary filter and exemplars ==========================
nk <- t(mapply(function(k, kk) { c(cnt[[kk]][k + 1], cnt[[kk]][k + 2]) }, bdu$k, match(key(bdu), key(it))))
bdu$n_k <- nk[, 1]; bdu$n_kp <- nk[, 2]; bdu$n_min <- pmin(bdu$n_k, bdu$n_kp)
bdu$K <- it$K[match(key(bdu), key(it))]
item_flags <- function(thr) {
  ok <- bdu$n_min >= thr
  g <- bdu[bdu$model == "grm" & ok, ]; n <- bdu[bdu$model == "nrm" & ok, ]
  neg <- tapply(g$hi < 0, key(g), any); weak <- tapply(n$imv < 0.01, key(n), any)
  data.frame(key = key(itu), neg = unname(neg[key(itu)]), weak = unname(weak[key(itu)]))
}
flag_rates <- do.call(rbind, lapply(c(0, 20, 30, 50), function(thr) {
  f <- item_flags(thr); g <- bdu[bdu$model == "grm", ]
  data.frame(min_count_threshold = thr, boundaries_excluded = mean(g$n_min < thr), items_without_usable_boundary = mean(is.na(f$neg)),
             neg_boundary_grm = mean(f$neg %in% TRUE), weak_nrm = mean(f$weak %in% TRUE),
             neg_with_index5_negative = mean(itu$index5[f$neg %in% TRUE] < 0, na.rm = TRUE))
}))
wcsv(flag_rates, TB, "s5_flag_rates.csv")
excl_K <- aggregate(cbind(excluded = n_min < 30) ~ K, bdu[bdu$model == "grm", ], mean)
wcsv(excl_K, TB, "s5_boundaries_excluded_by_K.csv")
q1 <- function(okv) unname(stats::quantile(bdu$imv[bdu$model == "nrm" & (bdu$n_min >= 30) == okv], 0.01, na.rm = TRUE))
wcsv(data.frame(boundaries = c("excluded (n_min < 30)", "retained"), nrm_imv_q01 = c(q1(FALSE), q1(TRUE))), TB, "s5_boundary_q01.csv")
wcsv(bdu[, c("table", "item", "model", "K", "k", "kp", "imv", "lo", "hi", "n_k", "n_kp", "n_min")], P5, "boundaries_with_counts.csv")
bok <- bdu[bdu$n_min >= 30, ]
prof <- function(tbl, itm, m) {
  d <- bdu[bdu$table == tbl & bdu$item == itm & bdu$model == m, ]; d <- d[order(d$k), ]
  paste(sprintf("%d|%d %s%.3f [%.3f, %.3f]", d$k, d$kp, ifelse(d$n_min < 30, "*", ""), d$imv, d$lo, d$hi), collapse = "; ")
}
exemplar_row <- function(tbl, itm, why) {
  r <- itu[itu$table == tbl & itu$item == itm, ]
  data.frame(why = why, table = tbl, item = itm, K = r$K, category_freq = r$cat_freq,
             GRM_boundaries = prof(tbl, itm, "grm"), NRM_boundaries = prof(tbl, itm, "nrm"),
             index5 = round(r$index5, 3), ctt_grm_c1 = round(r$ctt_grm_c1, 3), ctt_grm_t = round(r$ctt_grm_t, 3),
             grm_nrm_c1 = round(r$grm_nrm_c1, 4), grm_nrm_t = round(r$grm_nrm_t, 4))
}
gg <- bok[bok$model == "grm", ]
negmin <- aggregate(hi ~ table + item, gg, min); negmin <- negmin[negmin$hi < 0, ]
negmin <- negmin[order(negmin$hi), ][seq_len(min(3, nrow(negmin))), ]
nn <- bok[bok$model == "nrm", ]
weakc <- do.call(rbind, lapply(split(nn, key(nn)), function(d) {
  j <- which.min(d$imv); others <- d[-j, ]
  if (!nrow(others) || !all(others$lo > 0)) return(NULL)
  data.frame(table = d$table[1], item = d$item[1], imv = d$imv[j])
}))
weakc <- if (is.null(weakc)) NULL else weakc[order(weakc$imv), ][seq_len(min(3, nrow(weakc))), ]
ex <- rbind(do.call(rbind, lapply(seq_len(nrow(negmin)), function(i) exemplar_row(negmin$table[i], negmin$item[i], "GRM boundary furthest below 0"))),
            if (!is.null(weakc)) do.call(rbind, lapply(seq_len(nrow(weakc)), function(i) exemplar_row(weakc$table[i], weakc$item[i], "weakest NRM boundary, others clearly positive"))))
sp_t <- "spain_2023_identity_centralism"; sp_i <- "escalacentralismo_6"
if (sp_t %in% itu$table) ex <- rbind(ex, exemplar_row(sp_t, sp_i, "candidate worked example"))
wcsv(ex, P5, "exemplars.csv"); wcsv(ex, TB, "s5_exemplars.csv")
if (sp_t %in% itu$table) {
  # the worked example: full-data GRM slopes (not stored by S4), after the sparse-category rule
  source(file.path(P4_ROOT, "R", "sparse_merge.R"))
  st <- readRDS(file.path(P4_DATA, paste0(sp_t, ".rds")))
  Xw <- apply_sparse_rule(st$X, st$items$K, 5)$X
  gfit <- fit_mirt(as.data.frame(Xw), "graded", P4_NCYCLES)
  a <- if (gfit$ok) vapply(colnames(Xw), function(nm) mirt::coef(gfit$model, IRTpars = TRUE)[[nm]][1, "a"], 0) else NA
  r <- itu[itu$table == sp_t & itu$item == sp_i, ]
  wcsv(data.frame(table = sp_t, item = sp_i, K = r$K, grm_slope = a[sp_i], other_slopes_min = min(a[names(a) != sp_i]),
                  other_slopes_max = max(a[names(a) != sp_i]), nrm_slopes = r$nrm_slopes, ctt_grm_c1 = r$ctt_grm_c1,
                  grm_nrm_c1 = r$grm_nrm_c1, index5 = r$index5), TB, "s5_worked_example.csv")
}

# ======================= Part 3: the sign rule by size of difference ====================
it3 <- itu[!is.na(itu$sign_rule_pred) & is.finite(itu$ctt_grm_c1) & is.finite(itu$ctt_grm_t), ]
it3$d1 <- it3$ctt_grm_c1 - it3$ctt_grm_t
bins <- c(0, 0.005, 0.01, 0.02, 0.05, Inf); bl <- c("< 0.005", "0.005-0.01", "0.01-0.02", "0.02-0.05", "> 0.05")
d3 <- it3[it3$d1 != 0, ]
d3$bin <- cut(abs(d3$d1), bins, bl, right = FALSE); d3$agree <- sign(d3$d1) == d3$sign_rule_pred
sb <- data.frame(bin = levels(d3$bin), items = as.integer(table(d3$bin)), agree = as.numeric(tapply(d3$agree, d3$bin, mean)))
sb <- rbind(sb, data.frame(bin = "all", items = nrow(d3), agree = mean(d3$agree)))
sb$table_weighted <- c(rep(NA, nrow(sb) - 1), mean(tapply(d3$agree, d3$table, mean)))
wcsv(sb, P5, "sign_rule_by_bin.csv"); wcsv(sb, TB, "s5_sign_rule_by_bin.csv")
d3$skew_bin <- cut(abs(d3$mean_cat_std), c(-Inf, 0.15, 0.35, Inf), c("near-symmetric", "moderate", "skewed"))
d3$sparse10 <- d3$min_cat < 10
dis <- d3[abs(d3$d1) > 0.01 & !d3$agree, ]; agr <- d3[abs(d3$d1) > 0.01 & d3$agree, ]
wcsv(data.frame(group = c("disagreements > 0.01", "agreements > 0.01"), items = c(nrow(dis), nrow(agr)),
                share_category_below_10 = c(mean(dis$sparse10), mean(agr$sparse10)),
                share_moderate_skew = c(mean(dis$skew_bin == "moderate"), mean(agr$skew_bin == "moderate"))), TB, "s5_sign_rule_disagreements.csv")
sk3 <- aggregate(d1 ~ K + skew_bin, d3[d3$K %in% 3:7, ], mean)
wcsv(sk3, TB, "s5_signK.csv")

# ======================= Part 4: Appendix B and fold-to-fold SDs ========================
ab <- do.call(rbind, lapply(CMP, function(p) {
  a <- itu[[paste0(p, "_c1")]]; b <- itu[[paste0(p, "_c2")]]; ok <- is.finite(a) & is.finite(b); a <- a[ok]; b <- b[ok]
  dis <- sign(a) != sign(b)
  data.frame(comparison = p, items = sum(ok), r = stats::cor(a, b), mad = mean(abs(a - b)), sign_disagreement = mean(dis),
             max_abs_among_disagreements = if (any(dis)) max(abs(a[dis])) else NA)
}))
wcsv(ab, TB, "s5_appendixB.csv")
wcsv(itu[, c("table", "item", "K", "ctt_grm_c1", "ctt_grm_c2", "min_cat", "min_prop", "n_oof", "cat_freq")], P5, "appendixB_items.csv")
fs <- aggregate(value ~ table + item + comparison + type, fi[fi$table %in% usable & fi$K > 2 & fi$comparison == "ctt_grm", ], stats::sd)
fsd <- data.frame(level = c("item", "item", "table", "table"), index = c("omega_c", "omega_t", "omega_c", "omega_t"),
                  median_fold_sd = c(stats::median(fs$value[fs$type == "c"], na.rm = TRUE), stats::median(fs$value[fs$type == "t"], na.rm = TRUE),
                                     stats::median(tbu$fold_sd_ctt_grm_c, na.rm = TRUE), stats::median(tbu$fold_sd_ctt_grm_t, na.rm = TRUE)),
                  q90_fold_sd = c(stats::quantile(fs$value[fs$type == "c"], 0.9, na.rm = TRUE), stats::quantile(fs$value[fs$type == "t"], 0.9, na.rm = TRUE),
                                  stats::quantile(tbu$fold_sd_ctt_grm_c, 0.9, na.rm = TRUE), stats::quantile(tbu$fold_sd_ctt_grm_t, 0.9, na.rm = TRUE)))
wcsv(fsd, TB, "s5_fold_sd.csv")

# ======================= Index 5 in data and its null (Phase 5 Part 2) ==================
i5 <- itu[is.finite(itu$index5), ]
i5k <- data.frame(K = sort(unique(i5$K)), share_negative = as.numeric(tapply(i5$index5 < 0, i5$K, mean)),
                  items = as.integer(table(i5$K)))
i5s <- data.frame(item_share = mean(i5$index5 < 0), table_weighted_share = mean(tapply(i5$index5 < 0, i5$table, mean)), items = nrow(i5))
wcsv(i5k, TB, "s5_index5_by_K.csv"); wcsv(i5s, TB, "s5_index5_share.csv")
if (!file.exists(file.path(TB, "index5_null_resim.csv"))) {
  message("Index 5 null: s4/null_resim.R has not finished; Part 2 skipped")
} else {
samp <- utils::read.csv(file.path(P4_ROOT, "report_v3", "inputs", "null_sample.csv"), stringsAsFactors = FALSE)
sims <- utils::read.csv(file.path(P4_ROOT, "report_v3", "inputs", "null_sims.csv"), stringsAsFactors = FALSE)
sims$item <- as.character(sims$item); samp$item <- as.character(samp$item)
rs <- utils::read.csv(file.path(TB, "index5_null_resim.csv"), stringsAsFactors = FALSE)
redo <- rs[grepl("re-simulated", rs$status), ]
newsims <- do.call(rbind, lapply(unique(redo$table), function(t) {
  r <- readRDS(file.path(P4_ROOT, "report_v3", "index5_null", paste0(t, ".rds")))$sims; cbind(table = t, r)
}))
# S4 renames items named 1..J to item_<name> (35 tables); the null sample and its
# simulations use the original names
ren <- t4$table[t4$items_renamed]
s4name <- function(t, i) ifelse(t %in% ren, paste0("item_", i), i)
samp$item <- s4name(samp$table, samp$item); sims$item <- s4name(sims$table, sims$item)
rs$item <- s4name(rs$table, rs$item); redo$item <- s4name(redo$table, redo$item)
newsims$item <- s4name(newsims$table, as.character(newsims$item))
drop_items <- paste(rs$table, rs$item)[!grepl("re-simulated", rs$status)]       # dropped or dichotomous after D4
sims <- sims[!paste(sims$table, sims$item) %in% c(paste(redo$table, redo$item), drop_items), c("table", "item", "index5")]
sims <- rbind(sims, newsims[, c("table", "item", "index5")])
per <- do.call(rbind, lapply(split(sims, paste(sims$table, sims$item, sep = "\r")), function(d) {
  v <- d$index5[is.finite(d$index5)]
  data.frame(table = d$table[1], item = d$item[1], n_sims = length(v), index5_null_share = mean(v < 0))
}))
per <- merge(per, itu[, c("table", "item", "K", "index5", "n_oof", "min_prop")], by = c("table", "item"))
names(per)[names(per) == "index5"] <- "index5_observed"
per$index5_percentile <- mapply(function(t, i, o) { v <- sims$index5[sims$table == t & sims$item == i]; v <- v[is.finite(v)]; mean(v <= o) },
                                per$table, per$item, per$index5_observed)
per$below_null_q05 <- per$index5_percentile < 0.05
# items whose full-data NRM failed have no observed Index 5 (goldberg_2018_eps_adjectives): kept in the
# item file, left out of the comparison by K
message(sprintf("Index 5 null: %d sampled items, %d without an observed Index 5 (full-data NRM failed)",
                nrow(per), sum(!is.finite(per$index5_observed))))
wcsv(per, P5, "index5_null_items.csv")
nK <- aggregate(item ~ table + K, itu, length); names(nK)[3] <- "n_items_K"
sK <- aggregate(item ~ table + K, per, length); names(sK)[3] <- "n_sampled_K"
per <- merge(merge(per, nK, by = c("table", "K")), sK, by = c("table", "K")); per$w_item <- per$n_items_K / per$n_sampled_K
irw_K <- tapply(itu$index5 < 0, itu$K, mean, na.rm = TRUE)
set.seed(52)
byK <- do.call(rbind, lapply(split(per[is.finite(per$index5_observed), ], per$K[is.finite(per$index5_observed)]), function(d) {
  ex <- function(z) mean(z$index5_observed < 0) - mean(z$index5_null_share)
  bs <- replicate(2000, ex(d[sample.int(nrow(d), replace = TRUE), ]))
  data.frame(K = d$K[1], items = nrow(d), observed_share = mean(d$index5_observed < 0), null_share = mean(d$index5_null_share),
             excess = ex(d), excess_lo = unname(stats::quantile(bs, 0.025)), excess_hi = unname(stats::quantile(bs, 0.975)),
             item_level_excess_rate = mean(d$below_null_q05),
             excess_w = stats::weighted.mean(d$index5_observed < 0, d$w_item) - stats::weighted.mean(d$index5_null_share, d$w_item),
             irw_observed_share_all_items = unname(irw_K[as.character(d$K[1])]))
}))
wcsv(byK, P5, "index5_excess_by_K.csv"); wcsv(byK, TB, "s5_index5_null_by_K.csv")
per$neg_count <- round(per$index5_null_share * per$n_sims)
gm <- stats::glm(cbind(neg_count, n_sims - neg_count) ~ K + log(n_oof) + log(min_prop), family = stats::binomial, data = per[per$min_prop > 0, ])
cf <- stats::coef(gm)
n_for <- function(K, mp, p) exp((stats::qlogis(p) - cf[1] - cf[2] * K - cf[4] * log(mp)) / cf[3])
rule <- do.call(rbind, lapply(c(0.10, 0.05, 0.01), function(mp) data.frame(smallest_category_share = mp, K = sort(unique(per$K)),
  n = round(vapply(sort(unique(per$K)), n_for, 0, mp = mp, p = 0.10)))))
rule <- reshape(rule, idvar = "K", timevar = "smallest_category_share", direction = "wide")
names(rule) <- sub("^n\\.", "smallest category ", names(rule))
wcsv(rule, P5, "index5_rule_of_thumb.csv"); wcsv(rule, TB, "s5_index5_rule_of_thumb.csv")
# the regression uses the null share only; the share below an item's own null needs its observed Index 5
wcsv(data.frame(term = names(cf), estimate = unname(cf), items = stats::nobs(gm),
                items_with_observed = sum(is.finite(per$index5_observed)),
                share_below_own_null_q05 = mean(per$below_null_q05[is.finite(per$index5_observed)])),
     TB, "s5_index5_null_glm.csv")
}
# ======================= Section 6 headline values without non-converged tables ==========
# Every headline quantity, recomputed without the tables with a fit at the
# 2,000-cycle cap (the same tables as nc_tabs), with a bootstrap SE over tables. Counts of
# tables are listed but not compared. s5_nonconvergence.csv (Appendix C) is unchanged.
i5t <- i5[, c("table", "index5")]; srt <- d3[, c("table", "agree")]
nr <- near[, c("table", "ratio_t", "ratio_c1")]
all6 <- function(tabs) {
  t1 <- tbu[tbu$table %in% tabs, ]; a <- i5t[i5t$table %in% tabs, ]; g <- srt[srt$table %in% tabs, ]; b <- nr[nr$table %in% tabs, ]
  c(head6(t1), median_ratio_t = stats::median(b$ratio_t, na.rm = TRUE), median_ratio_c1 = stats::median(b$ratio_c1, na.rm = TRUE),
    index5_item_share = mean(a$index5 < 0), index5_table_weighted_share = mean(tapply(a$index5 < 0, a$table, mean)),
    sign_rule_agree = mean(g$agree), sign_rule_agree_table_weighted = mean(tapply(g$agree, g$table, mean)))
}
# bootstrap over tables: each draw of a table gets its own label, so a table drawn
# twice counts twice, also in the table-weighted shares
dl6 <- list(t = tbu, a = i5t, g = srt, b = nr)
ix6 <- lapply(dl6, function(d) split(seq_len(nrow(d)), factor(d$table, levels = tbu$table)))
all6_boot <- function(tabs) {
  get <- function(n) {
    r <- ix6[[n]][tabs]; d <- dl6[[n]][unlist(r), , drop = FALSE]
    d$table <- rep(seq_along(tabs), lengths(r)); d
  }
  t1 <- get("t"); a <- get("a"); g <- get("g"); b <- get("b")
  c(head6(t1), median_ratio_t = stats::median(b$ratio_t, na.rm = TRUE), median_ratio_c1 = stats::median(b$ratio_c1, na.rm = TRUE),
    index5_item_share = mean(a$index5 < 0), index5_table_weighted_share = mean(tapply(a$index5 < 0, a$table, mean)),
    sign_rule_agree = mean(g$agree), sign_rule_agree_table_weighted = mean(tapply(g$agree, g$table, mean)))
}
v_all <- all6(tbu$table); v_conv <- all6(setdiff(tbu$table, nc_tabs))
set.seed(6)
bs6 <- replicate(500, all6_boot(sample(tbu$table, replace = TRUE)))
ns <- data.frame(quantity = names(v_all), all_tables = unname(v_all), without_cap_tables = unname(v_conv),
                 difference = unname(v_conv - v_all), bootstrap_se = apply(bs6, 1, stats::sd, na.rm = TRUE))
ns$difference_in_se <- ifelse(grepl("^tables_", ns$quantity), NA, ns$difference / ns$bootstrap_se)
ns$difference[grepl("^tables_", ns$quantity)] <- NA
wcsv(cbind(tables_all = nrow(tbu), tables_dropped = length(intersect(nc_tabs, tbu$table)), ns), TB, "s5_nonconvergence_all.csv")

message(sprintf("S5: %d usable tables, %d polytomous items; written to %s and %s", nrow(tbu), nrow(itu), D, TB))
