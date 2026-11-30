# analyze.R -- tables from the collected S2 and S3 results.
#
# Usage: Rscript s23/analyze.R [--data report_v3/data] [--out report_v3/tables] [--old report]
# Reads partA_replication_summary.rds, s2_estimates.rds, s2_merge.rds,
# partB_items.rds (s23/collect.R) and writes to --out:
#   s2_eval_scheme.csv        evaluation-scheme table (scope "S2"): IMV(CTT, true
#                             model), both indices, by N, K and profile (pooled
#                             over generating model and J): mean of the default,
#                             pooled and parallel estimators, the default's
#                             differences from the other two (absolute and
#                             relative) and Monte Carlo SEs (paired)
#   s2_eval_scheme_cells.csv  the same for every one of the 96 design cells, with
#                             the S4 gate flag (N >= 500, |relative difference
#                             from the parallel draw| > 5%)
#   s2_merge_sensitivity.csv  GPCM-generated data: IMV(wrong, true) and the
#                             selection shares of Table 3, on all replications
#                             and on those with no merged item (decision of 12
#                             November)
#   p3b_detection.csv         Part B detection (as phase3/analyze_B.R), thresholds
#                             re-derived from the new clean items at N = 1,000
#   s3_planted_survival.csv   share of target items whose planted departure was
#                             merged away, by departure and N, and detection on
#                             surviving targets
#   compare_old_new.csv       Tables 2, 3, S2, S3 and Figures 4-6: new values beside
#                             the values behind the current manuscript (--old)

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), ".."))
DATA <- file.path(root, opt("data", "report_v3/data"))
OUT <- file.path(root, opt("out", "report_v3/tables"))
OLD <- file.path(root, opt("old", "report"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
se <- function(x) stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))

# ---- evaluation scheme ---------------------------------------------------------------
w <- readRDS(file.path(DATA, "partA_replication_summary.rds"))
eval_tab <- function(by) {
  do.call(rbind, lapply(c("t", "c1"), function(ix) {
    d <- data.frame(w[, by, drop = FALSE], def = w[[paste0(ix, ".ctt_true")]], pool = w[[paste0(ix, ".ctt_true.pooled")]],
                    par = w[[paste0(ix, ".ctt_true.parallel")]])
    do.call(rbind, lapply(split(d, d[, by], drop = TRUE), function(x) {
      dp <- x$def - x$pool; dr <- x$def - x$par
      data.frame(x[1, by, drop = FALSE], index = c(t = "omega_t", c1 = "omega_c")[[ix]], reps = nrow(x),
                 default = mean(x$def), se_default = se(x$def), pooled = mean(x$pool), se_pooled = se(x$pool),
                 parallel = mean(x$par), se_parallel = se(x$par),
                 diff_pooled = mean(dp), se_diff_pooled = se(dp), rel_diff_pooled = mean(dp) / mean(x$pool),
                 diff_parallel = mean(dr), se_diff_parallel = se(dr), rel_diff_parallel = mean(dr) / mean(x$par),
                 row.names = NULL)
    }))
  }))
}
ev <- eval_tab(c("N", "K", "profile"))
ev <- ev[order(ev$index, ev$K, ev$profile, ev$N), ]
utils::write.csv(ev, file.path(OUT, "s2_eval_scheme.csv"), row.names = FALSE)
evc <- eval_tab(c("cell", "dgm", "N", "J", "K", "profile"))
evc$gate <- evc$N >= 500 & abs(evc$rel_diff_parallel) > 0.05
evc <- evc[order(evc$index, evc$cell), ]
utils::write.csv(evc, file.path(OUT, "s2_eval_scheme_cells.csv"), row.names = FALSE)
g1 <- ev[ev$N >= 500 & abs(ev$rel_diff_parallel) > 0.05, ]
message(sprintf("S4 gate: %d of %d (N, K, profile) rows with N >= 500 exceed 5%% relative difference from the parallel draw; %d of %d design cells",
                nrow(g1), sum(ev$N >= 500), sum(evc$gate), sum(evc$N >= 500)))

# ---- merge sensitivity (GPCM-generated data) -------------------------------------------
sel_stats <- function(x) data.frame(reps = nrow(x),
  wrong_true_t = mean(x$t.wrong_true), wrong_true_c = mean(x$c1.wrong_true),
  bic = mean(abs(x$dBIC) > 10, na.rm = TRUE), aic = mean(abs(x$dAIC) > 4, na.rm = TRUE),
  vuong = mean(x$vuong_p < 0.05, na.rm = TRUE), imv_pos = mean(x$t.wrong_true > 0),
  bic_small = mean(abs(x$dBIC) > 10 & 1000 * x$t.wrong_true < 1, na.rm = TRUE), med_nrm = stats::median(x$t.true_nrm))
gp <- w[w$dgm == "gpcm", ]
ms <- do.call(rbind, lapply(sort(unique(gp$N)), function(n) rbind(
  cbind(N = n, subset = "all", sel_stats(gp[gp$N == n, ])),
  cbind(N = n, subset = "no merged item", sel_stats(gp[gp$N == n & !gp$any_merged, ])))))
utils::write.csv(ms, file.path(OUT, "s2_merge_sensitivity.csv"), row.names = FALSE)

# ---- Part B detection (phase3/analyze_B.R, re-derived thresholds) -----------------------
B <- readRDS(file.path(DATA, "partB_items.rds"))
adj_n <- c("sep_nrm_01", "sep_nrm_12", "sep_nrm_23", "sep_nrm_34"); adj_g <- sub("nrm", "grm", adj_n)
mscore <- function(v) { v <- v[!is.na(v)]; stats::median(v) / 3 - min(v) }
B$minadj_score_nrm <- apply(B[, adj_n], 1, mscore)
B$minadj_score_grm <- apply(B[, adj_g], 1, mscore)
score_defs <- list(
  "premium omega_c(1) (GRM -> NRM)" = function(d) d$premium_grm_c1,
  "premium omega_t (GRM -> NRM)" = function(d) d$premium_grm_t,
  "premium omega_c(1) (GPCM -> NRM)" = function(d) d$premium_gpcm_c1,
  "order recovery gap" = function(d) d$order_gap,
  "min adjacent (NRM profile)" = function(d) d$minadj_score_nrm,
  "min adjacent (GRM profile)" = function(d) d$minadj_score_grm,
  "Index 5 (negated)" = function(d) -d$index5,
  "Index 6 (negated)" = function(d) -d$index6)
clean1000 <- B[!B$target & B$N == 1000, ]
thr <- c(setNames(rep(0, 6), names(score_defs)[1:6]),
         "Index 5 (negated)" = unname(stats::quantile(-clean1000$index5, 0.95, na.rm = TRUE)),
         "Index 6 (negated)" = unname(stats::quantile(-clean1000$index6, 0.95, na.rm = TRUE)))
auc <- function(s_pos, s_neg) {
  s_pos <- s_pos[!is.na(s_pos)]; s_neg <- s_neg[!is.na(s_neg)]
  if (!length(s_pos) || !length(s_neg)) return(NA_real_)
  r <- rank(c(s_pos, s_neg))
  (sum(r[seq_along(s_pos)]) - length(s_pos) * (length(s_pos) + 1) / 2) / (length(s_pos) * length(s_neg))
}
detect <- function(B, targets) do.call(rbind, lapply(names(score_defs), function(q) {
  do.call(rbind, lapply(split(B, list(B$departure, B$N), drop = TRUE), function(d) {
    s <- score_defs[[q]](d); tg <- targets(d)
    data.frame(quantity = q, departure = d$departure[1], N = d$N[1], threshold = thr[[q]],
               TPR = mean(s[tg] > thr[[q]], na.rm = TRUE), FPR_clean = mean(s[!d$target] > thr[[q]], na.rm = TRUE),
               AUC = auc(s[tg], s[!d$target]))
  }))
}))
det <- detect(B, function(d) d$target)
utils::write.csv(det, file.path(OUT, "p3b_detection.csv"), row.names = FALSE)
surv <- detect(B[B$departure != "D0", ], function(d) d$target & d$planted_survived %in% TRUE)
lost <- aggregate(cbind(merged_away = !planted_survived) ~ departure + N, B[B$target & B$departure != "D0", ], mean)
ps <- merge(surv, lost, by = c("departure", "N"))
utils::write.csv(ps[order(ps$quantity, ps$departure, ps$N), ], file.path(OUT, "s3_planted_survival.csv"), row.names = FALSE)

# ---- new beside old: Tables 2, 3, S2, S3, Figures 4-6 -----------------------------------
oldw <- readRDS(file.path(OLD, "data", "partA_replication_summary.rds"))
cmp <- list()
add <- function(output, key, quantity, old, new, new_se = NA_real_)
  cmp[[length(cmp) + 1]] <<- data.frame(output = output, key = key, quantity = quantity, old = old, new = new, new_se = new_se,
                                         diff = new - old)
cellkey <- function(d) paste(d$dgm, paste0("K", d$K), d$profile, paste0("N", d$N), paste0("J", d$J))
qs <- c(t_ctt = "t.ctt_true", t_bar = "t.wrong_true", t_nrm = "t.true_nrm", t_oracle = "t.oracle", t_overfit = "t.overfit",
        c_ctt = "c1.ctt_true", c_bar = "c1.wrong_true", c_nrm = "c1.true_nrm")
for (ck in unique(cellkey(w))) {
  a <- oldw[cellkey(oldw) == ck, ]; b <- w[cellkey(w) == ck, ]
  out <- if (b$N[1] == 1000 && b$J[1] == 25) c("Table 2", "Table S2") else "Table S2"
  for (q in names(qs)) for (o in out) {
    if (o == "Table 2" && q %in% c("t_oracle", "t_overfit")) next
    add(o, ck, q, mean(a[[qs[[q]]]]), mean(b[[qs[[q]]]]), se(b[[qs[[q]]]]))
  }
}
for (dg in c("grm", "gpcm")) for (n in sort(unique(w$N))) {
  a <- oldw[oldw$dgm == dg & oldw$N == n, ]; b <- w[w$dgm == dg & w$N == n, ]
  k <- paste(dg, paste0("N", n))
  add("Table 3", k, "BIC decisive", mean(abs(a$dBIC) > 10, na.rm = TRUE), mean(abs(b$dBIC) > 10, na.rm = TRUE))
  add("Table 3", k, "AIC decisive", mean(abs(a$dAIC) > 4, na.rm = TRUE), mean(abs(b$dAIC) > 4, na.rm = TRUE))
  add("Table 3", k, "Vuong decisive", mean(a$vuong_p < 0.05, na.rm = TRUE), mean(b$vuong_p < 0.05, na.rm = TRUE))
  add("Table 3", k, "IMV(Mbar, M*) > 0", mean(a$t.wrong_true > 0), mean(b$t.wrong_true > 0))
  add("Table 3", k, "BIC decisive, gain < 1", mean(abs(a$dBIC) > 10 & 1000 * a$t.wrong_true < 1, na.rm = TRUE),
      mean(abs(b$dBIC) > 10 & 1000 * b$t.wrong_true < 1, na.rm = TRUE))
  add("Table 3", k, "median IMV(M*, NRM)", stats::median(a$t.true_nrm), stats::median(b$t.true_nrm))
  if (dg == "grm") add("Table 3", k, "LRT rejects", mean(a$lrt_p < 0.05, na.rm = TRUE), mean(b$lrt_p < 0.05, na.rm = TRUE))
  add("Figure 4", k, "share |dBIC| > 10 and gain < 1 (panel label)", mean(abs(a$dBIC) > 10 & 1000 * a$t.wrong_true < 1, na.rm = TRUE),
      mean(abs(b$dBIC) > 10 & 1000 * b$t.wrong_true < 1, na.rm = TRUE))
  add("Figure 4", k, "median gain per thousand", stats::median(1000 * a$t.wrong_true), stats::median(1000 * b$t.wrong_true))
}
for (K in sort(unique(w$K))) for (pr in c("symmetric", "skewed")) for (dg in c("grm", "gpcm")) {
  a <- oldw[oldw$K == K & oldw$profile == pr & oldw$dgm == dg, ]; b <- w[w$K == K & w$profile == pr & w$dgm == dg, ]
  add("Table S3", paste(dg, paste0("K", K), pr), "omega_c(1) - omega_t", mean(a$c1.ctt_true - a$t.ctt_true), mean(b$c1.ctt_true - b$t.ctt_true))
}
oldB <- readRDS(file.path(OLD, "data", "partB_items.rds"))
olddet <- utils::read.csv(file.path(OLD, "tables", "p3b_detection.csv"), stringsAsFactors = FALSE)
for (q in c("Index 5 (negated)", "Index 6 (negated)", "premium omega_c(1) (GRM -> NRM)")) for (dp in c("D1", "D2", "D3")) for (n in sort(unique(B$N))) {
  o <- olddet$TPR[olddet$quantity == q & olddet$departure == dp & olddet$N == n]
  v <- det$TPR[det$quantity == q & det$departure == dp & det$N == n]
  if (length(o) && length(v)) add("Figure 5", paste(dp, paste0("N", n)), paste("detection:", q), o, v)
}
oldbg <- readRDS(file.path(OLD, "data", "partB0_boot_grm.rds")); bg <- readRDS(file.path(DATA, "partB0_boot_grm.rds"))
for (dp in c("D1", "D2", "D3")) for (n in sort(unique(B$N))) {
  add("Figure 5", paste(dp, paste0("N", n)), "detection: negative GRM boundary (bootstrap)",
      mean(oldbg$hi[oldbg$item <= 3 & oldbg$departure == dp & oldbg$N == n] < 0),
      mean(bg$hi[bg$item <= 3 & bg$departure == dp & bg$N == n] < 0, na.rm = TRUE))
  weak <- function(d) mean(apply(d[, adj_n], 1, function(v) any(v < 0.01, na.rm = TRUE)))
  add("Figure 5", paste(dp, paste0("N", n)), "detection: weak NRM boundary (absolute)",
      weak(oldB[oldB$target & oldB$departure == dp & oldB$N == n, ]), weak(B[B$target & B$departure == dp & B$N == n, ]))
}
for (dp in c("D0", "D1", "D2", "D3")) for (m in c("grm", "nrm")) for (k in c("01", "12", "23", "34")) {
  v <- paste0("sep_", m, "_", k)
  a <- oldB[oldB$N == 2500 & oldB$target & oldB$departure == dp, v]; b <- B[B$N == 2500 & B$target & B$departure == dp, v]
  add("Figure 6", paste(dp, toupper(m)), paste("boundary", substr(k, 1, 1), "|", substr(k, 2, 2), "mean"), mean(a), mean(b, na.rm = TRUE), se(b))
}
cmp <- do.call(rbind, cmp)
utils::write.csv(cmp, file.path(OUT, "compare_old_new.csv"), row.names = FALSE)
message(sprintf("wrote %s: %d rows", file.path(OUT, "compare_old_new.csv"), nrow(cmp)))
