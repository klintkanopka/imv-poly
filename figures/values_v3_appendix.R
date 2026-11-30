# values_v3_appendix.R -- macros for the appendix, sourced by
# figures/values_v3.R after the close-out part. Uses val(), rd(), TB and root of
# values_v3.R; reads report_v3/data where a statistic has no table of its own.
#   Appendix (section 9): one- against two-stage omega_c in the IRW items, under
#     oracle predictions in S1 and in the sample-size study; the Index 5 null
#     regression and the full rule-of-thumb grid.
#   Sections 3 to 6: the IMV's selection accuracy, the Figure 5 detection rates,
#     the oracle bias of omega_t in E4, and the non-convergence sensitivity.
# The fold-to-fold SD of the two-stage form has no macro: S4 stores fold values
# of the package default (single-stage) form only.
DT <- file.path(root, "report_v3", "data")
nw <- c("100" = "OneHundred", "250" = "TwoHundredFifty", "500" = "FiveHundred", "1000" = "OneThousand", "2500" = "TwentyFiveHundred")

# ---- one- against two-stage omega_c, IMV(CTT, GRM), IRW items (s5/analyze.R) ---------------
ab <- utils::read.csv(file.path(DT, "phase5", "appendixB_items.csv"), stringsAsFactors = FALSE)
ab <- ab[is.finite(ab$ctt_grm_c1) & is.finite(ab$ctt_grm_c2), ]
ab$d <- abs(ab$ctt_grm_c2 - ab$ctt_grm_c1)
val(9, "vAppBItems", nrow(ab), "int", "report_v3/data/phase5/appendixB_items.csv", "ctt_grm_c1, ctt_grm_c2",
    "IRW items (usable tables, K > 2) with both forms of IMV(CTT, GRM) finite")
val(9, "vAppBAbsDiffMedian", stats::median(ab$d), "f4", "report_v3/data/phase5/appendixB_items.csv", "|ctt_grm_c2 - ctt_grm_c1|",
    "median absolute difference between the two-stage and the single-stage omega_c")
val(9, "vAppBAbsDiffMax", max(ab$d), "f3", "report_v3/data/phase5/appendixB_items.csv", "|ctt_grm_c2 - ctt_grm_c1|", "largest absolute difference")
val(9, "vAppBAbsDiffAboveOne", mean(ab$d > 0.01), "pct", "report_v3/data/phase5/appendixB_items.csv", "|ctt_grm_c2 - ctt_grm_c1| > 0.01",
    "share of items whose absolute difference exceeds 0.01")
val(9, "vAppBAbsDiffAboveTwo", mean(ab$d > 0.02), "pct1", "report_v3/data/phase5/appendixB_items.csv", "|ctt_grm_c2 - ctt_grm_c1| > 0.02",
    "share of items whose absolute difference exceeds 0.02")
sp <- ab[ab$min_prop > 0, ]
r2 <- summary(stats::lm(d ~ K + log(min_prop), data = sp))$r.squared
val(9, "vAppBRsq", r2, "f3", "report_v3/data/phase5/appendixB_items.csv", "K, min_prop",
    sprintf("R-squared of the absolute difference on K (linear) and log(min_prop), OLS, %d items with min_prop > 0", nrow(sp)))
sa <- rd("s5_appendixB.csv")
val(9, "vAppBSignDiffMin", min(sa$sign_disagreement), "pct1", "s5_appendixB.csv", "sign_disagreement",
    "smallest share of items whose sign differs between the two forms, over the six comparisons")
val(9, "vAppBSignDiffMax", max(sa$sign_disagreement), "pct1", "s5_appendixB.csv", "sign_disagreement",
    "largest such share over the six comparisons")

# ---- the two forms under oracle predictions, S1 (E2 grid) -----------------------------------
eo <- readRDS(file.path(DT, "e2_oracle.rds"))$items
eo$rel <- abs(eo$omega_c2 - eo$omega_c1) / eo$omega_c1
k3 <- eo$rel[eo$K == 3 & eo$c > 0]; k5 <- eo$rel[eo$K >= 5]
val(9, "vAppOracleFormsKThreeSkewMean", mean(k3), "pct1", "report_v3/data/e2_oracle.rds", "omega_c1, omega_c2 (K = 3, c > 0)",
    "mean |omega_c2 - omega_c1| / omega_c1 over the skewed three-category E2 items (c = 0.5 to 2.5, GRM and GPCM; 10 items)")
val(9, "vAppOracleFormsKThreeSkewMax", max(k3), "pct1", "report_v3/data/e2_oracle.rds", "omega_c1, omega_c2 (K = 3, c > 0)", "largest such relative difference")
val(9, "vAppOracleFormsKFivePlusMean", mean(k5), "pct1", "report_v3/data/e2_oracle.rds", "omega_c1, omega_c2 (K = 5, 7)",
    "mean relative difference over the E2 items with five or seven categories (all c, GRM and GPCM; 24 items)")
val(9, "vAppOracleFormsKFivePlusMax", max(k5), "pct1", "report_v3/data/e2_oracle.rds", "omega_c1, omega_c2 (K = 5, 7)", "largest such relative difference")

# ---- the two forms in the sample-size study, skewed item, fitted model (E4) ----------------
e4a <- rd("e4_summary.csv")
for (N in c(100, 500)) for (ix in c("omega_c(1)", "omega_c(2)")) {
  nm <- paste0("vAppSampleBias", if (ix == "omega_c(1)") "Single" else "Two", "Stage", nw[[as.character(N)]])
  val(9, nm, e4a$rel_bias[e4a$item == "grm_c1.5" & e4a$index == ix & e4a$condition == "fitted" & e4a$N == N], "pct1", "e4_summary.csv",
      sprintf("rel_bias (grm_c1.5, %s, fitted, N = %d)", ix, N), sprintf("relative bias of the %s form on the skewed item (c = 1.5), fitted GRM, N = %d",
      if (ix == "omega_c(1)") "single-stage" else "two-stage", N))
}

# ---- Index 5 null regression after the close-out re-simulation (s5/analyze.R) ---------------
ni <- utils::read.csv(file.path(DT, "phase5", "index5_null_items.csv"), stringsAsFactors = FALSE)
ni$neg_count <- round(ni$index5_null_share * ni$n_sims); ni <- ni[ni$min_prop > 0, ]
g1 <- stats::glm(cbind(neg_count, n_sims - neg_count) ~ K + log(n_oof) + log(min_prop), family = stats::binomial, data = ni)
g0 <- stats::update(g1, . ~ . - log(min_prop))
stored <- rd("s5_index5_null_glm.csv")
stopifnot(max(abs(stats::coef(g1) - stored$estimate[match(names(stats::coef(g1)), stored$term)])) < 1e-8, stats::nobs(g1) == stored$items[1])
zt <- summary(g1)$coefficients
for (tm in list(c("K", "K"), c("log(n_oof)", "LogN"), c("log(min_prop)", "LogMinProp"))) {
  val(9, paste0("vAppNullCoef", tm[2]), zt[tm[1], "Estimate"], "f2", "report_v3/data/phase5/index5_null_items.csv", tm[1],
      sprintf("binomial GLM of the null share of negative Index 5 on K, log(n_oof), log(min_prop): coefficient of %s (%d items)", tm[1], stats::nobs(g1)))
  val(9, paste0("vAppNullZ", tm[2]), zt[tm[1], "z value"], "f1", "report_v3/data/phase5/index5_null_items.csv", tm[1], "its z value")
}
val(9, "vAppNullDevWith", stats::deviance(g1), "f1", "report_v3/data/phase5/index5_null_items.csv", "residual deviance",
    sprintf("residual deviance with the sparsity term log(min_prop) (df %d)", stats::df.residual(g1)))
val(9, "vAppNullDevWithout", stats::deviance(g0), "f1", "report_v3/data/phase5/index5_null_items.csv", "residual deviance",
    sprintf("residual deviance without it (df %d)", stats::df.residual(g0)))

# ---- rule of thumb for Index 5, full grid ----------------------------------------------------
rule <- rd("s5_index5_rule_of_thumb.csv")
kw <- c("3" = "Three", "5" = "Five", "7" = "Seven", "10" = "Ten"); pw <- c("0.1" = "Ten", "0.05" = "Five", "0.01" = "One")
for (K in c(3, 5, 7, 10)) for (p in names(pw)) {
  nm <- paste0("vIrwRuleK", kw[[as.character(K)]], pw[[p]])
  if (nm %in% c("vIrwRuleKThreeTen", "vIrwRuleKFiveTen", "vIrwRuleKFiveOne")) next   # already in values_v3_s6.R
  col <- paste0("smallest.category.", p)
  val(9, nm, rule[[col]][rule$K == K], "int", "s5_index5_rule_of_thumb.csv", sprintf("smallest category %s (K = %d)", p, K),
      sprintf("responses for a null share of negative Index 5 below 10%%, K = %d, smallest category %s%%", K, format(100 * as.numeric(p))))
}

# ---- the IMV's selection accuracy, S2 ---------------------------------------------------------
sel <- rd("s2_selection.csv")
for (dg in c("grm", "gpcm")) for (N in c("250", "500", "1000", "2500"))
  val(4, paste0("vSelAcc", if (dg == "grm") "Grm" else "Gpcm", nw[[N]]), sel$imv_positive[sel$dgm == dg & sel$N == N & sel$J == "all"], "pct",
      "s2_selection.csv", sprintf("imv_positive (%s, N = %s)", dg, N), sprintf("share of replications with IMV(Mbar, M*) > 0 on omega_t, %s data, N = %s", toupper(dg), N))

# ---- detection rates behind Figure 5, S3 (as figures/fig_detection.R) ------------------------
det <- rd("p3b_detection.csv")
q <- c("Index 5 (negated)" = "IndexFive", "Index 6 (negated)" = "IndexSix", "premium omega_c(1) (GRM -> NRM)" = "PremC")
a <- det[det$quantity %in% names(q) & det$departure != "D0", ]
a <- data.frame(departure = a$departure, N = a$N, code = q[a$quantity], rate = a$TPR, src = "p3b_detection.csv", col = paste0("TPR (", a$quantity, ")"))
bg <- readRDS(file.path(DT, "partB0_boot_grm.rds")); bg <- bg[bg$item <= 3 & bg$departure != "D0", ]
b <- stats::aggregate(cbind(rate = hi < 0) ~ departure + N, bg, mean)
b <- data.frame(b[, c("departure", "N")], code = "NegBoundary", rate = b$rate, src = "report_v3/data/partB0_boot_grm.rds", col = "hi < 0, items 1-3")
B <- readRDS(file.path(DT, "partB_items.rds")); B <- B[B$target & B$departure != "D0", ]
B$weak <- apply(B[, c("sep_nrm_01", "sep_nrm_12", "sep_nrm_23", "sep_nrm_34")], 1, function(v) any(v < 0.01))
w <- stats::aggregate(cbind(rate = weak) ~ departure + N, B, mean)
w <- data.frame(w[, c("departure", "N")], code = "WeakNrm", rate = w$rate, src = "report_v3/data/partB_items.rds", col = "any sep_nrm < 0.01, targets")
dd <- rbind(a, b, w)
stopifnot(nrow(dd) == 60)
dn <- c(D1 = "DOne", D2 = "DTwo", D3 = "DThree")
for (i in seq_len(nrow(dd)))
  val(5, paste0("vDet", dd$code[i], dn[[dd$departure[i]]], "N", nw[[as.character(dd$N[i])]]), dd$rate[i], "pct", dd$src[i],
      sprintf("%s (%s, N = %s)", dd$col[i], dd$departure[i], format(dd$N[i], big.mark = ",")), "Figure 5: share of target items flagged")

# ---- oracle bias of omega_t in the sample-size study (E4) -------------------------------------
e4o <- e4a[e4a$item %in% c("grm_c0", "grm_c1.5") & e4a$index == "omega_t" & e4a$condition == "oracle", ]
val(3, "vSampleBiasTOracleSmall", max(e4o$rel_bias[e4o$N == 100]), "pct", "e4_summary.csv", "rel_bias (omega_t, oracle, N = 100)",
    "largest relative bias of oracle omega_t over the two GRM items at N = 100")
val(3, "vSampleBiasTOracleFiveHundred", max(e4o$rel_bias[e4o$N == 500]), "pct1", "e4_summary.csv", "rel_bias (omega_t, oracle, N = 500)",
    "largest relative bias of oracle omega_t over the two GRM items at N = 500")

# ---- non-convergence sensitivity, the close-out headline quantities (task B) -----------------
nc <- rd("s5_nonconvergence.csv")
qn <- c(median_ctt_grm_t = "MedianCttGrmT", median_ctt_grm_c1 = "MedianCttGrmC", share_dBIC_gt10 = "ShareBicDecisive",
        share_dBIC_gt10_gain_lt1 = "ShareBicSmallGain", share_grm_nrm_t_pos = "ShareNrmPositive",
        share_grm_nrm_t_pos_above_N3000 = "ShareNrmPositiveLargeN", median_gpcm_grm_t = "MedianGpcmGrmT", median_gpcm_grm_c1 = "MedianGpcmGrmC")
stopifnot(setequal(nc$quantity, names(qn)))
for (k in names(qn)) {
  r <- nc[nc$quantity == k, ]
  how <- if (grepl("^share", k)) "pct1" else if (grepl("gpcm_grm", k)) "sci" else "f4"
  val(6, paste0("vIrwCapDiff", qn[[k]]), r$difference, how, "s5_nonconvergence.csv", sprintf("difference (%s)", k),
      sprintf("%s without the %d tables with a fit at the cycle cap minus with them", k, r$tables_dropped))
  val(6, paste0("vIrwCapDiff", qn[[k]], "Se"), r$difference_in_se, "f2", "s5_nonconvergence.csv", sprintf("difference_in_se (%s)", k),
      "the same difference in bootstrap standard errors")
}
