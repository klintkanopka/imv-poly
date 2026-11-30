# values_v3_closeout.R -- macros added at the close-out (task E), sourced by
# figures/values_v3.R after the Section 6 part: estimation counts of every study,
# the mechanism check, the false-positive rates, the realized-K shares, the
# within-cell merge sensitivity, the default-against-pooled differences in the
# IRW, the Index 5 null re-simulated for every table with a merged item (task A),
# the sensitivity to tables with a fit at the cycle cap (task B), and the
# single-coin floor of Appendix C (task D). Uses val() and rd() of values_v3.R.

# ---- estimation counts (s23/estimation_counts.R) ----------------------------------------
ec <- rd("estimation_counts.csv")
e <- function(study, fits, col) ec[[col]][ec$study == study & ec$fits == fits]
val(3, "vEstSOneFits", e("S1 (E4)", "known theta", "n"), "int", "estimation_counts.csv", "n (S1 (E4))", "known-theta fits in E4 (GRM and 2PL per replication)")
val(3, "vEstSOneNonconv", e("S1 (E4)", "known theta", "not_converged"), "int", "estimation_counts.csv", "not_converged (S1 (E4))", "E4 fits whose optimizer did not converge")
for (s in list(c("S2", "STwo", 4), c("S3", "SThree", 5), c("S4", "SFour", 6))) {
  sec <- as.integer(s[3])
  for (k in list(c("full data", "Full"), c("fold", "Fold"))) {
    if (!any(ec$study == s[1] & ec$fits == k[1])) next
    nm <- paste0("vEst", s[2], k[2])
    val(sec, paste0(nm, "Fits"), e(s[1], k[1], "n"), "int", "estimation_counts.csv", sprintf("n (%s, %s)", s[1], k[1]), sprintf("%s %s fits", s[1], k[1]))
    if (!is.na(e(s[1], k[1], "refits")))
      val(sec, paste0(nm, "Refits"), e(s[1], k[1], "refits"), "int", "estimation_counts.csv", sprintf("refits (%s, %s)", s[1], k[1]),
          sprintf("%s %s fits refitted with nlminb (D7 for fold fits)", s[1], k[1]))
    val(sec, paste0(nm, "Cap"), e(s[1], k[1], "at_cap"), "int", "estimation_counts.csv", sprintf("at_cap (%s, %s)", s[1], k[1]),
        sprintf("%s %s fits that reached the 2,000-cycle cap", s[1], k[1]))
    val(sec, paste0(nm, "Failed"), e(s[1], k[1], "failed"), "int", "estimation_counts.csv", sprintf("failed (%s, %s)", s[1], k[1]),
        sprintf("%s %s fits that failed after refits", s[1], k[1]))
  }
}
val(4, "vEstSTwoFoldCapReps", e("S2", "fold", "units_with_cap"), "int", "estimation_counts.csv", "units_with_cap (S2, fold)", "S2 replications with a fold fit at the cap")
bm <- rd("estimation_counts_by_model.csv")
val(4, "vEstSTwoFoldCapNrm", bm$at_cap[bm$study == "S2" & bm$model == "nrm"], "int", "estimation_counts_by_model.csv", "at_cap (S2, nrm)", "S2 fold fits at the cap that are NRM fits")

# ---- mechanism check (s23/mechanism.R), relative to the package default -------------------
mc <- rd("mechanism_summary.csv")
rel <- function(v, J) (mc[[v]] - mc$default)[mc$J == J] / mc$default[mc$J == J]
for (m in list(c("i", "AllResp", "ability from all training responses (i)"),
               c("ii", "ExclItem", "ability without the scored item (ii)"),
               c("iii", "OutFold", "ability from training responses outside the fold (iii)"))) {
  for (J in c(10, 25)) {
    jn <- if (J == 10) "JTen" else "JTwentyFive"
    val(4, paste0("vMech", m[2], jn, "Min"), min(rel(m[1], J)), "pct1", "mechanism_summary.csv", sprintf("(%s - default) / default, J = %d", m[1], J),
        sprintf("smallest relative difference from the default over the three cells and two indices, %s, J = %d", m[3], J))
    val(4, paste0("vMech", m[2], jn, "Max"), max(rel(m[1], J)), "pct1", "mechanism_summary.csv", sprintf("(%s - default) / default, J = %d", m[1], J),
        sprintf("largest such difference, %s, J = %d", m[3], J))
  }
}
val(4, "vMechReps", mc$reps[1], "int", "mechanism_summary.csv", "reps", "replications per cell in the mechanism check")
val(4, "vMechParallelCheck", max(mc$check_i_equals_s2_parallel), "sci", "mechanism_summary.csv", "check_i_equals_s2_parallel",
    "largest |(i) - S2 parallel draw| over the cells: (i) reproduces the parallel draw")

# ---- false-positive rates on clean items, S3 (Figure 5) ------------------------------------
fp <- rd("p3b_fpr_old_new.csv")
fpn <- c("Index 5 (negated)" = "IndexFive", "Index 6 (negated)" = "IndexSix", "min adjacent (GRM profile)" = "MinAdjGrm",
         "min adjacent (NRM profile)" = "MinAdjNrm", "negative GRM boundary (bootstrap)" = "NegBoundary", "order recovery gap" = "OrderGap",
         "premium omega_c(1) (GPCM -> NRM)" = "PremCGpcm", "premium omega_c(1) (GRM -> NRM)" = "PremCGrm",
         "premium omega_t (GRM -> NRM)" = "PremTGrm", "weak NRM boundary (absolute)" = "WeakNrm")
stopifnot(all(unique(fp$quantity) %in% names(fpn)))
for (q in names(fpn)) for (N in c(250, 2500)) {
  nn <- if (N == 250) "NSmall" else "NLarge"
  val(5, paste0("vFpr", fpn[[q]], nn), fp$rate_new[fp$quantity == q & fp$N == N], "pct1", "p3b_fpr_old_new.csv", sprintf("rate_new (%s, N = %s)", q, format(N, big.mark = ",")),
      sprintf("false-positive rate on clean items, %s, N = %s", q, format(N, big.mark = ",")))
}
for (N in c(250, 2500)) val(5, paste0("vFprPremCGrmOld", if (N == 250) "NSmall" else "NLarge"), fp$rate_old[fp$quantity == "premium omega_c(1) (GRM -> NRM)" & fp$N == N],
                            "pct1", "p3b_fpr_old_new.csv", sprintf("rate_old (premium omega_c(1) GRM -> NRM, N = %s)", format(N, big.mark = ",")),
                            "the same rate before the rerun")

# ---- realized K in S2 (D4 applied to the training data) -------------------------------------
rk <- rd("s2_realized_k.csv")
val(4, "vRealizedKCells", sum(rk$reps_changed > 0), "int", "s2_realized_k.csv", "reps_changed > 0", "S2 cells in which the realized K differs from the generated K in some replication")
val(4, "vRealizedKCellsTotal", nrow(rk), "int", "s2_realized_k.csv", "rows", "S2 cells")
val(4, "vRealizedKRepsMean", mean(rk$reps_changed), "pct", "s2_realized_k.csv", "reps_changed", "share of all S2 replications with a merged item (cells weighted equally, 200 replications each)")
val(4, "vRealizedKRepsMax", max(rk$reps_changed), "pct", "s2_realized_k.csv", "reps_changed", "largest share of replications with a merged item in a cell")
val(4, "vRealizedKItemsMax", max(rk$items_changed), "pct", "s2_realized_k.csv", "items_changed", "largest share of items merged in a cell")
val(4, "vRealizedKItemsMean", mean(rk$items_changed), "pct1", "s2_realized_k.csv", "items_changed", "share of S2 items merged, cells weighted equally")

# ---- merge sensitivity within cell, S2 ---------------------------------------------------
ms <- rd("s2_merge_sensitivity_within.csv")
nw <- c("250" = "TwoFifty", "500" = "FiveHundred", "1000" = "Thousand", "2500" = "TwoThousandFiveHundred")
for (N in names(nw)) {
  val(4, paste0("vMergeCells", nw[[N]]), ms$cells[ms$N == as.numeric(N) & ms$subset == "all"], "int", "s2_merge_sensitivity_within.csv", sprintf("cells (N = %s)", N),
      sprintf("GPCM cells with at least 50 replications without a merged item, N = %s (of 12)", N))
  val(4, paste0("vMergeNoMergeShare", nw[[N]]), ms$reps[ms$N == as.numeric(N) & ms$subset == "no merged item"] / ms$reps[ms$N == as.numeric(N) & ms$subset == "all"],
      "pct", "s2_merge_sensitivity_within.csv", sprintf("reps (no merged item / all, N = %s)", N), sprintf("share of replications in those cells without a merged item, N = %s", N))
}
dif <- function(cols) { a <- ms[ms$subset == "all", ]; b <- ms[ms$subset == "no merged item", ]; stopifnot(all(a$N == b$N)); max(abs(as.matrix(a[, cols]) - as.matrix(b[, cols]))) }
val(4, "vMergeMaxDiffImv", dif(c("wrong_true_t", "wrong_true_c")), "f4", "s2_merge_sensitivity_within.csv", "wrong_true_t, wrong_true_c",
    "largest |all - no merged item| of the mean IMV(wrong, true model) over N and both indices")
val(4, "vMergeMaxDiffShare", dif(c("bic", "aic", "vuong", "imv_pos", "bic_small")), "f3", "s2_merge_sensitivity_within.csv", "bic, aic, vuong, imv_pos, bic_small",
    "largest |all - no merged item| of the selection shares over N")

# ---- default against pooled values in the IRW ------------------------------------------------
dn <- rd("s5_default_vs_pooled_by_N.csv")
for (ix in list(c("omega_t", "T"), c("omega_c", "C"))) {
  d <- dn[dn$index == ix[1], ]
  val(6, paste0("vIrwDefaultPooledFiveSmallN", ix[2]), d$share_abs_gt_5pct[1], "pct", "s5_default_vs_pooled_by_N.csv", sprintf("share_abs_gt_5pct (%s, %s)", ix[1], d$N_bin[1]),
      sprintf("tables whose default differs from the pooled value by more than 5 percent, %s, N %s", ix[1], d$N_bin[1]))
  val(6, paste0("vIrwDefaultPooledFiveLargeN", ix[2]), d$share_abs_gt_5pct[nrow(d)], "pct", "s5_default_vs_pooled_by_N.csv", sprintf("share_abs_gt_5pct (%s, %s)", ix[1], d$N_bin[nrow(d)]),
      sprintf("the same, N %s", d$N_bin[nrow(d)]))
  val(6, paste0("vIrwDefaultPooledQLoSmallN", ix[2]), d$q25[1], "pct1", "s5_default_vs_pooled_by_N.csv", sprintf("q25 (%s, %s)", ix[1], d$N_bin[1]), "lower quartile of the relative difference, smallest N bin")
  val(6, paste0("vIrwDefaultPooledQHiSmallN", ix[2]), d$q75[1], "pct1", "s5_default_vs_pooled_by_N.csv", sprintf("q75 (%s, %s)", ix[1], d$N_bin[1]), "upper quartile, smallest N bin")
}

# ---- Index 5 null re-simulated for every table with a merged item (task A) -------------------
nr <- rd("index5_null_resim.csv"); rs <- nr[grepl("re-simulated", nr$status), ]
val(6, "vNullResimTables", length(unique(nr$table)), "int", "index5_null_resim.csv", "table", "null-sample tables with any merged item, re-simulated after D4")
val(6, "vNullResimItems", nrow(rs), "int", "index5_null_resim.csv", "status", "sampled items re-simulated (items dropped or made dichotomous by D4 excluded)")
val(6, "vNullResimMerged", sum(rs$merged), "int", "index5_null_resim.csv", "merged", "re-simulated items that merged")
for (g in list(c(TRUE, "Merged"), c(FALSE, "Unmerged"))) {
  d <- rs[rs$merged == as.logical(g[1]), ]
  val(6, paste0("vNullResim", g[2], "ShareOld"), mean(d$null_share_old), "f3", "index5_null_resim.csv", "null_share_old", sprintf("mean null share before D4, %s items", tolower(g[2])))
  val(6, paste0("vNullResim", g[2], "ShareNew"), mean(d$null_share_new), "f3", "index5_null_resim.csv", "null_share_new", sprintf("mean null share after D4, %s items", tolower(g[2])))
}
k3 <- rd("stage3/s5_index5_null_by_K.csv"); kc <- rd("s5_index5_null_by_K.csv"); kk <- merge(k3, kc, by = "K", suffixes = c(".s3", ".new"))
val(6, "vNullResimExcessMove", max(abs(kk$excess.new - kk$excess.s3)), "f3", "s5_index5_null_by_K.csv, stage3/s5_index5_null_by_K.csv", "excess",
    "largest change over K of the excess of the observed over the null share, against the stage 3 re-simulation")
val(6, "vNullResimNullMove", max(abs(kk$null_share.new - kk$null_share.s3)), "f3", "s5_index5_null_by_K.csv, stage3/s5_index5_null_by_K.csv", "null_share",
    "largest change over K of the null share, against the stage 3 re-simulation")

# ---- tables with a fit at the cycle cap (task B) -------------------------------------------
na <- rd("s5_nonconvergence_all.csv")
val(6, "vIrwCapTablesDropped", na$tables_dropped[1], "int", "s5_nonconvergence_all.csv", "tables_dropped", "tables with a fit at the 2,000-cycle cap, dropped")
val(6, "vIrwCapOverfitWithout", na$without_cap_tables[na$quantity == "median_overfit_t"], "f3", "s5_nonconvergence_all.csv", "without_cap_tables (median_overfit_t)",
    "median table-level Overfit without those tables")
val(6, "vIrwCapOverfitSe", na$difference_in_se[na$quantity == "median_overfit_t"], "f1", "s5_nonconvergence_all.csv", "difference_in_se (median_overfit_t)",
    "its change in bootstrap SEs")
val(6, "vIrwCapMaxOtherSe", max(abs(na$difference_in_se[na$quantity != "median_overfit_t"]), na.rm = TRUE), "f1", "s5_nonconvergence_all.csv", "difference_in_se",
    "largest change of any other headline quantity, in bootstrap SEs", bound = "upper")

# ---- single-coin floor, Appendix C (task D) -------------------------------------------------
if (file.exists(file.path(TB, "onecoin_floor.csv"))) {
  oc <- rd("onecoin_floor.csv"); oc <- oc[oc$b2 == "all", ]
  val(3, "vOneCoinFittedGrm", oc$fitted_true_below[oc$dgm == "grm"], "pct", "onecoin_floor.csv", "fitted_true_below (grm, all b2)",
      "E5 replications (K = 3, GRM data) in which the fitted GRM is below the single-coin floor")
  val(3, "vOneCoinGeneratingGrm", oc$generating_below[oc$dgm == "grm"], "pct", "onecoin_floor.csv", "generating_below (grm, all b2)",
      "the same for the generating GRM")
  val(3, "vOneCoinBaselineMin", min(oc$baseline_below), "pct", "onecoin_floor.csv", "baseline_below (all b2)",
      "smallest share, over the GRM and GPCM scans, of replications whose prevalence baseline is below the floor")
}
