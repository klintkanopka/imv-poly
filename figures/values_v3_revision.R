# values_v3_revision.R -- entries of manuscript/values_v3.tex added in revision
# (Figure 5 clusters, Section 4.5 table, K = 3 example, E6, S8). Sourced by
# figures/values_v3.R, which defines val() and rd().

# ---- Section 4.3: what separates the clusters of Figure 5 (s23/fig5_clusters.R) --------
fc <- rd("s2_fig5_clusters.csv")
sh <- function(o, f) fc$alone[fc$outcome == o & fc$factor == f]
for (q in list(c("log_bic", "K", "BicK"), c("log_bic", "J", "BicJ"), c("imv_t", "K", "ImvK"), c("imv_t", "J", "ImvJ"))) {
  x <- sh(q[1], q[2])
  val(4, paste0("vClusterShare", q[3], "Min"), min(x), "pct", "s2_fig5_clusters.csv", sprintf("alone (%s, %s)", q[1], q[2]),
      sprintf("smallest share over N of the variance of %s explained by %s alone (percent)", q[1], q[2]))
  val(4, paste0("vClusterShare", q[3], "Max"), max(x), "pct", "s2_fig5_clusters.csv", sprintf("alone (%s, %s)", q[1], q[2]),
      "largest such share over N (percent)")
}

# ---- Section 4.5: numbers of the altered-item table still written as digits (s23/ordering_table.R) --
ot <- rd("s3_ordering_table.csv"); O <- function(d, n, col) ot[[col]][ot$departure == d & ot$N == n]
for (q in list(c("D1", "One"), c("D2", "Two"), c("D3", "Three")))
  val(4, paste0("vPremiumT", "D", q[2]), O(q[1], 2500, "altered_t"), "f3", "s3_ordering_table.csv", sprintf("altered_t (%s, N = 2,500)", q[1]),
      sprintf("mean IMV(GRM, NRM), omega_t, %s altered items, N = 2,500", q[1]))
val(4, "vPremiumDOneSmallN", -O("D1", 250, "altered_c"), "f3", "s3_ordering_table.csv", "-altered_c (D1, N = 250)",
    "by how much the GRM predicts swapped items better than the NRM on omega_c at N = 250 (sign reversed)")
val(4, "vPremiumDTwoSmallN", -O("D2", 250, "altered_c"), "f3", "s3_ordering_table.csv", "-altered_c (D2, N = 250)",
    "the same for indistinct items")
s3 <- rd("s3_summary.csv"); s3 <- s3[s3$departure == "D1" & s3$N == 2500 & s3$target, ]
val(4, "vSwapPairGrm", s3$sep_grm_23, "f3", "s3_summary.csv", "sep_grm_23 (D1, target, N = 2,500)",
    "IMV of the GRM over prevalence on the pair task {2, 3} of swapped items, N = 2,500")
val(4, "vSwapPairNrm", s3$sep_nrm_23, "f3", "s3_summary.csv", "sep_nrm_23 (D1, target, N = 2,500)",
    "the same for the NRM")

# ---- Section 5.3 footnote: E6 (e6/part_a.R, e6/collect_b.R) ---------------------------------
# omega_t, the 12 polytomous items; common shift (positive sign) for the shifts, the
# interpolated N of e6_cost_targets.csv for the sample sizes (items where the target is
# reached within the non-excluded N of 100 to 10,000)
if (file.exists(file.path(TB, "e6_cost_targets.csv"))) {
  st <- rd("e6_shift_targets.csv")
  st <- st[st$family != "2PL" & st$index == "omega_t" & st$perturbation == "common" & st$sign == 1, ]
  ct <- rd("e6_cost_targets.csv"); ct <- ct[ct$family != "2PL" & ct$index == "omega_t", ]
  for (q in list(c("0.0004", "Median"), c("0.0044", "QNinety"))) {
    s <- st[[paste0("delta_at_", q[1])]]; n <- ct[[paste0("N_at_", q[1])]]; n <- n[!is.na(n)]
    val(5, paste0("vShift", q[2], "Min"), min(s), "f3", "e6_shift_targets.csv", sprintf("delta_at_%s (common, omega_t)", q[1]),
        sprintf("smallest common shift (logits) at which IMV of the true over the shifted item reaches %s on omega_t, 12 polytomous items", q[1]))
    val(5, paste0("vShift", q[2], "Max"), max(s), "f3", "e6_shift_targets.csv", sprintf("delta_at_%s (common, omega_t)", q[1]), "largest such shift")
    val(5, paste0("vCostN", q[2], "Min"), min(n), "int", "e6_cost_targets.csv", sprintf("N_at_%s (omega_t)", q[1]),
        sprintf("smallest N at which the expected IMV of the true item over its ML fit equals %s on omega_t (%d of 12 items reach it)", q[1], length(n)))
    val(5, paste0("vCostN", q[2], "Max"), max(n), "int", "e6_cost_targets.csv", sprintf("N_at_%s (omega_t)", q[1]), "largest such N")
  }
}

# ---- Discussion: S8 Stage 1, GRM and GPCM ability estimates in 108 IRW tables (s8/collect_irw.R) --
# correlations only; aligned quantities (GPCM scale reflected where it runs opposite to the
# GRM's), block-aligned: reflected within each connected
# block of the respondent-by-item graph; the whole-table summary is kept as s8_ability_irw_summary_wholetable.csv
if (file.exists(file.path(TB, "s8_ability_irw_summary.csv"))) {
  s8 <- rd("s8_ability_irw_summary.csv"); S8 <- function(q, col) s8[[col]][s8$quantity == q]
  val(6, "vAbilityCorMedian", S8("pearson_aligned", "median"), "f3", "s8_ability_irw_summary.csv", "median (pearson_aligned)",
      "median over 108 IRW tables of the Pearson correlation of GRM and GPCM EAP estimates")
  val(6, "vAbilityCorPTen", S8("pearson_aligned", "p10"), "f3", "s8_ability_irw_summary.csv", "p10 (pearson_aligned)", "its 10th percentile over tables")
  val(6, "vAbilitySpearmanMedian", S8("spearman_aligned", "median"), "f3", "s8_ability_irw_summary.csv", "median (spearman_aligned)",
      "median over 108 IRW tables of the Spearman correlation of GRM and GPCM EAP estimates")
  val(6, "vAbilitySpearmanPTen", S8("spearman_aligned", "p10"), "f3", "s8_ability_irw_summary.csv", "p10 (spearman_aligned)", "its 10th percentile over tables")
  # decile movement is not cited; the columns stay in the CSV files
  pi <- rd("s8_ability_irw.csv")
  val(6, "vAbilityReflectedWhole", sum(pi$alignment == "whole table"), "int", "s8_ability_irw.csv", "alignment == \"whole table\"",
      "IRW tables (connected) in which the GPCM scale was reflected as a whole before comparing")
  val(6, "vAbilityReflectedBlock", sum(pi$alignment == "within blocks"), "int", "s8_ability_irw.csv", "alignment == \"within blocks\"",
      "IRW tables (disconnected) in which the GPCM scale was reflected within one or more blocks")
}

# ---- Discussion: S8 Stage 2b, fully crossed, all 96 S2 cells (s8/collect_truth.R --design all) --------
# the paper cites the 96-cell results; the 24-cell Stage 2 and Stage 2b results have no macros.
# Ranges over the 96 cell means.
if (file.exists(file.path(TB, "s8_ability_truth_crossed_cells.csv"))) {
  sx <- rd("s8_ability_truth_crossed_cells.csv")
  val(6, "vAbilityCrossedCorMin", min(sx$between_pearson), "f3", "s8_ability_truth_crossed_cells.csv", "min (between_pearson)",
      "smallest cell mean of the Pearson correlation between GRM and GPCM EAPs, all 96 S2 cells")
  val(6, "vAbilityCrossedCorMax", max(sx$between_pearson), "f3", "s8_ability_truth_crossed_cells.csv", "max (between_pearson)", "largest such cell mean")
  val(6, "vAbilityCrossedSpearmanMin", min(sx$between_spearman), "f3", "s8_ability_truth_crossed_cells.csv", "min (between_spearman)",
      "smallest cell mean of the Spearman correlation between GRM and GPCM EAPs, all 96 S2 cells")
  val(6, "vAbilityCrossedSpearmanMax", max(sx$between_spearman), "f3", "s8_ability_truth_crossed_cells.csv", "max (between_spearman)", "largest such cell mean")
  for (m in c("grm", "gpcm")) for (q in c("pearson", "spearman")) {
    nm <- paste0("vAbilityTruthCrossed", if (q == "pearson") "Cor" else "Spearman", if (m == "grm") "Grm" else "Gpcm")
    x <- sx[[paste0(q, "_", m)]]
    val(6, paste0(nm, "Min"), min(x), "f3", "s8_ability_truth_crossed_cells.csv", sprintf("min (%s_%s)", q, m),
        sprintf("smallest cell mean of the %s correlation of %s EAPs with true theta, all 96 S2 cells",
                if (q == "pearson") "Pearson" else "Spearman", toupper(m)))
    val(6, paste0(nm, "Max"), max(x), "f3", "s8_ability_truth_crossed_cells.csv", sprintf("max (%s_%s)", q, m), "largest such cell mean")
  }
  val(6, "vAbilityTruthCrossedDiffCorMin", min(sx$diff_pearson), "f3", "s8_ability_truth_crossed_cells.csv", "min (diff_pearson)",
      "smallest cell mean of the generating model's Pearson correlation with true theta minus the other model's, 96 cells")
  val(6, "vAbilityTruthCrossedDiffCorMax", max(sx$diff_pearson), "f3", "s8_ability_truth_crossed_cells.csv", "max (diff_pearson)", "largest such difference", bound = "upper")
  val(6, "vAbilityTruthCrossedDiffSpearmanMax", max(sx$diff_spearman), "f3", "s8_ability_truth_crossed_cells.csv", "max (diff_spearman)",
      "largest cell mean of the same difference for the Spearman correlation, 96 cells")
  for (pf in c("symmetric", "skewed"))
    val(6, paste0("vAbilityTruthCrossedDiffCor", if (pf == "symmetric") "Sym" else "Skew"), mean(sx$diff_pearson[sx$profile == pf]), "f3",
        "s8_ability_truth_crossed_cells.csv", sprintf("mean (diff_pearson) over the 48 %s cells", pf),
        sprintf("mean over the 48 %s cells of the Pearson difference, generating model minus the other", pf))
}

# ---- Discussion: S8 link figure, fig/ability_link (figures/fig_ability_link_grid.R) -----------------
# The largest advantage is vAbilityTruthCrossedDiffCorMax (Pearson) and ...DiffSpearmanMax above.
# Rank correlations: s8_link_crossed.csv (s8/agreement_crossed.R), quantity "advantage (generating
# minus other, Pearson r with true theta)", scope "all 96 cells" or "after removing generating model x K x profile means".
if (file.exists(file.path(TB, "s8_link_crossed.csv"))) {
  s2c <- rd("s2_cell_means.csv"); s2c <- s2c[s2c$cell %in% 1:96, ]
  stopifnot(nrow(s2c) == 96)
  lk <- rd("s8_link_crossed.csv")
  LK <- function(ix, scope) {
    x <- lk$rho[lk$index == ix & lk$scope == scope & grepl("^advantage", lk$quantity)]
    stopifnot(length(x) == 1); x
  }
  for (ix in c("t", "c")) {
    col <- if (ix == "t") "t.wrong_true" else "c1.wrong_true"; I <- toupper(ix)
    val(6, paste0("vAbilityLinkImvMax", I), max(s2c[[col]]), "f4", "s2_cell_means.csv", sprintf("max (%s), cells 1-96", col),
        sprintf("largest cell mean of IMV(M-bar, M*) on omega_%s over the 96 S2 cells", ix), bound = if (ix == "t") "upper")
    val(6, paste0("vAbilityLinkRho", I), LK(paste0("omega_", ix), "all 96 cells"), "f2", "s8_link_crossed.csv",
        sprintf("rho (index omega_%s, advantage, scope all 96 cells)", ix),
        sprintf("Spearman correlation over the 96 cells of the Pearson advantage with IMV(M-bar, M*) on omega_%s", ix))
    val(6, paste0("vAbilityLinkRhoAdj", I), LK(paste0("omega_", ix), "after removing generating model x K x profile means"), "f2",
        "s8_link_crossed.csv", sprintf("rho (index omega_%s, advantage, scope after removing generating model x K x profile means)", ix),
        sprintf("the same after removing the generating model x K x profile means of both quantities, omega_%s", ix))
  }
}

# ---- Section 2.1: the K = 3 worked example (s1/worked_example_k3.R) -----------------------------------------
if (file.exists(file.path(TB, "worked_example_k3.csv"))) {
  we <- rd("worked_example_k3.csv"); W <- function(t, col) we[[col]][we$task == t]
  for (q in list(c("category 0", "Zero"), c("category 1", "One"), c("category 2", "Two")))
    val(2, paste0("vExCount", q[2]), W(q[1], "n"), "int", "worked_example_k3.csv", sprintf("n (%s)", q[1]),
        sprintf("responses in %s of the K = 3 worked example (GRM, c = 0, N = 200,000, seed 72001)", q[1]))
  tasks <- list(c("threshold 0", "ThrZero"), c("threshold 1", "ThrOne"), c("pair {0,1}", "PairZeroOne"),
                c("pair {0,2}", "PairZeroTwo"), c("pair {1,2}", "PairOneTwo"))
  for (q in tasks) {
    val(2, paste0("vExImv", q[2]), W(q[1], "imv"), "f3", "worked_example_k3.csv", sprintf("imv (%s)", q[1]),
        sprintf("IMV of the generating GRM over prevalence on the %s task of the worked example", q[1]))
    val(2, paste0("vExWeight", q[2]), W(q[1], "weight_share"), "f3", "worked_example_k3.csv", sprintf("weight_share (%s)", q[1]),
        sprintf("share of the %s task's weight among the tasks of its type (thresholds or pairs)", q[1]))
  }
  val(2, "vExOmegaT", W("omega_t", "imv"), "f3", "worked_example_k3.csv", "imv (omega_t)", "omega_t of the worked example (equals Table A1)")
  val(2, "vExOmegaC", W("omega_c", "imv"), "f3", "worked_example_k3.csv", "imv (omega_c)", "omega_c of the worked example (equals Table A1)")
}

# ---- Section 4.4: E6 Part C, slope of the NRM deficit on N (e6/part_c.R) -------------------------
if (file.exists(file.path(TB, "e6_s2_link.csv"))) {
  lk <- rd("e6_s2_link.csv"); lk <- lk[lk$index == "omega_t" & !duplicated(lk[, c("dgm", "J", "K", "profile", "index")]), ]
  val(4, "vDeficitSlopeT", stats::median(lk$slope_log_N, na.rm = TRUE), "f2", "e6_s2_link.csv", "slope_log_N (omega_t)",
      "median over the 24 groups (generating model x J x K x profile) of the slope of log NRM deficit on log N, omega_t")
}

# ---- Appendix: numbers that were typed as digits -----------------------------------------------
# Ability section (S8, fully crossed Stage 2b, all 96 S2 cells)
if (file.exists(file.path(TB, "s8_truth_crossed_gates.csv"))) {
  g8 <- rd("s8_truth_crossed_gates.csv")
  val(9, "vAbilityReps", nrow(g8), "int", "s8_truth_crossed_gates.csv", "rows", "replications in the fully crossed S8 run (96 cells x 200)")
  mg8 <- rd("s8_ability_truth_crossed_margins.csv"); mg8 <- mg8[mg8$factor == "N", ]
  val(9, "vAbilityAdvNRange", max(tapply(mg8$diff_pearson, mg8$dgm, function(x) max(x) - min(x))), "f4", "s8_ability_truth_crossed_margins.csv",
      "diff_pearson (factor N): max - min over N, largest over generating models",
      "largest difference across N in the mean advantage in Pearson r with true theta, within a generating model")
  ra <- rd("s8_advantage_ratios_crossed.csv"); ra <- ra[ra$correlation == "pearson", ]
  for (q in list(c("skewed / symmetric", "Skew"), c("K = 7 / K = 3", "KSeven"))) {
    x <- ra$ratio[ra$ratio_of == q[1]]
    val(9, paste0("vAbilityRatio", q[2], "Min"), min(x), "f2", "s8_advantage_ratios_crossed.csv", sprintf("ratio (pearson, %s), min", q[1]),
        sprintf("smallest %s ratio of the mean Pearson advantage, over generating models and %s", q[1], if (q[2] == "Skew") "K" else "profiles"))
    val(9, paste0("vAbilityRatio", q[2], "Max"), max(x), "f2", "s8_advantage_ratios_crossed.csv", sprintf("ratio (pearson, %s), max", q[1]), "largest such ratio")
  }
  ai <- rd("s8_advantage_identity_summary.csv"); ai <- ai[ai$factor == "all", ]
  val(9, "vAbilityIdentityMedianCor", ai$median[ai$correlation == "pearson"], "f3", "s8_advantage_identity_summary.csv", "median (pearson, all)",
      "median over the 96 cells of the Pearson advantage / (r_generating x (1 - r_between))")
  val(9, "vAbilityIdentityMedianSpearman", ai$median[ai$correlation == "spearman"], "f3", "s8_advantage_identity_summary.csv", "median (spearman, all)",
      "the same for the Spearman correlation")
}
# Shift and estimation-cost section (E6)
if (file.exists(file.path(TB, "e6_estimation_cost.csv"))) {
  s6t <- rd("e6_shift_targets.csv"); s6t <- s6t[s6t$item == "2PL a=1 b=0" & s6t$perturbation == "common" & s6t$sign == 1, ]
  stopifnot(nrow(s6t) == 1)
  val(9, "vShiftTwoPLCoef", s6t$coef_at_0.05, "f3", "e6_shift_targets.csv", "coef_at_0.05 (2PL a=1 b=0, common)", "IMV / delta^2 for the 2PL item with a = 1, b = 0, small delta (at 0.05)")
  val(9, "vShiftTwoPLMedian", s6t$delta_at_0.0004, "f3", "e6_shift_targets.csv", "delta_at_0.0004 (2PL a=1 b=0)", "displacement (logits) at which that item's IMV is 0.0004")
  val(9, "vShiftTwoPLQNinety", s6t$delta_at_0.0044, "f3", "e6_shift_targets.csv", "delta_at_0.0044 (2PL a=1 b=0)", "displacement (logits) at which that item's IMV is 0.0044")
  ec6 <- rd("e6_estimation_cost.csv"); ec6 <- ec6[!ec6$excluded, ]
  x <- ec6$ratio[ec6$family == "2PL" & ec6$N >= 500]
  val(9, "vCostTwoPLRatioMin", min(x), "f2", "e6_estimation_cost.csv", "ratio (2PL, N >= 500), min", "smallest simulated / predicted cost, 2PL items, N >= 500")
  val(9, "vCostTwoPLRatioMax", max(x), "f2", "e6_estimation_cost.csv", "ratio (2PL, N >= 500), max", "largest such ratio")
  ct6 <- rd("e6_cost_targets.csv"); nc <- ct6$item[ct6$family != "2PL" & ct6$index == "omega_t" & is.na(ct6$N_at_0.0044)]
  stopifnot(length(nc) == 4)
  y <- ec6$mean[ec6$item %in% nc & ec6$index == "omega_t" & ec6$N == 250]
  stopifnot(length(y) == 4)
  val(9, "vCostNoCrossMin", min(y), "f4", "e6_estimation_cost.csv", "mean (omega_t, N = 250; the 4 items with no N_at_0.0044)",
      "smallest cost at N = 250 among the four items that do not cross 0.0044")
  val(9, "vCostNoCrossMax", max(y), "f4", "e6_estimation_cost.csv", "mean (omega_t, N = 250; the 4 items with no N_at_0.0044)", "largest such cost")
  x <- ec6$ratio[ec6$family != "2PL" & ec6$index == "omega_t" & ec6$N >= 1000]
  val(9, "vCostRatioTMin", min(x), "f2", "e6_estimation_cost.csv", "ratio (omega_t, 12 polytomous items, N >= 1,000), min", "smallest simulated / predicted cost on omega_t, N >= 1,000")
  val(9, "vCostRatioTMax", max(x), "f2", "e6_estimation_cost.csv", "ratio (omega_t, 12 polytomous items, N >= 1,000), max", "largest such ratio")
  x <- ec6$ratio[ec6$family != "2PL" & ec6$index == "omega_c" & ec6$N >= 1000]; x <- x[x > 1.1] - 1
  val(9, "vCostShortfallCMin", min(x), "pct", "e6_estimation_cost.csv", "ratio - 1 (omega_c, N >= 1,000, ratio > 1.1), min",
      "smallest percentage by which the first-order prediction understates the simulated cost on omega_c (rows with ratio > 1.1)")
  val(9, "vCostShortfallCMax", max(x), "pct", "e6_estimation_cost.csv", "ratio - 1 (omega_c, N >= 1,000, ratio > 1.1), max", "largest such percentage")
  lc <- rd("e6_s2_link.csv"); lc <- lc[lc$index == "omega_c" & !duplicated(lc[, c("dgm", "J", "K", "profile", "index")]), ]
  stopifnot(nrow(lc) == 24)
  val(9, "vDeficitSlopeC", stats::median(lc$slope_log_N, na.rm = TRUE), "f2", "e6_s2_link.csv", "slope_log_N (omega_c)",
      "median over the 24 groups (generating model x J x K x profile) of the slope of log NRM deficit on log N, omega_c")
}

# ---- Remaining results that were typed as digits -------------------------------------------
# Each entry reproduces the typed value at its printed precision; the section number is the
# manuscript section that cites it (9 = Appendix).
# Section 2.2: the pairs-only weighting of omega_t overweights the doubled split
cl <- rd("collapse_limits.csv")
val(2, "vCollapsePairsOverweight", cl$ratio_smallest_f[cl$quantity == "K = 5 omega_t (pairs weights) / its K = 4 value"] - 1, "pct",
    "collapse_limits.csv", "ratio_smallest_f (K = 5, omega_t pairs weights) - 1",
    "percent by which pairs-only weights overweight the doubled split: pairs-only omega_t / its four-category value at the smallest f, minus 1 (middle category empties)")
# Section 3.2: the two scans
ed <- rd("e5_design.csv"); mid <- function(s) as.numeric(vapply(strsplit(s, " / "), `[`, "", 2))
val(3, "vScanGpcmSlopeMin", min(ed$a_gpcm), "f2", "e5_design.csv", "a_gpcm", "smallest information-matched GPCM slope over the 21 grid points")
val(3, "vScanGpcmSlopeMax", max(ed$a_gpcm), "f2", "e5_design.csv", "a_gpcm", "largest such slope")
val(3, "vScanGrmMiddleMax", max(mid(ed$freq_grm)), "pct", "e5_design.csv", "freq_grm (middle category)", "largest share of responses in the middle category, GRM scan (percent)", bound = "upper")
val(3, "vScanGpcmMiddleMin", min(mid(ed$freq_gpcm)), "pct", "e5_design.csv", "freq_gpcm (middle category)", "smallest share of responses in the middle category, GPCM scan (percent)")
val(3, "vScanGpcmMiddleMax", max(mid(ed$freq_gpcm)), "pct", "e5_design.csv", "freq_gpcm (middle category)", "largest such share (percent)")
# Section 3.3: GRM against matched GPCM items
e2i <- rd("e2_items.csv"); w <- merge(e2i[e2i$dgm == "grm", ], e2i[e2i$dgm == "gpcm", ], by = c("K", "c")); w <- w[w$K %in% c(5, 7) & w$c >= 1, ]
val(3, "vPrevModelDiffIndexMax", max(abs(c(w$omega_c1.y - w$omega_c1.x, w$omega_t.y - w$omega_t.x))), "f3", "e2_items.csv", "omega_c1, omega_t (K = 5, 7; c >= 1)",
    "largest |GPCM - GRM| of omega_c or omega_t, K = 5 and 7, c >= 1")
val(3, "vPrevModelDiffDiffMax", max(abs(w$c1_minus_t.y - w$c1_minus_t.x)), "f3", "e2_items.csv", "c1_minus_t (K = 5, 7; c >= 1)",
    "largest |GPCM - GRM| of omega_c - omega_t, K = 5 and 7, c >= 1")
# Section 3.4: merging (symmetric GRM item, c = 0)
e3m <- rd("e3_merged_items.csv"); e3m <- e3m[e3m$dgm == "grm" & e3m$brief_item & e3m$c == 0, ]
val(3, "vMergeCSeven", e3m$omega_c1[e3m$K == 7][1], "f3", "e3_merged_items.csv", "omega_c1 (GRM, c = 0, K = 7)", "omega_c of the seven-category item before merging")
val(3, "vMergeTSeven", e3m$omega_t[e3m$K == 7][1], "f3", "e3_merged_items.csv", "omega_t (GRM, c = 0, K = 7)", "omega_t of the seven-category item before merging")
val(3, "vMergeCMiddleThree", e3m$omega_c1[e3m$scheme == "middle_outward" & e3m$K == 3], "f3", "e3_merged_items.csv", "omega_c1 (middle_outward, K = 3)",
    "omega_c after merging from the middle out to three categories")
# Section 3.5: sample size (fitted model, N = 1,000, for the standard deviations; relative bias by N)
e4s <- rd("e4_summary.csv")
E4 <- function(item, ix, cond, N, col) { x <- e4s[[col]][e4s$item == item & e4s$index == ix & e4s$condition == cond & e4s$N == N]; stopifnot(length(x) == 1); x }
val(3, "vSampleSdCSym", E4("grm_c0", "omega_c(1)", "fitted", 1000, "sd"), "f3", "e4_summary.csv", "sd (grm_c0, omega_c(1), fitted, N = 1,000)", "standard deviation of omega_c, symmetric item, fitted model, N = 1,000")
val(3, "vSampleSdTSym", E4("grm_c0", "omega_t", "fitted", 1000, "sd"), "f3", "e4_summary.csv", "sd (grm_c0, omega_t, fitted, N = 1,000)", "standard deviation of omega_t, symmetric item, fitted model, N = 1,000")
for (q in list(c("grm_c0", "omega_c(1)", "CSym"), c("grm_c0", "omega_t", "TSym"), c("grm_c1.5", "omega_c(1)", "CSkew"), c("grm_c1.5", "omega_t", "TSkew"),
               c("grm_c0", "dichotomous ref (x >= 2)", "DichSym")))
  val(3, paste0("vSampleRelSd", q[3]), E4(q[1], q[2], "fitted", 1000, "rel_sd"), "pct", "e4_summary.csv", sprintf("rel_sd (%s, %s, fitted, N = 1,000)", q[1], q[2]),
      "standard deviation as a percentage of the index's reference value, fitted model, N = 1,000")
val(3, "vSampleBiasCFittedSymSmall", -E4("grm_c0", "omega_c(1)", "fitted", 100, "rel_bias"), "pct", "e4_summary.csv", "-rel_bias (grm_c0, omega_c(1), fitted, N = 100)",
    "downward relative bias of omega_c with a fitted model, symmetric item, N = 100")
for (q in list(c(100, "Small"), c(500, "FiveHundred"), c(1000, "Thousand"), c(2500, "TwentyFiveHundred")))
  val(3, paste0("vSampleBiasCOracleSkew", q[2]), E4("grm_c1.5", "omega_c(1)", "oracle", as.numeric(q[1]), "rel_bias"), "pct", "e4_summary.csv",
      sprintf("rel_bias (grm_c1.5, omega_c(1), oracle, N = %s)", q[1]), sprintf("upward relative bias of oracle omega_c, skewed item, N = %s", q[1]))
# Section 3.6: relabeling (GRM items, c = 0)
e1s <- rd("e1_summary.csv"); e1s <- e1s[e1s$dgm == "grm", ]
E1 <- function(K, rl, cmp, col) { x <- e1s[[col]][e1s$K == K & e1s$relabel == rl & e1s$comparison == cmp]; stopifnot(length(x) == 1); x }
nr <- merge(e1s[e1s$comparison == "CTT -> nrm", ], e1s[e1s$comparison == "CTT -> oracle", ], by = c("K", "relabel"))
val(3, "vRelabelNrmOracleMaxDiff", max(abs(c(nr$omega_c1.x - nr$omega_c1.y, nr$omega_t.x - nr$omega_t.y))), "f3", "e1_summary.csv",
    "omega_c1, omega_t (CTT -> nrm minus CTT -> oracle)", "largest |fitted NRM - oracle| of omega_c or omega_t over K = 3, 5 and all relabelings", bound = "upper")
val(3, "vRelabelGrmCIdentity", E1(3, "identity", "CTT -> grm", "omega_c1"), "f3", "e1_summary.csv", "omega_c1 (K = 3, identity, CTT -> grm)", "omega_c of a GRM fit to the three-category item")
val(3, "vRelabelGrmCSwap", E1(3, "mid_swap", "CTT -> grm", "omega_c1"), "f3", "e1_summary.csv", "omega_c1 (K = 3, mid_swap, CTT -> grm)", "the same with two adjacent labels swapped")
val(3, "vRelabelGrmTSwap", E1(3, "mid_swap", "CTT -> grm", "omega_t"), "f3", "e1_summary.csv", "omega_t (K = 3, mid_swap, CTT -> grm)", "omega_t of that fit")
val(3, "vRelabelNrmCSwap", E1(3, "mid_swap", "CTT -> nrm", "omega_c1"), "f3", "e1_summary.csv", "omega_c1 (K = 3, mid_swap, CTT -> nrm)", "omega_c of an NRM fit to the same relabeled data")
val(3, "vRelabelKFiveGrmTIdentity", E1(5, "identity", "CTT -> grm", "omega_t"), "f3", "e1_summary.csv", "omega_t (K = 5, identity, CTT -> grm)", "omega_t of a GRM fit to the five-category item")
val(3, "vRelabelKFiveGrmTTopSwap", E1(5, "top_swap", "CTT -> grm", "omega_t"), "f3", "e1_summary.csv", "omega_t (K = 5, top_swap, CTT -> grm)", "the same with the top two categories swapped")
val(3, "vRelabelKFiveGrmTRandom", E1(5, "random", "CTT -> grm", "omega_t"), "f3", "e1_summary.csv", "omega_t (K = 5, random, CTT -> grm)", "the same under a random relabeling")
# Section 4.2: Table 2 (N = 1,000, J = 25) and test length
cm2 <- rd("s2_cell_means.csv"); b2 <- cm2[cm2$N == 1000 & cm2$J == 25, ]
C2 <- function(d, K, p, col, J = 25) { x <- cm2[[col]][cm2$dgm == d & cm2$K == K & cm2$profile == p & cm2$N == 1000 & cm2$J == J]; stopifnot(length(x) == 1); x }
val(4, "vBenchGrmSymTKThree", C2("grm", 3, "symmetric", "t.ctt_true"), "f3", "s2_cell_means.csv", "t.ctt_true (GRM, K = 3, symmetric, N = 1,000, J = 25)", "IMV(CTT, M*) on omega_t")
val(4, "vBenchGrmSymTKSeven", C2("grm", 7, "symmetric", "t.ctt_true"), "f3", "s2_cell_means.csv", "t.ctt_true (GRM, K = 7, symmetric, N = 1,000, J = 25)", "IMV(CTT, M*) on omega_t")
val(4, "vBenchGrmSkewCKSeven", C2("grm", 7, "skewed", "c1.ctt_true"), "f3", "s2_cell_means.csv", "c1.ctt_true (GRM, K = 7, skewed, N = 1,000, J = 25)", "IMV(CTT, M*) on omega_c")
bc <- c("t.ctt_true", "t.wrong_true", "t.true_nrm", "c1.ctt_true", "c1.wrong_true", "c1.true_nrm")
bw <- merge(b2[b2$dgm == "grm", ], b2[b2$dgm == "gpcm", ], by = c("K", "profile"))
val(4, "vBenchModelDiffMax", max(abs(as.matrix(bw[, paste0(bc, ".x")]) - as.matrix(bw[, paste0(bc, ".y")]))), "f3", "s2_cell_means.csv", paste(bc, collapse = ", "),
    "largest |GRM - GPCM| over the six columns of Table 2 within a row (K x profile)")
val(4, "vBenchGrmSymTKThreeJTen", C2("grm", 3, "symmetric", "t.ctt_true", 10), "f3", "s2_cell_means.csv", "t.ctt_true (GRM, K = 3, symmetric, N = 1,000, J = 10)", "IMV(CTT, M*) on omega_t, ten items")
val(4, "vBenchGrmSymCKThreeJTen", C2("grm", 3, "symmetric", "c1.ctt_true", 10), "f3", "s2_cell_means.csv", "c1.ctt_true (GRM, K = 3, symmetric, N = 1,000, J = 10)", "IMV(CTT, M*) on omega_c, ten items")
val(4, "vBenchGrmSymCKThree", C2("grm", 3, "symmetric", "c1.ctt_true"), "f3", "s2_cell_means.csv", "c1.ctt_true (GRM, K = 3, symmetric, N = 1,000, J = 25)", "IMV(CTT, M*) on omega_c, 25 items")
evc <- rd("s2_eval_scheme_cells.csv"); evm <- stats::aggregate(rel_diff_parallel ~ J + N + index, evc, mean)
val(4, "vEvalGapJTenMin", min(abs(evm$rel_diff_parallel[evm$J == 10])), "pct", "s2_eval_scheme_cells.csv", "rel_diff_parallel (J = 10)",
    "smallest shortfall (percent) of the cross-validated value below the parallel draw over N and index, J = 10 (Table A-scheme entries)")
val(4, "vEvalGapJTenMax", max(abs(evm$rel_diff_parallel[evm$J == 10])), "pct", "s2_eval_scheme_cells.csv", "rel_diff_parallel (J = 10)", "largest such shortfall, J = 10")
# Section 4.3: Table 2 against prevalence
val(4, "vBenchTabWrongTrueTMax", max(b2$t.wrong_true), "f3", "s2_cell_means.csv", "t.wrong_true (N = 1,000, J = 25)", "largest IMV(Mbar, M*) on omega_t in Table 2")
val(4, "vBenchTabWrongTrueCMax", max(b2$c1.wrong_true), "f3", "s2_cell_means.csv", "c1.wrong_true (N = 1,000, J = 25)", "largest IMV(Mbar, M*) on omega_c in Table 2")
val(4, "vBenchTabCttTMin", min(b2$t.ctt_true), "f2", "s2_cell_means.csv", "t.ctt_true (N = 1,000, J = 25)", "smallest IMV(CTT, M*) on omega_t in Table 2")
val(4, "vBenchTabCttTMax", max(b2$t.ctt_true), "f2", "s2_cell_means.csv", "t.ctt_true (N = 1,000, J = 25)", "largest IMV(CTT, M*) on omega_t in Table 2")
val(4, "vBenchTabCttCMin", min(b2$c1.ctt_true), "f2", "s2_cell_means.csv", "c1.ctt_true (N = 1,000, J = 25)", "smallest IMV(CTT, M*) on omega_c in Table 2")
val(4, "vBenchTabCttCMax", max(b2$c1.ctt_true), "f2", "s2_cell_means.csv", "c1.ctt_true (N = 1,000, J = 25)", "largest IMV(CTT, M*) on omega_c in Table 2")
msw <- rd("s2_merge_sensitivity_within.csv"); ma <- msw[msw$subset == "all", ]; mb <- msw[msw$subset == "no merged item", ]; stopifnot(all(ma$N == mb$N))
sc <- c("bic", "aic", "vuong", "imv_pos", "bic_small")
val(4, "vMergeMaxDiffSharePoints", max(abs(as.matrix(ma[, sc]) - as.matrix(mb[, sc]))), "pct1", "s2_merge_sensitivity_within.csv", paste(sc, collapse = ", "),
    "largest |all - no merged item| of the selection shares over N, in percentage points (the quantity of vMergeMaxDiffShare)")
# Section 4.4: the NRM
sl2 <- rd("s2_selection.csv"); S2 <- function(d, N, col) { x <- sl2[[col]][sl2$dgm == d & sl2$N == N & sl2$J == "all"]; stopifnot(length(x) == 1); x }
val(4, "vNrmDeficitGrmSmallN", S2("grm", "250", "median_true_nrm_t"), "f3", "s2_selection.csv", "median_true_nrm_t (GRM data, N = 250)", "median IMV(M*, NRM) on omega_t")
val(4, "vNrmDeficitGrmLargeN", S2("grm", "2500", "median_true_nrm_t"), "f3", "s2_selection.csv", "median_true_nrm_t (GRM data, N = 2,500)", "median IMV(M*, NRM) on omega_t")
val(4, "vNrmDeficitGpcmSmallN", S2("gpcm", "250", "median_true_nrm_t"), "f3", "s2_selection.csv", "median_true_nrm_t (GPCM data, N = 250)", "median IMV(M*, NRM) on omega_t")
nc5 <- cm2[cm2$dgm == "grm" & cm2$N == 250 & cm2$J == 10 & cm2$K == 5 & cm2$profile == "symmetric", ]; stopifnot(nrow(nc5) == 1)
val(4, "vNrmDeficitCellT", nc5$t.true_nrm, "f3", "s2_cell_means.csv", "t.true_nrm (GRM, N = 250, J = 10, K = 5, symmetric)", "IMV(M*, NRM) on omega_t in that cell")
val(4, "vNrmDeficitCellC", nc5$c1.true_nrm, "f3", "s2_cell_means.csv", "c1.true_nrm (GRM, N = 250, J = 10, K = 5, symmetric)", "IMV(M*, NRM) on omega_c in that cell")
val(4, "vLrtRejectGrmSmallN", S2("grm", "250", "lrt_reject"), "pct", "s2_selection.csv", "lrt_reject (GRM data, N = 250)", "share of replications in which the LRT rejects the GPCM against the NRM")
val(4, "vLrtRejectGrmLargeN", S2("grm", "2500", "lrt_reject"), "pct", "s2_selection.csv", "lrt_reject (GRM data, N = 2,500)", "the same at N = 2,500")
# Section 4.7: ability advantage where the IMV is below the reference value
lk <- merge(rd("s8_ability_truth_crossed_cells.csv"), cm2[, c("cell", "t.wrong_true")], by = "cell"); stopifnot(nrow(lk) == 96)
val(4, "vAbilityLinkAdvBelowRef", max(lk$diff_pearson[lk$t.wrong_true < 0.001]), "f3", "s8_ability_truth_crossed_cells.csv, s2_cell_means.csv",
    "diff_pearson where t.wrong_true < 0.001", sprintf("largest Pearson advantage of the generating model over the %d cells with IMV(Mbar, M*) on omega_t below 0.001", sum(lk$t.wrong_true < 0.001)), bound = "upper")
# Section 5: the IRW
p4f <- utils::read.csv(file.path(root, "report_v3", "data", "phase4_tables.csv"), stringsAsFactors = FALSE)
p4f <- p4f[p4f$n_folds_ok_grm >= 3 & is.finite(p4f$mean_ctt_grm_c1), ]
val(6, "vIrwFullFitTables", sum(is.finite(p4f$dBIC)), "int", "report_v3/data/phase4_tables.csv", "dBIC finite", "usable tables with a full-data fit of both ordered models")
val(6, "vIrwFoldSdGpcmGrmT", stats::median(p4f$fold_sd_gpcm_grm_t, na.rm = TRUE), "f4", "report_v3/data/phase4_tables.csv", "fold_sd_gpcm_grm_t, median",
    "median over usable tables of the standard deviation across folds of IMV(GPCM, GRM), omega_t")
pcv <- rd("s6_partC_values.csv"); pcv <- pcv[pcv$scope == "poly", ]
PC <- function(pr, cmp, ty) { x <- pcv$mean[pcv$prediction == pr & pcv$comparison == cmp & pcv$type == ty]; stopifnot(length(x) == 108); x }
hc <- rd("s6_partC_headline.csv")
val(6, "vSixCMedianGpcmGrmCPlugin", hc$plugin[hc$quantity == "median_gpcm_grm_c1"], "f4", "s6_partC_headline.csv", "plugin (median_gpcm_grm_c1)", "median IMV(GPCM, GRM), omega_c, 108 sampled tables, plug-in")
val(6, "vSixCMedianGpcmGrmCMarginal", hc$marginal[hc$quantity == "median_gpcm_grm_c1"], "f4", "s6_partC_headline.csv", "marginal (median_gpcm_grm_c1)", "the same with marginal predictions")
val(6, "vSixCShareGrmBetterCPlugin", mean(PC("plugin", "gpcm_grm", "c") > 0), "pct", "s6_partC_values.csv", "mean > 0 (plugin, gpcm_grm, c, poly)", "share of the 108 sampled tables with IMV(GPCM, GRM) > 0 on omega_c, plug-in")
val(6, "vSixCShareGrmBetterCMarginal", mean(PC("marginal", "gpcm_grm", "c") > 0), "pct", "s6_partC_values.csv", "mean > 0 (marginal, gpcm_grm, c, poly)", "the same with marginal predictions")
val(6, "vIrwGrmNrmCShortfallQTen", -stats::quantile(p4f$mean_grm_nrm_c1, 0.1, na.rm = TRUE)[[1]], "f3", "report_v3/data/phase4_tables.csv", "-mean_grm_nrm_c1, quantile 0.1",
    "by how much the NRM falls short of the GRM on omega_c at the 10th percentile of usable tables (sign reversed)", bound = "lower")
val(6, "vSixCGrmNrmCQTenMarginal", stats::quantile(PC("marginal", "grm_nrm", "c"), 0.1)[[1]], "f3", "s6_partC_values.csv", "mean (marginal, grm_nrm, c, poly), quantile 0.1",
    "10th percentile of IMV(GRM, NRM) on omega_c over the 108 sampled tables, marginal predictions")
val(6, "vSixCGrmNrmCQNinetyMarginal", stats::quantile(PC("marginal", "grm_nrm", "c"), 0.9)[[1]], "f3", "s6_partC_values.csv", "mean (marginal, grm_nrm, c, poly), quantile 0.9",
    "its 90th percentile")
# Appendix: cross-validation against pooled scoring, by N
eps <- rd("s2_eval_scheme.csv")
for (q in list(c(250, "SmallN"), c(1000, "Thousand"), c(2500, "TwentyFiveHundred")))
  val(9, paste0("vEvalPooledMaxRel", q[2]), max(abs(eps$rel_diff_pooled[eps$N == as.numeric(q[1])])), "pct1", "s2_eval_scheme.csv", sprintf("rel_diff_pooled (N = %s)", q[1]),
      sprintf("largest |relative difference| between the cross-validated and pooled values, N = %s", q[1]))
# Appendix: plug-in against marginal predictions (S6 Part A, means over the cells of each J and N)
pjn <- rd("s6_partA_by_JN.csv"); pjn <- pjn[pjn$scope == "all" & pjn$estimator == "default", ]
RD <- function(role, J = NULL, N = NULL) { x <- pjn[pjn$role == role & (is.null(J) | pjn$J %in% J) & (is.null(N) | pjn$N %in% N), ]; abs(x$rel_diff) }
val(9, "vSixACttTrueSmallMin", min(RD("ctt_true", 10, 500)), "pct", "s6_partA_by_JN.csv", "rel_diff (ctt_true, J = 10, N = 500)", "smaller gain of the marginal prediction (percent) over the two indices, J = 10, N = 500")
val(9, "vSixACttTrueSmallMax", max(RD("ctt_true", 10, 500)), "pct", "s6_partA_by_JN.csv", "rel_diff (ctt_true, J = 10, N = 500)", "larger such gain")
val(9, "vSixAWrongTrueShrinkMin", min(RD("wrong_true")), "pct", "s6_partA_by_JN.csv", "|rel_diff| (wrong_true)", "smallest shrinkage (percent) of IMV(Mbar, M*) under the marginal prediction, over J, N and index")
val(9, "vSixAWrongTrueShrinkMax", max(RD("wrong_true")), "pct", "s6_partA_by_JN.csv", "|rel_diff| (wrong_true)", "largest such shrinkage")
val(9, "vSixATrueNrmShrinkMin", min(RD("true_nrm")), "pct", "s6_partA_by_JN.csv", "|rel_diff| (true_nrm)", "smallest shrinkage (percent) of the NRM's deficit under the marginal prediction")
val(9, "vSixATrueNrmShrinkMax", max(RD("true_nrm")), "pct", "s6_partA_by_JN.csv", "|rel_diff| (true_nrm)", "largest such shrinkage")
pac <- rd("s6_partA_cells.csv"); pac <- pac[pac$scope == "all" & pac$estimator == "default" & pac$role == "gpcm_grm" & pac$index == "t", ]
pag <- stats::aggregate(cbind(mean_plugin, mean_marginal) ~ dgm + J + N, pac, mean)
val(9, "vSixAGpcmGrmShiftTMax", max(pag$mean_marginal - pag$mean_plugin), "f4", "s6_partA_cells.csv", "mean_marginal - mean_plugin (gpcm_grm, t), by dgm, J, N",
    "largest move of IMV(GPCM, GRM) on omega_t toward the GRM under the marginal prediction (Table A-marginal-models, panels C and D)")
pbi <- rd("s6_partB_items.csv"); pbi <- pbi[pbi$item == "5" & pbi$estimator == "default" & pbi$prediction == "marginal", ]
val(9, "vSixBItemFiveMarginalCGain", -pbi$mean[pbi$index == "c"], "f3", "s6_partB_items.csv", "-mean (item 5, marginal, c)", "by how much the marginal prediction prefers the true model for the fifth item, omega_c")
val(9, "vSixBItemFiveMarginalTGain", -pbi$mean[pbi$index == "t"], "f3", "s6_partB_items.csv", "-mean (item 5, marginal, t)", "the same on omega_t")
# Appendix: ability estimates in the 108 sampled IRW tables (block-aligned)
s8s <- rd("s8_ability_irw_summary.csv"); s8p <- s8s[s8s$quantity == "pearson_aligned", ]; stopifnot(nrow(s8p) == 1)
val(9, "vAbilityCorMin", s8p$min, "f3", "s8_ability_irw_summary.csv", "min (pearson_aligned)", "smallest Pearson correlation of the GRM and GPCM EAP estimates over the 108 tables")
val(9, "vAbilityRhoImvT", s8p$rho_imv_t, "f2", "s8_ability_irw_summary.csv", "rho_imv_t (pearson_aligned)", "rank correlation across tables of that correlation with IMV(GPCM, GRM), omega_t")
val(9, "vAbilityRhoImvC", s8p$rho_imv_c, "f2", "s8_ability_irw_summary.csv", "rho_imv_c (pearson_aligned)", "the same on omega_c")
