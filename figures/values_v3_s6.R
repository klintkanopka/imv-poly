# values_v3_s6.R -- Section 6 entries of manuscript/values_v3.tex, from the S5
# tables (s5/analyze.R). Sourced by figures/values_v3.R, which defines val() and rd().

h <- rd("s5_headline.csv"); H <- function(q) h$value[h$quantity == q]
ct <- rd("s5_counts.csv"); C <- function(q) ct$value[ct$quantity == q]
ds <- rd("s5_descriptives.csv"); Dq <- function(q, s) ds[[s]][ds$quantity == q]
fu <- utils::read.csv(file.path(root, "report_v3", "data", "phase4_funnel.csv"), stringsAsFactors = FALSE)
n <- function(pat) sum(grepl(pat, fu$funnel))

# funnel and descriptives (Table 4, Section 6.1)
val(6, "vIrwTablesExamined", nrow(fu), "int", "report_v3/data/phase4_funnel.csv", "rows", "warehouse tables examined")
val(6, "vIrwExclDichotomous", n("dichotomous"), "int", "report_v3/data/phase4_funnel.csv", "funnel", "excluded: all items dichotomous")
val(6, "vIrwExclSmall", n("too small"), "int", "report_v3/data/phase4_funnel.csv", "funnel", "excluded: fewer than 500 respondents or 5 items")
val(6, "vIrwExclNonInteger", n("non-integer"), "int", "report_v3/data/phase4_funnel.csv", "funnel", "excluded: non-integer codes or more than 10 categories")
val(6, "vIrwExclManyItems", n("more than 500"), "int", "report_v3/data/phase4_funnel.csv", "funnel", "excluded: more than 500 items")
val(6, "vIrwExclUnavailable", n("not in current|fetch or preprocessing"), "int", "report_v3/data/phase4_funnel.csv", "funnel", "unavailable or failed preprocessing")
val(6, "vIrwAnalyzed", C("tables included"), "int", "s5_counts.csv", "tables included", "tables analyzed")
val(6, "vIrwUsable", C("tables usable"), "int", "s5_counts.csv", "tables usable", "tables with usable results")
val(6, "vIrwUnusable", C("tables included") - C("tables usable"), "int", "s5_counts.csv", "tables included - tables usable", "tables without usable results")
val(6, "vIrwSubsampled", C("tables subsampled to 10,000"), "int", "s5_counts.csv", "tables subsampled to 10,000", "usable tables subsampled to 10,000 respondents")
val(6, "vIrwPolyItems", C("polytomous items (usable tables)"), "int", "s5_counts.csv", "polytomous items (usable tables)", "polytomous items in usable tables")
for (q in list(c("N", "N", 0), c("J_poly", "JPoly", 0), c("mean_K", "K", 0)))
  for (s in list(c("median", "Median"), c("q10", "QTen"), c("q90", "QNinety")))
    val(6, paste0("vIrw", q[2], s[2]), Dq(q[1], s[1]), "int", "s5_descriptives.csv", paste(q[1], s[1]), paste(s[1], "over usable tables of", q[1]))
# the sparse-category rule as applied (D4)
val(6, "vIrwItemsMerged", C("items merged (usable tables)"), "int", "s5_counts.csv", "items merged (usable tables)", "items with a category merged")
mg <- utils::read.csv(file.path(root, "report_v3", "data", "s4_merge.csv"), stringsAsFactors = FALSE)
val(6, "vIrwTablesMerged", length(unique(mg$table[mg$merged != ""])), "int", "report_v3/data/s4_merge.csv", "merged", "tables with at least one item merged")
val(6, "vIrwItemsDichotomized", C("items made dichotomous"), "int", "s5_counts.csv", "items made dichotomous", "polytomous items reduced to two categories")
val(6, "vIrwItemsDropped", C("items dropped"), "int", "s5_counts.csv", "items dropped", "items reduced to one category and dropped")
val(6, "vIrwShareRecoded", 100 * C("responses recoded") / C("responses (all items)"), "f3", "s5_counts.csv", "responses recoded / responses (all items)",
    "share of responses recoded by the merge (percent)")
# fits
val(6, "vIrwFits", C("model fits"), "int", "s5_counts.csv", "model fits", "model fits (15 fold fits and 3 full-data fits per table)")
val(6, "vIrwFitsFailed", C("fits failed"), "int", "s5_counts.csv", "fits failed", "fits that failed after D7 refits")
val(6, "vIrwFitsCap", C("fits not converged (cycle cap)"), "int", "s5_counts.csv", "fits not converged (cycle cap)", "fits that reached the 2,000-cycle cap")
val(6, "vIrwFitsCapShare", C("fits not converged (cycle cap)") / C("model fits"), "pct1", "s5_counts.csv", "cap / fits", "the same as a percentage")
val(6, "vIrwFoldRefits", C("fold fits refitted (D7)"), "int", "s5_counts.csv", "fold fits refitted (D7)", "fold fits refitted with nlminb")
val(6, "vIrwTablesNonconv", C("tables with any fit not converged"), "int", "s5_counts.csv", "tables with any fit not converged", "tables with any fit at the cap")
nc <- rd("s5_nonconvergence.csv")
val(6, "vIrwNonconvMaxSe", max(abs(nc$difference_in_se)), "f1", "s5_nonconvergence.csv", "difference_in_se", "largest move of a headline quantity when those tables are dropped, in bootstrap SEs")
val(6, "vIrwRenamed", C("tables with items renamed (1..J)"), "int", "s5_counts.csv", "tables with items renamed (1..J)", "tables whose items were renamed")
# benchmarks (Section 6.2)
val(6, "vIrwMedianCttGrmT", H("median_ctt_grm_t"), "f3", "s5_headline.csv", "median_ctt_grm_t", "median table-level IMV(CTT, GRM), omega_t (package default)")
val(6, "vIrwMedianCttGrmC", H("median_ctt_grm_c1"), "f3", "s5_headline.csv", "median_ctt_grm_c1", "median table-level IMV(CTT, GRM), omega_c")
val(6, "vIrwAboveDichCount", H("tables_ctt_grm_t_above_0075"), "int", "s5_headline.csv", "tables_ctt_grm_t_above_0075", "tables with omega_t above the dichotomous reference 0.075")
val(6, "vIrwAboveDichShare", H("share_ctt_grm_t_above_0075"), "pct", "s5_headline.csv", "share_ctt_grm_t_above_0075", "the same as a percentage")
br <- rd("s5_benchmark_ratio.csv"); B <- function(r, s) br[[s]][br$ratio == r]
val(6, "vIrwBenchRatioT", B("ratio_t", "median"), "f2", "s5_benchmark_ratio.csv", "median (ratio_t)", "median ratio of empirical to simulated omega_t, S2 GRM cell nearest in N, J, K")
val(6, "vIrwBenchRatioTLo", B("ratio_t", "q25"), "f2", "s5_benchmark_ratio.csv", "q25 (ratio_t)", "its lower quartile")
val(6, "vIrwBenchRatioTHi", B("ratio_t", "q75"), "f2", "s5_benchmark_ratio.csv", "q75 (ratio_t)", "its upper quartile")
val(6, "vIrwBenchRatioC", B("ratio_c1", "median"), "f2", "s5_benchmark_ratio.csv", "median (ratio_c1)", "median ratio for omega_c")
val(6, "vIrwMedianOverfit", H("median_overfit_t"), "f3", "s5_headline.csv", "median_overfit_t", "median table-level Overfit, omega_t")
# selection (Section 6.3)
val(6, "vIrwDbicDecisive", H("share_dBIC_gt10"), "pct", "s5_headline.csv", "share_dBIC_gt10", "tables with |dBIC| > 10 (percent)")
val(6, "vIrwGrmPreferred", H("share_grm_preferred_bic"), "pct", "s5_headline.csv", "share_grm_preferred_bic", "tables in which BIC prefers the GRM (percent)")
val(6, "vIrwMedianImv", H("median_gain_per_1000") / 1000, "f4", "s5_headline.csv", "median_gain_per_1000 / 1000", "median IMV(GPCM, GRM), omega_t")
val(6, "vIrwImvQNinety", H("q90_gain_per_1000") / 1000, "f4", "s5_headline.csv", "q90_gain_per_1000 / 1000", "its 90th percentile")
# percentiles over usable tables of the table-mean IMV(GRM, NRM) and IMV(GPCM, GRM), omega_t and omega_c,
# and the share of tables in which each is positive (S4 table-level results)
p4 <- utils::read.csv(file.path(root, "report_v3", "data", "phase4_tables.csv"), stringsAsFactors = FALSE)
p4 <- p4[p4$n_folds_ok_grm >= 3 & is.finite(p4$mean_ctt_grm_c1), ]
for (cmp in list(c("grm_nrm", "GrmNrm", "IMV(GRM, NRM)"), c("gpcm_grm", "GpcmGrm", "IMV(GPCM, GRM)")))
  for (ix in list(c("t", "T", "omega_t"), c("c1", "C", "omega_c"))) {
    col <- paste0("mean_", cmp[1], "_", ix[1]); x <- p4[[col]]
    for (q in list(c(0.10, "QTen"), c(0.25, "QTwentyFive"), c(0.50, "Median"), c(0.75, "QSeventyFive"), c(0.90, "QNinety")))
      val(6, paste0("vIrw", cmp[2], ix[2], q[2]), unname(stats::quantile(x, as.numeric(q[1]), na.rm = TRUE)), "f4",
          "report_v3/data/phase4_tables.csv", sprintf("%s, quantile %s", col, q[1]),
          sprintf("%s percentile over usable tables of table-mean %s, %s", q[1], cmp[3], ix[3]),
          bound = if (cmp[2] == "GrmNrm" && ix[2] == "C" && q[2] == "QNinety") "lower")
    val(6, paste0("vIrw", cmp[2], ix[2], "Pos"), mean(x > 0, na.rm = TRUE), "pct", "report_v3/data/phase4_tables.csv", sprintf("%s > 0", col),
        sprintf("share of usable tables with %s > 0, %s (percent)", cmp[3], ix[3]))
  }
val(6, "vIrwGrmBetter", H("share_grm_predicts_better"), "pct", "s5_headline.csv", "share_grm_predicts_better", "tables in which the GRM predicts better than the GPCM (percent)")
val(6, "vIrwDecisiveSmallGainCount", H("tables_dBIC_gt10_gain_lt1"), "int", "s5_headline.csv", "tables_dBIC_gt10_gain_lt1", "tables with |dBIC| > 10 and IMV(GPCM, GRM) < 0.001, omega_t")
val(6, "vIrwDecisiveSmallGainShare", H("share_dBIC_gt10_gain_lt1"), "pct", "s5_headline.csv", "share_dBIC_gt10_gain_lt1", "the same as a percentage")
# NRM (Section 6.4)
val(6, "vIrwLrtRejectCount", H("tables_lrt_reject"), "int", "s5_headline.csv", "tables_lrt_reject", "tables in which the LRT rejects the GPCM against the NRM")
val(6, "vIrwLrtRejectShare", H("share_lrt_reject"), "pct", "s5_headline.csv", "share_lrt_reject", "the same as a percentage")
val(6, "vIrwNrmPosCount", H("tables_grm_nrm_t_pos"), "int", "s5_headline.csv", "tables_grm_nrm_t_pos", "tables with IMV(GRM, NRM) > 0 on omega_t")
val(6, "vIrwNrmPosShare", H("share_grm_nrm_t_pos"), "pct", "s5_headline.csv", "share_grm_nrm_t_pos", "the same as a percentage")
val(6, "vIrwNrmPosSmallN", H("share_grm_nrm_t_pos_below_N1000"), "pct", "s5_headline.csv", "share_grm_nrm_t_pos_below_N1000", "that share among tables with N < 1,000")
val(6, "vIrwNrmPosLargeN", H("share_grm_nrm_t_pos_above_N3000"), "pct", "s5_headline.csv", "share_grm_nrm_t_pos_above_N3000", "that share among tables with N > 3,000")
val(6, "vIrwNrmCQNinety", H("q90_grm_nrm_c1"), "f3", "s5_headline.csv", "q90_grm_nrm_c1", "90th percentile of IMV(GRM, NRM), omega_c")
val(6, "vIrwNrmTQNinety", H("q90_grm_nrm_t"), "f3", "s5_headline.csv", "q90_grm_nrm_t", "90th percentile of IMV(GRM, NRM), omega_t")
val(6, "vIrwNrmTMedian", H("median_grm_nrm_t"), "f4", "s5_headline.csv", "median_grm_nrm_t", "median IMV(GRM, NRM), omega_t")
# ordering (Section 6.5): Index 5, its null, the boundary filter
i5 <- rd("s5_index5_share.csv"); i5k <- rd("s5_index5_by_K.csv")
val(6, "vIrwIndexFiveTableShare", i5$table_weighted_share, "pct", "s5_index5_share.csv", "table_weighted_share", "share of items with Index 5 < 0, tables weighted equally")
val(6, "vIrwIndexFiveItemShare", i5$item_share, "pct", "s5_index5_share.csv", "item_share", "share of items with Index 5 < 0, items counted individually")
for (K in c(3, 7, 8)) val(6, paste0("vIrwIndexFiveK", c("3" = "Three", "7" = "Seven", "8" = "Eight")[[as.character(K)]]),
                          i5k$share_negative[i5k$K == K], "pct", "s5_index5_by_K.csv", sprintf("share_negative (K = %d)", K), sprintf("share with Index 5 < 0 at K = %d", K))
if (file.exists(file.path(TB, "s5_index5_null_by_K.csv"))) {
  nk <- rd("s5_index5_null_by_K.csv"); ng <- rd("s5_index5_null_glm.csv"); ru <- rd("s5_index5_rule_of_thumb.csv")
  val(6, "vIrwNullItems", ng$items[1], "int", "s5_index5_null_glm.csv", "items", "sampled items in the Index 5 null after the sparse-category rule")
  for (K in c(3, 6, 8)) val(6, paste0("vIrwNullK", c("3" = "Three", "6" = "Six", "8" = "Eight")[[as.character(K)]]),
                            nk$null_share[nk$K == K], "pct", "s5_index5_null_by_K.csv", sprintf("null_share (K = %d)", K), sprintf("null share of Index 5 < 0 at K = %d", K))
  val(6, "vIrwExcessMin", min(nk$excess), "pct", "s5_index5_null_by_K.csv", "excess", "smallest excess of observed over null share, over K (percentage points)")
  val(6, "vIrwExcessMax", max(nk$excess), "pct", "s5_index5_null_by_K.csv", "excess", "largest excess (percentage points)")
  val(6, "vIrwExcessWMin", min(nk$excess_w), "pct", "s5_index5_null_by_K.csv", "excess_w", "smallest excess with items reweighted to the population")
  val(6, "vIrwExcessWMax", max(nk$excess_w), "pct", "s5_index5_null_by_K.csv", "excess_w", "largest reweighted excess")
  val(6, "vIrwBelowOwnNull", ng$share_below_own_null_q05[1], "pct", "s5_index5_null_glm.csv", "share_below_own_null_q05", "sampled items below the 5th percentile of their own null")
  rv <- function(K, col) ru[[col]][ru$K == K]
  val(6, "vIrwRuleKThreeTen", rv(3, "smallest.category.0.1"), "int", "s5_index5_rule_of_thumb.csv", "smallest category 0.1 (K = 3)", "responses for a null share below 10%, K = 3, smallest category 10%")
  val(6, "vIrwRuleKFiveTen", rv(5, "smallest.category.0.1"), "int", "s5_index5_rule_of_thumb.csv", "smallest category 0.1 (K = 5)", "the same, K = 5")
  val(6, "vIrwRuleKFiveOne", rv(5, "smallest.category.0.01"), "int", "s5_index5_rule_of_thumb.csv", "smallest category 0.01 (K = 5)", "the same, K = 5, smallest category 1%")
}
fr <- rd("s5_flag_rates.csv"); F30 <- fr[fr$min_count_threshold == 30, ]
val(6, "vIrwBoundaryExcluded", F30$boundaries_excluded, "pct", "s5_flag_rates.csv", "boundaries_excluded (threshold 30)", "boundaries excluded by the 30-response filter")
bq <- rd("s5_boundary_q01.csv")
val(6, "vIrwBoundaryQExcl", bq$nrm_imv_q01[1], "f2", "s5_boundary_q01.csv", "nrm_imv_q01 (excluded)", "1st percentile of NRM boundary IMVs, excluded boundaries")
val(6, "vIrwBoundaryQKept", bq$nrm_imv_q01[2], "f2", "s5_boundary_q01.csv", "nrm_imv_q01 (retained)", "the same, retained boundaries")
val(6, "vIrwNegFlag", F30$neg_boundary_grm, "pct1", "s5_flag_rates.csv", "neg_boundary_grm (threshold 30)", "items with a GRM boundary interval entirely below zero, with the filter")
val(6, "vIrwNegFlagIndexFive", F30$neg_with_index5_negative, "pct", "s5_flag_rates.csv", "neg_with_index5_negative (threshold 30)", "of those, share with Index 5 < 0")
val(6, "vIrwWeakFlag", F30$weak_nrm, "pct", "s5_flag_rates.csv", "weak_nrm (threshold 30)", "items with an NRM boundary below 0.01, with the filter")
if (file.exists(file.path(TB, "s5_worked_example.csv"))) {
  we <- rd("s5_worked_example.csv")
  val(6, "vIrwExampleK", we$K, "int", "s5_worked_example.csv", "K", "categories of the worked example after the sparse-category rule")
  val(6, "vIrwExampleSlope", we$grm_slope, "f2", "s5_worked_example.csv", "grm_slope", "its full-data GRM slope")
  val(6, "vIrwExampleSlopeOthersMin", we$other_slopes_min, "f2", "s5_worked_example.csv", "other_slopes_min", "smallest GRM slope among the table's other items")
  val(6, "vIrwExampleSlopeOthersMax", we$other_slopes_max, "f2", "s5_worked_example.csv", "other_slopes_max", "largest such slope")
  val(6, "vIrwExampleCttGrm", we$ctt_grm_c1, "f2", "s5_worked_example.csv", "ctt_grm_c1", "its IMV(CTT, GRM), omega_c")
  val(6, "vIrwExampleGrmNrm", we$grm_nrm_c1, "f2", "s5_worked_example.csv", "grm_nrm_c1", "its IMV(GRM, NRM), omega_c")
}
# sign rule and Appendix B (Section 6.6)
sb <- rd("s5_sign_rule_by_bin.csv"); S <- function(b) sb$agree[sb$bin == b]
val(6, "vIrwSignAgree", S("all"), "pct", "s5_sign_rule_by_bin.csv", "agree (all)", "items where the rule gives the observed sign of omega_c - omega_t")
val(6, "vIrwSignItems", sb$items[sb$bin == "all"], "int", "s5_sign_rule_by_bin.csv", "items (all)", "items with a nonzero difference and a rule prediction")
val(6, "vIrwSignAgreeTableWeighted", sb$table_weighted[sb$bin == "all"], "pct", "s5_sign_rule_by_bin.csv", "table_weighted (all)", "the same, tables weighted equally")
val(6, "vIrwSignAgreeTiny", S("< 0.005"), "pct", "s5_sign_rule_by_bin.csv", "agree (< 0.005)", "agreement when |difference| < 0.005")
val(6, "vIrwSignAgreeMid", S("0.02-0.05"), "pct", "s5_sign_rule_by_bin.csv", "agree (0.02-0.05)", "agreement when |difference| is 0.02 to 0.05")
val(6, "vIrwSignAgreeLarge", S("> 0.05"), "pct", "s5_sign_rule_by_bin.csv", "agree (> 0.05)", "agreement when |difference| > 0.05")
dz <- rd("s5_sign_rule_disagreements.csv")
val(6, "vIrwSignDisSparse", dz$share_category_below_10[1], "pct", "s5_sign_rule_disagreements.csv", "share_category_below_10 (disagreements)", "disagreements > 0.01 with a category below 10 responses")
val(6, "vIrwSignAgrSparse", dz$share_category_below_10[2], "pct", "s5_sign_rule_disagreements.csv", "share_category_below_10 (agreements)", "agreements > 0.01 with such a category")
val(6, "vIrwSignDisModerate", dz$share_moderate_skew[1], "pct", "s5_sign_rule_disagreements.csv", "share_moderate_skew (disagreements)", "disagreements > 0.01 that are moderately skewed")
val(6, "vIrwSignAgrModerate", dz$share_moderate_skew[2], "pct", "s5_sign_rule_disagreements.csv", "share_moderate_skew (agreements)", "agreements > 0.01 that are moderately skewed")
ab <- rd("s5_appendixB.csv")
val(6, "vIrwTwoStageCorMin", min(ab$r), "f3", "s5_appendixB.csv", "r", "smallest correlation of the one- and two-stage omega_c over the six comparisons")
val(6, "vIrwTwoStageCorMax", max(ab$r), "f3", "s5_appendixB.csv", "r", "largest such correlation")
val(6, "vIrwTwoStageMad", ab$mad[ab$comparison == "ctt_grm"], "f3", "s5_appendixB.csv", "mad (ctt_grm)", "mean |difference| against prevalence (CTT -> GRM)")
val(6, "vIrwTwoStageSignMax", max(ab$max_abs_among_disagreements, na.rm = TRUE), "f3", "s5_appendixB.csv", "max_abs_among_disagreements",
    "largest |omega_c(1)| among sign disagreements, over the six comparisons")
# stage 3 additions
dp <- rd("s5_default_vs_pooled.csv")
val(6, "vIrwDefaultPooledMedT", stats::median(dp$rel_t, na.rm = TRUE), "pct1", "s5_default_vs_pooled.csv", "rel_t", "median relative difference of the default from the pooled value, omega_t")
val(6, "vIrwDefaultPooledMedC", stats::median(dp$rel_c, na.rm = TRUE), "pct1", "s5_default_vs_pooled.csv", "rel_c", "the same, omega_c")
bj <- rd("s5_imv_by_J.csv")
val(6, "vIrwSpearmanJT", bj$spearman_with_J[bj$index == "omega_t"][1], "f2", "s5_imv_by_J.csv", "spearman_with_J (omega_t)", "rank correlation of table-level IMV(CTT, GRM) with J, omega_t")
val(6, "vIrwSpearmanJC", bj$spearman_with_J[bj$index == "omega_c"][1], "f2", "s5_imv_by_J.csv", "spearman_with_J (omega_c)", "the same, omega_c")
mx <- rd("s5_merged_excluded.csv")
val(6, "vIrwMergedExclMedT", mx$difference[mx$quantity == "median_ctt_grm_t"], "f4", "s5_merged_excluded.csv", "difference (median_ctt_grm_t)",
    "change in the median IMV(CTT, GRM), omega_t, when merged items are excluded")
val(6, "vIrwMergedExclMedC", mx$difference[mx$quantity == "median_ctt_grm_c1"], "f4", "s5_merged_excluded.csv", "difference (median_ctt_grm_c1)", "the same, omega_c")
