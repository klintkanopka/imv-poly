# values_v3.R -- the numbers cited in the text of Sections 3 to 6, as LaTeX
# macros, computed from report_v3/tables.
#
# Usage: Rscript figures/values_v3.R
# Writes manuscript/values_v3.tex (one \newcommand per number; \input it in the
# preamble and write \vCollapseSlopeC etc. in the text) and manuscript/values_v3.md
# (each macro, its value, its source file and column, and how it is computed).
# Section 6 entries are added when the S5 tables exist (report_v3/tables/s5_*.csv).
# Appendix entries (section 9) come from figures/values_v3_appendix.R, which also
# reads report_v3/data where a statistic has no table of its own.
# Numbers in the text that are design constants or citations of other work are
# listed at the end of values_v3.md and have no macro.

root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), ".."))
TB <- file.path(root, "report_v3", "tables")
rd <- function(f) utils::read.csv(file.path(TB, f), stringsAsFactors = FALSE)

# ---- formatting ---------------------------------------------------------------------
fmt <- function(x, how) {
  s <- switch(how,
    f1 = formatC(x, format = "f", digits = 1), f2 = formatC(x, format = "f", digits = 2),
    f3 = formatC(x, format = "f", digits = 3), f4 = formatC(x, format = "f", digits = 4),
    int = formatC(round(x), format = "d", big.mark = ","),
    pct = formatC(100 * x, format = "f", digits = 0), pct1 = formatC(100 * x, format = "f", digits = 1),
    sci = { e <- floor(log10(abs(x))); m <- x / 10^e
            if (abs(m - 1) < 0.05) sprintf("10^{%d}", e) else sprintf("%s \\times 10^{%d}", formatC(m, format = "f", digits = 0), e) })
  s <- gsub(",", "{,}", s, fixed = TRUE)
  if (how == "sci") return(paste0("\\ensuremath{", s, "}"))
  if (x < 0 && grepl("[1-9]", s)) s <- paste0("\\ensuremath{-", sub("^-", "", s), "}") else s <- sub("^-", "", s)
  s
}
V <- list()
# bound = "upper" or "lower": the text uses the value as a bound, so it is rounded away from
# nearest (up for an upper bound, down for a lower one) at the format's precision; the
# Unrounded column of values_v3.md keeps the true value and the How column says so.
safe_round <- function(x, how, bound) {
  d <- c(f1 = 1, f2 = 2, f3 = 3, f4 = 4, int = 0, pct = 2, pct1 = 3)[[how]]
  s <- round(x * 10^d, 9)
  (if (bound == "upper") ceiling(s) else floor(s)) / 10^d
}
val <- function(section, name, x, how, source, column, how_computed, bound = NULL) {
  stopifnot(grepl("^v[A-Za-z]+$", name), length(x) == 1, is.finite(x))
  shown <- x
  if (!is.null(bound)) {
    stopifnot(bound %in% c("upper", "lower"))
    shown <- safe_round(x, how, bound)
    how_computed <- sprintf("%s; rounded %s, not to nearest, because the text uses it as %s bound", how_computed,
                            if (bound == "upper") "up" else "down", if (bound == "upper") "an upper" else "a lower")
  }
  V[[length(V) + 1]] <<- data.frame(section = section, macro = paste0("\\", name), value = fmt(shown, how), raw = signif(x, 6),
                                    source = source, column = column, how = how_computed, stringsAsFactors = FALSE)
}

# ---- Section 3 (S1) -----------------------------------------------------------------
c3 <- rd("collapse_convergence.csv"); c3 <- c3[c3$sequence %in% c("middle", "top", "bottom"), ]
sl <- c3[c3$f <= 0.011, ]; sl$s <- (1 - sl$r_omega_c_pairs) / sl$f
val(3, "vCollapseSlopeC", mean(tapply(sl$s, sl$sequence, stats::median)), "f1", "collapse_convergence.csv", "r_omega_c_pairs, f",
    "1 - omega_c/omega is about this times f: mean over the three sequences of the median of (1 - r_omega_c_pairs) / f for f <= 0.011")
lim <- rd("collapse_limits.csv")
val(3, "vCollapseLegacyCLimit", mean(lim$extrapolated_limit[grepl("omega_c \\(legacy\\)", lim$quantity) & lim$sequence %in% c("middle", "top", "bottom")]),
    "f2", "collapse_limits.csv", "extrapolated_limit", "count-based two-stage omega_c / omega as f -> 0, mean of the three K = 3 sequences (analytic 2/3)")
val(3, "vCollapseLegacyTTopLimit", lim$extrapolated_limit[lim$sequence == "top" & grepl("omega_t \\(legacy\\)", lim$quantity)],
    "f2", "collapse_limits.csv", "extrapolated_limit", "count-based omega_t / omega as the top category empties, K = 3 (analytic 1/2)")
k5 <- lim[grepl("^K = 5", lim$sequence) & grepl("\\(default\\)", lim$quantity), ]
val(3, "vCollapseKFiveAdoptedMaxDev", max(abs(k5$extrapolated_limit - 1)), "f3", "collapse_limits.csv", "extrapolated_limit",
    "largest |extrapolated ratio - 1| of the adopted omega_c and omega_t to their four-category values, K = 5, three sequences")
val(3, "vCollapseKFivePairsTMiddle", lim$ratio_smallest_f[lim$quantity == "K = 5 omega_t (pairs weights) / its K = 4 value"], "f2",
    "collapse_limits.csv", "ratio_smallest_f", "pairs-only omega_t / its four-category value at the smallest f, middle category empties")
val(3, "vCollapseKFiveLegacyTTop", lim$ratio_smallest_f[lim$quantity == "K = 5 omega_t (legacy) / its K = 4 value"], "f2",
    "collapse_limits.csv", "ratio_smallest_f", "count-based omega_t / its four-category value at the smallest f, top category empties")
c5 <- rd("collapse_convergence_k5.csv"); c5 <- do.call(rbind, lapply(split(c5, c5$sequence), function(d) d[which.min(d$f), ]))
val(3, "vCollapseKFiveLegacyCTwoStage", mean(c5$r_omega_c_either_2s), "f2", "collapse_convergence_k5.csv", "r_omega_c_either_2s",
    "count-based two-stage omega_c / its four-category value at the smallest f, mean of the three sequences")
e5 <- rd("e5_summary.csv"); g <- e5[e5$dgm == "grm", ]
q <- function(qn, b) g$mean[g$quantity == qn & abs(g$b2 - b) < 1e-9]
val(3, "vScanDichBalanced", mean(c(q("omega_01", 0), q("omega_02", 0))), "f2", "e5_summary.csv", "mean (omega_01, omega_02; GRM, b2 = 0)",
    "dichotomous IMV at a balanced threshold: mean of omega_01 and omega_02 at b2 = 0 (E5, GRM panel)")
val(3, "vScanDichOffCenter", mean(c(min(q("omega_01", 0.5), q("omega_02", 0.5)), min(q("omega_01", -0.5), q("omega_02", -0.5)))), "f2",
    "e5_summary.csv", "mean (omega_01, omega_02; GRM, b2 = +-0.5)",
    "dichotomous IMV at a threshold half a standard deviation off center: the lower of omega_01 and omega_02 at b2 = -0.5 and 0.5, averaged")
# cross_*: IMV of the wrong ordered model -> the true one (wrong_* is IMV(CTT, wrong model));
# the GRM point b2 = 0, where the item is dichotomous and the value is exactly 0, is left out
wr <- e5$mean[e5$quantity %in% c("cross_c1", "cross_t") & !(e5$dgm == "grm" & abs(e5$b2) < 1e-9)]
val(3, "vScanWrongMin", min(wr), "sci", "e5_summary.csv", "mean (quantity cross_c1, cross_t)", "smallest IMV of the wrong over the true ordered model, both scans and indices (GRM b2 = 0 excluded)")
val(3, "vScanWrongMax", max(wr), "sci", "e5_summary.csv", "mean (quantity cross_c1, cross_t)", "largest IMV of the wrong over the true ordered model, both scans and indices")
sr <- rd("e2_sign_regions.csv")
val(3, "vPrevSignCombos", nrow(sr), "int", "e2_sign_regions.csv", "rows", "combinations of K and c in E2")
val(3, "vPrevSignSame", sum(grepl("^same sign", sr$region_c1)), "int", "e2_sign_regions.csv", "region_c1",
    "combinations where GRM and matched GPCM give the same sign of omega_c - omega_t")
dc <- rd("e2_decomposition.csv")
val(3, "vSignRuleItems", nrow(dc), "int", "e2_decomposition.csv", "rows", "E2 items checked against the Proposition 5 rule")
val(3, "vSignRuleItemsAgree", sum(dc$sign_rule_agrees), "int", "e2_decomposition.csv", "sign_rule_agrees", "E2 items where the rule gives the sign")
s5r <- rd("e5_sign_rule.csv")
val(3, "vSignRuleScanPoints", nrow(s5r), "int", "e5_sign_rule.csv", "rows", "E5 grid points (both scans)")
three <- s5r$predicted != "tie"
val(3, "vSignRuleScanThreeCat", sum(three), "int", "e5_sign_rule.csv", "predicted",
    "grid points at which the item has three categories (the rule is not a tie)")
val(3, "vSignRuleScanAgree", sum(s5r$agrees[three]), "int", "e5_sign_rule.csv", "agrees", "of those, points where the rule gives the observed sign")
gp <- rd("e2_component_gap.csv"); gp <- gp[gp$components == "pair", ]
val(3, "vPairGap", mean(-gp$gap, na.rm = TRUE), "f3", "e2_component_gap.csv", "gap (components = pair)",
    "mean gap between the GPCM and GRM pair-component curves at matched prevalence (GPCM above)")
e3 <- rd("e3_merged_items.csv"); e3 <- e3[e3$dgm == "grm" & e3$brief_item & e3$c == 0, ]
info7 <- e3$expected_info[e3$K == 7][1]
for (r in list(c("extremes_inward", "Extremes"), c("middle_outward", "Middle"), c("most_frequent", "Frequent")))
  val(3, paste0("vMergeInfoDrop", r[2]), 1 - e3$expected_info[e3$scheme == r[1] & e3$K == 3] / info7, "pct", "e3_merged_items.csv",
      "expected_info (GRM, c = 0)", sprintf("fall in expected information from K = 7 to K = 3, rule %s", r[1]))
m <- e3[e3$K %in% c(3, 5), ]
val(3, "vMergeTMin", min(m$omega_t), "f3", "e3_merged_items.csv", "omega_t (GRM, c = 0, K = 5 and 3)", "smallest omega_t over the merges")
val(3, "vMergeTMax", max(m$omega_t), "f3", "e3_merged_items.csv", "omega_t (GRM, c = 0, K = 5 and 3)", "largest omega_t over the merges")
val(3, "vMergeCMin", min(m$omega_c1), "f3", "e3_merged_items.csv", "omega_c1 (GRM, c = 0, K = 5 and 3)", "smallest omega_c over the merges")
val(3, "vMergeCMax", max(m$omega_c1), "f3", "e3_merged_items.csv", "omega_c1 (GRM, c = 0, K = 5 and 3)", "largest omega_c over the merges")
e4 <- rd("e4_summary.csv"); e4 <- e4[e4$item %in% c("grm_c0", "grm_c1.5"), ]
val(3, "vSampleBiasCFittedSmall", -mean(e4$rel_bias[e4$index == "omega_c(1)" & e4$condition == "fitted" & e4$N == 100]), "pct",
    "e4_summary.csv", "rel_bias (omega_c(1), fitted, N = 100)", "downward relative bias of omega_c with a fitted model at N = 100, mean of the symmetric and skewed items")
val(3, "vSampleBiasCFittedFiveHundred", max(abs(e4$rel_bias[e4$index == "omega_c(1)" & e4$condition == "fitted" & e4$N == 500])), "pct1",
    "e4_summary.csv", "rel_bias (omega_c(1), fitted, N = 500)", "largest |relative bias| of omega_c with a fitted model at N = 500, both items")
val(3, "vSampleBiasTFittedFiveHundred", max(e4$rel_bias[e4$index == "omega_t" & e4$condition == "fitted" & e4$N == 500]), "pct1",
    "e4_summary.csv", "rel_bias (omega_t, fitted, N = 500)", "largest upward relative bias of omega_t with a fitted model at N = 500, both items")
e1 <- rd("e1_summary.csv"); e1 <- e1[e1$dgm == "grm" & e1$comparison == "CTT -> oracle", ]
val(3, "vRelabelKThreeSwapT", -mean(e1$d_omega_t[e1$K == 3 & e1$relabel %in% c("mid_swap", "top_swap")]), "f3", "e1_summary.csv",
    "d_omega_t (GRM, K = 3, CTT -> oracle)", "fall in oracle omega_t when two adjacent categories of a three-category item are swapped")
val(3, "vRelabelKFiveRandomT", -e1$d_omega_t[e1$K == 5 & e1$relabel == "random"], "f3", "e1_summary.csv", "d_omega_t (GRM, K = 5, random)",
    "fall in oracle omega_t under a random relabeling, K = 5")
val(3, "vRelabelKFiveTopSwapT", e1$d_omega_t[e1$K == 5 & e1$relabel == "top_swap"], "f3", "e1_summary.csv", "d_omega_t (GRM, K = 5, top_swap)",
    "rise in oracle omega_t when the top two categories are swapped, K = 5")

# ---- Section 4 (S2) -----------------------------------------------------------------
cm <- rd("s2_cell_means.csv")
rg <- function(nm, col, how, what) {
  val(4, paste0(nm, "Min"), min(cm[[col]]), how, "s2_cell_means.csv", col, paste("smallest cell mean of", what, "over the 96 cells"))
  val(4, paste0(nm, "Max"), max(cm[[col]]), how, "s2_cell_means.csv", col, paste("largest cell mean of", what, "over the 96 cells"))
}
rg("vBenchCttT", "t.ctt_true", "f2", "IMV(CTT, M*), omega_t, package default")
rg("vBenchCttC", "c1.ctt_true", "f2", "IMV(CTT, M*), omega_c, package default")
rg("vBenchOracle", "t.oracle", "f2", "the Oracle quantity, omega_t (parallel draw)")
rg("vBenchOverfit", "t.overfit", "f2", "Overfit, omega_t (in-sample minus parallel-draw out-of-sample)")
val(4, "vWrongTrueMaxT", max(cm$t.wrong_true), "f3", "s2_cell_means.csv", "t.wrong_true", "largest cell mean of IMV(Mbar, M*), omega_t")
val(4, "vWrongTrueMaxC", max(cm$c1.wrong_true), "f3", "s2_cell_means.csv", "c1.wrong_true", "largest cell mean of IMV(Mbar, M*), omega_c")
val(4, "vTrueNrmNegativeCells", sum(cm$t.true_nrm < 0), "int", "s2_cell_means.csv", "t.true_nrm", "cells in which IMV(M*, NRM) on omega_t is negative (of 96)")
ev <- rd("s2_eval_scheme_cells.csv"); ev <- ev[ev$N >= 500, ]
for (J in c(10, 25)) for (ix in c("omega_t", "omega_c")) {
  nm <- paste0("vEvalGapJ", if (J == 10) "Ten" else "TwentyFive", if (ix == "omega_t") "T" else "C")
  val(4, nm, -mean(ev$rel_diff_parallel[ev$J == J & ev$index == ix]), "pct1", "s2_eval_scheme_cells.csv", "rel_diff_parallel (N >= 500)",
      sprintf("mean shortfall of the package default below the parallel draw, J = %d, %s, cells with N >= 500", J, ix))
}
ep <- rd("s2_eval_scheme.csv"); ep <- ep[ep$N >= 500, ]
val(4, "vEvalPooledMaxRel", max(abs(ep$rel_diff_pooled)), "pct1", "s2_eval_scheme.csv", "rel_diff_pooled (N >= 500)",
    "largest |relative difference| between the default and the pooled out-of-fold value, rows with N >= 500")
sel <- rd("s2_selection.csv")
sa <- function(N, J = "all", dgm = "all") sel[sel$dgm == dgm & sel$N == N & sel$J == J, ]
val(4, "vBicDecisiveFiveHundred", sa("500")$bic_decisive, "pct", "s2_selection.csv", "bic_decisive (N = 500)", "share of replications with |dBIC| > 10 at N = 500")
val(4, "vMedianAbsDbicTwentyFiveHundred", sa("2500")$median_abs_dbic, "int", "s2_selection.csv", "median_abs_dbic (N = 2,500)", "median |dBIC| at N = 2,500")
val(4, "vBicGainBelowOneAll", sa("all")$bic_decisive_gain_below_1, "pct", "s2_selection.csv", "bic_decisive_gain_below_1 (all)",
    "share of all replications with |dBIC| > 10 and IMV(Mbar, M*) < 0.001, omega_t")
val(4, "vBicGainBelowOneLarge", sa("2500", "25")$bic_decisive_gain_below_1, "pct", "s2_selection.csv", "bic_decisive_gain_below_1 (N = 2,500, J = 25)",
    "the same share at N = 2,500 and J = 25")
lr <- rd("s2_lrt_by_k.csv")$lrt_reject
val(4, "vLrtRejectMin", min(lr), "pct", "s2_lrt_by_k.csv", "lrt_reject (GRM data, by K)", "smallest share of LRT rejections of the GPCM against the NRM, GRM data, over K")
val(4, "vLrtRejectMax", max(lr), "pct", "s2_lrt_by_k.csv", "lrt_reject (GRM data, by K)", "largest such share")
val(4, "vSTwoReps", sa("all")$reps / 96, "int", "s2_selection.csv", "reps (all) / 96", "replications per cell")

# ---- Section 5 (S3) -----------------------------------------------------------------
s3 <- rd("s3_summary.csv"); g5 <- function(dep, N, tgt, col) s3[[col]][s3$departure == dep & s3$N == N & s3$target == tgt]
val(5, "vOrderLabelledBest", mean(s3$labelled_order_best[!s3$target & s3$N == 2500]), "pct", "s3_summary.csv", "labelled_order_best (clean, N = 2,500)",
    "share of clean items whose labeled order maximizes omega_t of the NRM, N = 2,500, mean over departures")
dt <- rd("p3b_detection.csv"); au <- dt$AUC[dt$quantity %in% c("Index 5 (negated)", "Index 6 (negated)") & dt$departure %in% c("D1", "D3") & dt$N >= 1000]
val(5, "vIndexAucMin", min(au), "f2", "p3b_detection.csv", "AUC (Index 5, 6; D1, D3; N >= 1,000)", "smallest AUC")
val(5, "vIndexAucMax", max(au), "f2", "p3b_detection.csv", "AUC (Index 5, 6; D1, D3; N >= 1,000)", "largest AUC")
for (d in c("D1", "D2", "D3")) val(5, paste0("vPremium", c(D1 = "DOne", D2 = "DTwo", D3 = "DThree")[[d]]), g5(d, 2500, TRUE, "premium_grm_c1"), "f3",
                                   "s3_summary.csv", "premium_grm_c1 (target, N = 2,500)", sprintf("mean premium IMV(GRM, NRM), omega_c, %s targets, N = 2,500", d))
fp <- rd("s3_premium_fpr.csv")
val(5, "vPremiumFprClean", fp$fpr[fp$departure == "D0" & fp$N == 2500], "pct", "s3_premium_fpr.csv", "fpr (D0, N = 2,500)",
    "false-positive rate of premium > 0 on clean items when the targets are clean, N = 2,500")
val(5, "vPremiumFprDThree", fp$fpr[fp$departure == "D3" & fp$N == 2500], "pct", "s3_premium_fpr.csv", "fpr (D3, N = 2,500)",
    "the same rate when D3 items share the ability estimate")
val(5, "vBoundaryDTwoEmpty", g5("D2", 2500, TRUE, "sep_nrm_23"), "f4", "s3_summary.csv", "sep_nrm_23 (D2 target, N = 2,500)", "NRM boundary 2|3 of D2 targets")
val(5, "vBoundaryDTwoOthers", mean(c(g5("D2", 2500, TRUE, "sep_nrm_01"), g5("D2", 2500, TRUE, "sep_nrm_12"), g5("D2", 2500, TRUE, "sep_nrm_34"))), "f2",
    "s3_summary.csv", "sep_nrm_01, 12, 34 (D2 target, N = 2,500)", "mean of the other NRM boundaries of D2 targets")
val(5, "vBoundaryDOneGrm", g5("D1", 2500, TRUE, "sep_grm_23"), "f3", "s3_summary.csv", "sep_grm_23 (D1 target, N = 2,500)", "GRM boundary 2|3 of D1 targets")
f5 <- rd("p3b_fpr_old_new.csv"); nb <- f5$rate_new[f5$quantity == "negative GRM boundary (bootstrap)"]
val(5, "vNegBoundaryFprMin", min(nb), "pct1", "p3b_fpr_old_new.csv", "rate_new (negative GRM boundary)", "smallest false-positive rate of the bootstrap rule over N")
val(5, "vNegBoundaryFprMax", max(nb), "pct1", "p3b_fpr_old_new.csv", "rate_new (negative GRM boundary)", "largest false-positive rate of the bootstrap rule over N")
co <- rd("compare_old_new.csv")
val(5, "vNegBoundaryDOneLarge", co$new[co$output == "Figure 5" & co$key == "D1 N2500" & co$quantity == "detection: negative GRM boundary (bootstrap)"], "pct",
    "compare_old_new.csv", "new (Figure 5, D1 N2500, negative GRM boundary)", "share of D1 targets the bootstrap rule detects at N = 2,500")
fl <- rd("s3_nrm_boundary_flags.csv")
val(5, "vWeakBoundaryClean", mean(fl$includes_zero[fl$items == "clean" & fl$N == 2500]), "pct", "s3_nrm_boundary_flags.csv", "includes_zero (clean, N = 2,500)",
    "share of clean-item NRM boundaries whose bootstrap interval includes zero, N = 2,500")

# ---- Section 6 (S4, S5): added after S5 ------------------------------------------------
s6 <- file.path(root, "figures", "values_v3_s6.R")
if (file.exists(s6) && file.exists(file.path(TB, "s5_headline.csv"))) source(s6, local = TRUE)

# ---- close-out additions (estimation counts, checks, tasks A, B and D) -------------------
if (file.exists(file.path(TB, "estimation_counts.csv"))) source(file.path(root, "figures", "values_v3_closeout.R"), local = TRUE)

# ---- appendix statistics (section 9 = Appendix)
source(file.path(root, "figures", "values_v3_appendix.R"), local = TRUE)

# ---- Figure 5 clusters, Section 4.5 table, and later additions ------------------------------
if (file.exists(file.path(TB, "s3_ordering_table.csv"))) source(file.path(root, "figures", "values_v3_revision.R"), local = TRUE)

# ---- write ----------------------------------------------------------------------------
V <- do.call(rbind, V)
secname <- function(s) if (s == 9) "Appendix" else paste("Section", s)
if (anyDuplicated(V$macro)) stop("duplicated macro: ", V$macro[duplicated(V$macro)][1])
tex <- c("% values_v3.tex -- numbers cited in the text, generated by figures/values_v3.R from report_v3/tables.",
         "% Do not edit by hand; rerun the script. Sources: values_v3.md.",
         unlist(lapply(split(V, V$section), function(d) c(sprintf("%% %s", secname(d$section[1])),
           sprintf("\\newcommand{%s}{%s}", d$macro, d$value)))))
dir.create(file.path(root, "manuscript"), showWarnings = FALSE)
writeLines(tex, file.path(root, "manuscript", "values_v3.tex"))
md <- c("# Values cited in the text (values_v3.tex)", "",
        "Generated by `figures/values_v3.R` from `report_v3/tables/` (Appendix entries also from `report_v3/data/`); do not edit by hand. Each macro gives the value as typeset, the unrounded value, its source file and column, and how it is computed.", "")
for (d in split(V, V$section)) {
  md <- c(md, sprintf("## %s", secname(d$section[1])), "", "| Macro | Value | Unrounded | Source | Column | How |", "|---|---|---|---|---|---|",
          sprintf("| `%s` | %s | %s | `%s` | %s | %s |", d$macro, gsub("\\\\ensuremath\\{|\\}$", "", d$value), d$raw, d$source, d$column, d$how), "")
}
md <- c(md, "## Numbers in the text without a macro", "",
        "- Design constants, set in code rather than estimated: N = 200,000 and 500 replications (S1, `s1/common.R`); the E5 scan, N = 2,000 (`s1/e5.R`); the S2 grid (N, J, K, profiles; `phase3/design.R`); the S3 design (15 items, 3 targets, N grid; `R/multi_item.R`); 5 folds, threshold 5 for merging, 2,000 EM cycles, 200 bootstrap resamples.",
        "- Values cited from other work: the dichotomous benchmark 0.075 of Domingue et al. (irtimv).",
        "- Analytic limits stated as fractions (2/3, 1/2): their simulated counterparts are `\\vCollapseLegacyCLimit` and `\\vCollapseLegacyTTopLimit`.")
writeLines(md, file.path(root, "manuscript", "values_v3.md"))
message(sprintf("wrote manuscript/values_v3.tex and values_v3.md: %d macros (%s)", nrow(V),
                paste(sprintf("%s: %d", vapply(as.numeric(names(table(V$section))), secname, ""), table(V$section)), collapse = ", ")))
