# values.R -- the numbers of study S6 (plug-in against marginal predictions)
# as LaTeX macros, computed from report_v3/tables/s6_*.csv only.
#
# Usage: Rscript s6/values.R   (after s6/collect.R for parts A, B and C)
# Writes manuscript/values_s6.tex (one \newcommand per number, separate from
# values_v3.tex) and manuscript/values_s6.md (each macro, its value, source file
# and column, and how it is computed). Formatting as figures/values_v3.R.
# Unless stated, values are the package default (mean over folds), all items,
# and omega_t; "relative difference" is (marginal - plug-in) / |plug-in|.

root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), ".."))
TB <- file.path(root, "report_v3", "tables")
rd <- function(f) utils::read.csv(file.path(TB, f), stringsAsFactors = FALSE)

fmt <- function(x, how) {
  if (how == "sci" && x == 0) return("0")   # gate differences can be exactly 0
  s <- switch(how,
    f1 = formatC(x, format = "f", digits = 1), f2 = formatC(x, format = "f", digits = 2),
    f3 = formatC(x, format = "f", digits = 3), f4 = formatC(x, format = "f", digits = 4),
    g3 = formatC(signif(x, 3), format = "fg", digits = 3, flag = "#"),   # three significant digits, fixed notation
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
val <- function(part, name, x, how, source, column, how_computed) {
  stopifnot(grepl("^v[A-Za-z]+$", name), length(x) == 1, is.finite(x))
  V[[length(V) + 1]] <<- data.frame(part = part, macro = paste0("\\", name), value = fmt(x, how), raw = signif(x, 6),
                                    source = source, column = column, how = how_computed, stringsAsFactors = FALSE)
}

# ---- gates ---------------------------------------------------------------------------
g <- rd("s6_gates.csv")
for (gt in c("M1", "M2", "M3")) {
  nm <- c(M1 = "One", M2 = "Two", M3 = "Three")[[gt]]
  val("gates", paste0("vSixGateM", nm, "Checks"), sum(g$gate == gt), "int", "s6_gates.csv", "gate", paste("checks of gate", gt))
  val("gates", paste0("vSixGateM", nm, "MaxDiff"), max(g$max_abs_diff[g$gate == gt]), "sci", "s6_gates.csv", "max_abs_diff",
      paste("largest absolute difference over the checks of gate", gt))
}

# ---- Part A --------------------------------------------------------------------------
a <- rd("s6_partA_cells.csv"); a <- a[a$scope == "all" & a$estimator == "default", ]
roles <- c(ctt_true = "CttTrue", wrong_true = "WrongTrue", true_nrm = "TrueNrm", gpcm_grm = "GpcmGrm")
for (r in names(roles)) for (ix in c("c", "t")) {
  d <- a[a$role == r & a$index == ix, ]
  sfx <- paste0(roles[[r]], toupper(ix))
  # IMV(GPCM, GRM) favours the generating model with opposite signs on GRM and GPCM
  # data, so its means are given per generating model (12 cells each)
  groups <- if (r == "gpcm_grm") list(GrmData = d$dgm == "grm", GpcmData = d$dgm == "gpcm") else list(rep(TRUE, nrow(d)))
  for (gn in seq_along(groups)) {
    g <- groups[[gn]]; gs <- if (is.null(names(groups))) "" else names(groups)[gn]
    gd <- if (gs == "") "the 24 cells" else paste("the 12 cells with", tolower(sub("Data", "", gs)), "data")
    val("A", paste0("vSixA", sfx, "Plugin", gs), mean(d$mean_plugin[g]), "g3", "s6_partA_cells.csv", "mean_plugin",
        paste("mean over", gd, "of the plug-in cell mean,", r, "index", ix))
    val("A", paste0("vSixA", sfx, "Marginal", gs), mean(d$mean_marginal[g]), "g3", "s6_partA_cells.csv", "mean_marginal",
        paste("mean over", gd, "of the marginal cell mean,", r, "index", ix))
  }
  val("A", paste0("vSixA", sfx, "RelDiffMax"), max(abs(d$rel_diff)), "pct1", "s6_partA_cells.csv", "rel_diff",
      paste("largest |relative difference| of the cell means over the 24 cells (percent),", r, "index", ix))
  val("A", paste0("vSixA", sfx, "SignChanges"), sum(d$sign_change), "int", "s6_partA_cells.csv", "sign_change",
      paste("cells whose mean changes sign between plug-in and marginal,", r, "index", ix))
}
for (r in c("wrong_true", "true_nrm")) for (p in c("plugin", "marginal")) {
  d <- a[a$role == r & a$index == "t", ]
  val("A", paste0("vSixA", roles[[r]], "Favors", tools::toTitleCase(p)), stats::weighted.mean(d[[paste0("favors_generating_", p)]], d$reps),
      "pct", "s6_partA_cells.csv", paste0("favors_generating_", p),
      paste("share of replications favoring the generating model (percent), all cells, omega_t,", r, p))
}
ct <- a[a$role == "ctt_true" & a$index == "t", ]
val("A", "vSixACttTrueTRelDiffMean", mean(ct$rel_diff), "pct1", "s6_partA_cells.csv", "rel_diff",
    "mean over the 24 cells of the relative difference of IMV(CTT, generating model), omega_t (percent)")

# ---- Part B --------------------------------------------------------------------------
b <- rd("s6_partB_items.csv"); b <- b[b$estimator == "default", ]
for (p in c("plugin", "marginal", "known")) for (ix in c("c", "t")) {
  d <- b[b$item == "5" & b$prediction == p & b$index == ix, ]
  val("B", paste0("vSixBItemFive", tools::toTitleCase(p), toupper(ix)), d$mean, "g3", "s6_partB_items.csv", "mean",
      paste("IMV(true, misspecified) of the fifth item (slope 8 vs 1.2), mean over 20 replications,", p, "prediction, index", ix))
  val("B", paste0("vSixBItemFive", tools::toTitleCase(p), toupper(ix), "Share"), d$share_mis_better, "pct", "s6_partB_items.csv",
      "share_mis_better", paste("replications in which the misspecified model predicts the fifth item better (percent),", p, "index", ix))
}

# ---- Part C --------------------------------------------------------------------------
h <- rd("s6_partC_headline.csv")
hq <- c(median_ctt_grm_t = "MedianCttGrmT", median_overfit_t = "MedianOverfitT",
        share_grm_predicts_better = "ShareGrmBetter", share_grm_nrm_t_pos = "ShareNrmPositive", median_gpcm_grm_t = "MedianGpcmGrmT")
val("C", "vSixCTables", h$tables[1], "int", "s6_partC_headline.csv", "tables", "IRW tables in the S6 sample with results")
for (q in names(hq)) for (p in c("plugin", "marginal")) {
  x <- h[[p]][h$quantity == q]
  how <- if (grepl("^share", q)) "pct" else if (grepl("gpcm_grm", q)) "g3" else "f3"
  val("C", paste0("vSixC", hq[[q]], tools::toTitleCase(p)), x, how, "s6_partC_headline.csv", p, paste(q, "on the sampled tables,", p))
}
pc <- rd("s6_partC_plugin_check.csv")
val("C", "vSixCPluginMaxDiff", pc$max_abs_diff, "sci", "s6_partC_plugin_check.csv", "max_abs_diff",
    "largest difference between the S6 plug-in table values and the stored S4 values, every sampled table")
sl <- rd("s6_partC_items_vs_slope.csv")
r1 <- sl[sl$comparison == "ctt_grm" & sl$index == "t" & sl$bin == "Spearman correlation with slope_grm", ]
val("C", "vSixCCorrSlope", r1$mean_diff, "f2", "s6_partC_items_vs_slope.csv", "mean_diff (Spearman row)",
    "Spearman correlation of the item-level difference in IMV(CTT, GRM), omega_t, with the item's GRM slope")
jj <- rd("s6_partC_items_vs_J.csv")
r2 <- jj[jj$comparison == "ctt_grm" & jj$index == "t" & jj$bin == "Spearman correlation with J_poly", ]
val("C", "vSixCCorrJ", r2$mean_diff, "f2", "s6_partC_items_vs_J.csv", "mean_diff (Spearman row)",
    "Spearman correlation of the item-level difference in IMV(CTT, GRM), omega_t, with the table's number of polytomous items")

# ---- wrap-up additions ----------------------------------------------------------------
# Part A by J and N: IMV(CTT, generating model), the rows of tab_marginal.tex
# (figures/tab_marginal.R; same rounding: 3 decimals, relative difference in percent to 1 decimal)
jn <- rd("s6_partA_by_JN.csv")
jn <- jn[jn$role == "ctt_true" & jn$scope == "all" & jn$estimator == "default", ]
words <- c("10" = "Ten", "25" = "TwentyFive", "500" = "FiveHundred", "2500" = "TwentyFiveHundred")
for (i in seq_len(nrow(jn))) {
  d <- jn[i, ]
  sfx <- paste0("CttTrue", toupper(d$index), "J", words[[as.character(d$J)]], "N", words[[as.character(d$N)]])
  lab <- sprintf("IMV(CTT, generating model), J = %d, N = %d, index %s, mean over the %d cells", d$J, d$N, d$index, d$cells)
  val("A", paste0("vSixA", sfx, "Plugin"), d$mean_plugin, "f3", "s6_partA_by_JN.csv", "mean_plugin", paste(lab, "(plug-in)"))
  val("A", paste0("vSixA", sfx, "Marginal"), d$mean_marginal, "f3", "s6_partA_by_JN.csv", "mean_marginal", paste(lab, "(marginal)"))
  val("A", paste0("vSixA", sfx, "RelDiff"), d$rel_diff, "pct1", "s6_partA_by_JN.csv", "rel_diff", paste(lab, "(relative difference, percent)"))
}

# Part C headline rows not covered above
for (p in c("plugin", "marginal")) {
  val("C", paste0("vSixCMedianCttGrmC", tools::toTitleCase(p)), h[[p]][h$quantity == "median_ctt_grm_c1"], "f3", "s6_partC_headline.csv", p,
      paste("median_ctt_grm_c1 (omega_c) on the sampled tables,", p))
  val("C", paste0("vSixCShareDecisiveSmallGain", tools::toTitleCase(p)), h[[p]][h$quantity == "share_dBIC_gt10_gain_lt1"], "pct",
      "s6_partC_headline.csv", p, paste("share of tables with |Delta BIC| > 10 and IMV(GPCM, GRM) < 0.001 (percent),", p))
}
gb <- h[h$quantity == "share_grm_predicts_better", ]
val("C", "vSixCShareGrmBetterDiff", gb$difference, "pct1", "s6_partC_headline.csv", "difference",
    "change (marginal - plug-in) in the share of tables where the GRM predicts better than the GPCM (percentage points)")
val("C", "vSixCShareGrmBetterDiffSe", gb$bootstrap_se_difference, "pct1", "s6_partC_headline.csv", "bootstrap_se_difference",
    "bootstrap SE of that change (500 resamples of tables, seed 6; percentage points)")

# Part C item-level differences (marginal - plug-in) in IMV(CTT, GRM), pooled out-of-fold,
# by GRM slope band and by J_poly band
bands <- list(list(f = "s6_partC_items_vs_slope.csv", b = c("<1" = "SlopeBelowOne", "1-1.5" = "SlopeOneToOneHalf", "1.5-2" = "SlopeOneHalfToTwo",
                                                          "2-3" = "SlopeTwoToThree", ">3" = "SlopeAboveThree"), what = "GRM slope"),
              list(f = "s6_partC_items_vs_J.csv", b = c("J<=8" = "JUpToEight", "J9-20" = "JNineToTwenty", "J>20" = "JAboveTwenty"), what = "J_poly"))
for (bd in bands) {
  tb <- rd(bd$f)
  for (ix in c("t", "c1")) for (bn in names(bd$b)) {
    d <- tb[tb$comparison == "ctt_grm" & tb$index == ix & tb$bin == bn, ]
    val("C", paste0("vSixCItemDiff", bd$b[[bn]], if (ix == "t") "T" else "C"), d$mean_diff, "f4", bd$f, "mean_diff",
        sprintf("mean item-level difference (marginal - plug-in) in IMV(CTT, GRM), %s, %s %s (%d items)",
                if (ix == "t") "omega_t" else "omega_c(1)", bd$what, bn, d$items))
  }
}

V <- do.call(rbind, V)
tex <- c("% values_s6.tex -- generated by s6/values.R from report_v3/tables/s6_*.csv; do not edit by hand.",
         sprintf("\\newcommand{%s}{%s}", V$macro, V$value))
dir.create(file.path(root, "manuscript"), showWarnings = FALSE)
writeLines(tex, file.path(root, "manuscript", "values_s6.tex"))
md <- c("# Values of study S6 (plug-in against marginal predictions)", "",
        "Generated by `s6/values.R` from `report_v3/tables/s6_*.csv`. Defaults: package default (mean over folds), all items, omega_t.", "",
        "| Part | Macro | Value | Unrounded | Source | Column | How |", "|---|---|---|---|---|---|---|",
        sprintf("| %s | `%s` | %s | %s | `%s` | %s | %s |", V$part, V$macro, V$value, V$raw, V$source, V$column, V$how))
writeLines(md, file.path(root, "manuscript", "values_s6.md"))
message(sprintf("%d macros written to manuscript/values_s6.tex", nrow(V)))
