# tab_A_fpr.R -- appendix: false-positive rate on clean items (items 4-15 of S3,
# every departure) of every ordering diagnostic, by N.
# Input: report_v3/tables/p3b_fpr_old_new.csv (s23/stage3_checks.R), rate_new.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

fp <- utils::read.csv(rt("p3b_fpr_old_new.csv"), stringsAsFactors = FALSE)
# Indices 5 and 6 flag below a threshold set for a 5 percent rate on clean items at N = 1,000
lab <- c("Index 5 (negated)" = "Index 5 (threshold set at $N = 1{,}000$)", "Index 6 (negated)" = "Index 6 (threshold set at $N = 1{,}000$)",
         "premium omega_t (GRM -> NRM)" = "Premium, $\\ot$, GRM$\\to$NRM",
         "premium omega_c(1) (GRM -> NRM)" = "Premium, $\\oc$, GRM$\\to$NRM",
         "premium omega_c(1) (GPCM -> NRM)" = "Premium, $\\oc$, GPCM$\\to$NRM",
         "negative GRM boundary (bootstrap)" = "Negative GRM boundary (bootstrap)",
         "weak NRM boundary (absolute)" = "Weak NRM boundary ($< 0.01$)",
         "min adjacent (GRM profile)" = "Smallest adjacent boundary, GRM profile",
         "min adjacent (NRM profile)" = "Smallest adjacent boundary, NRM profile",
         "order recovery gap" = "Order recovery gap")
stopifnot(setequal(unique(fp$quantity), names(lab)), nrow(fp) == 40)
Ns <- sort(unique(fp$N))
tab <- do.call(rbind, lapply(names(lab), function(q) {
  d <- fp[fp$quantity == q, ]; d <- d[match(Ns, d$N), ]
  data.frame(t(c(lab[[q]], num(100 * d$rate_new, 1))))
}))
write_tabular(tab, "tab_A_fpr.tex", tight(c("l", rep("r", length(Ns))), "6pt"),
  header = c(sprintf("& \\multicolumn{%d}{c}{$N$} \\\\", length(Ns)), sprintf("\\cmidrule(lr){2-%d}", length(Ns) + 1),
             paste0("Diagnostic & ", paste(cnt(Ns), collapse = " & "), " \\\\")))
