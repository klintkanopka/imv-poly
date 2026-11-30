# tab_A_pooled_irw.R -- appendix: default against pooled scoring of IMV(CTT, GRM)
# in the IRW tables, by N band: quantiles of the relative difference
# (default - pooled) / pooled, in percent, and the share of tables beyond 5 percent.
# Input: report_v3/tables/s5_default_vs_pooled_by_N.csv (s5/analyze.R).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

dn <- utils::read.csv(rt("s5_default_vs_pooled_by_N.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(dn) == 10)
p <- function(x) num(100 * x, 1)
dn <- dn[order(match(dn$index, c("omega_t", "omega_c"))), ]
tab <- data.frame(N = gsub(",", "{,}", sub("-", "--", dn$N_bin, fixed = TRUE), fixed = TRUE), tables = cnt(dn$tables),
                  q10 = p(dn$q10), q25 = p(dn$q25), med = p(dn$median), q75 = p(dn$q75), q90 = p(dn$q90),
                  gt5 = num(100 * dn$share_abs_gt_5pct, 0))
write_tabular(tab, "tab_A_pooled_irw.tex", tight(c("l", rep("r", 7)), "6pt"),
  header = c("& & \\multicolumn{5}{c}{Relative difference (\\%), quantiles} & Tables beyond \\\\", "\\cmidrule(lr){3-7}",
             "$N$ & Tables & 10th & 25th & 50th & 75th & 90th & $\\pm 5\\%$ (\\%) \\\\"),
  blocks = ifelse(dn$index == "omega_t", "$\\ot$", "$\\oc$"))
