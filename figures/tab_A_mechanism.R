# tab_A_mechanism.R -- appendix: the mechanism check of S2 (s23/mechanism.R), by
# cell and index. Six S2 cells (GRM data, N = 1,000), 200 replications each; the
# fresh draw is scored with IMV(CTT, GRM) from the full-data fits, with ability
# from (i) all of the respondent's training responses, (ii) all but the scored
# item, (iii) the responses outside the scored response's fold; beside the S2
# package default and pooled values of the same cells. Means over replications.
# Input: report_v3/tables/mechanism_summary.csv.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

mc <- utils::read.csv(rt("mechanism_summary.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(mc) == 12, all(mc$reps == 200))
mc <- mc[order(match(mc$index, c("omega_t", "omega_c")), mc$J, mc$K), ]
tab <- data.frame(J = ifelse(!duplicated(paste(mc$index, mc$J)), mc$J, ""), K = mc$K,
                  profile = c(symmetric = "Sym.", skewed = "Skew.")[mc$profile],
                  i = f3(mc$i), ii = f3(mc$ii), iii = f3(mc$iii), default = f3(mc$default), pooled = f3(mc$pooled))
write_tabular(tab, "tab_A_mechanism.tex", tight(c("r", "r", "l", rep("r", 5)), "5pt"),
  header = c("& & & \\multicolumn{3}{c}{Parallel draw, ability from} & \\multicolumn{2}{c}{Cross-validated} \\\\",
             "\\cmidrule(lr){4-6} \\cmidrule(lr){7-8}",
             "$J$ & $K$ & Profile & All responses & Without the item & Outside the fold & Cross-validated & Pooled \\\\"),
  blocks = ifelse(mc$index == "omega_t", "$\\ot$", "$\\oc$"))
