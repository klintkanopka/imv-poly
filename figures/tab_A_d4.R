# tab_A_d4.R -- appendix: reach of the sparse-category rule (D4) in the IRW at
# thresholds 2, 5 (used) and 10: items and tables affected, items made
# dichotomous or dropped, and responses recoded.
# Input: report_v3/s4_pilot/d4_counts.csv (s4/d4_counts.R), read from the
# repository root rather than FIG_RT.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

d4 <- utils::read.csv(file.path(ROOT, "report_v3", "s4_pilot", "d4_counts.csv"), stringsAsFactors = FALSE)
stopifnot(identical(d4$threshold, c(2L, 5L, 10L)), length(unique(d4$tables)) == 1)
tab <- data.frame(th = ifelse(d4$threshold == 5, "5 (used)", d4$threshold),
                  merged = cnt(d4$items_poly_merged), pm = num(100 * d4$items_poly_merged / d4$items_poly, 1),
                  tables = cnt(d4$tables_affected), dich = cnt(d4$items_dichotomized), drop = cnt(d4$items_dropped),
                  rec = cnt(d4$responses_recoded), share = num(100 * d4$share_recoded, 3))
write_tabular(tab, "tab_A_d4.tex", tight(c("l", rep("r", 7)), "5pt"),
  header = c("& \\multicolumn{2}{c}{Polytomous} & & Made & & \\multicolumn{2}{c}{Responses} \\\\",
             "& \\multicolumn{2}{c}{items merged} & Tables & dichot- & Items & \\multicolumn{2}{c}{recoded} \\\\",
             "\\cmidrule(lr){2-3} \\cmidrule(lr){7-8}",
             "Threshold & Items & \\% & affected & omous & dropped & Number & \\% \\\\"))
message(sprintf("D4 counts over %s tables, %s items (%s polytomous)", d4$tables[1], d4$items[1], d4$items_poly[1]))
