# tab_S5_index5_null.R -- Table S5 (Appendix F): the item-specific null for Index 5.
# Inputs: report/data/phase5/index5_excess_by_K.csv (observed and null shares of
# Index 5 < 0 by K, excess with 95% bootstrap interval over items, share below the
# item's own null 5th percentile); report/data/phase5/index5_rule_of_thumb.csv
# (responses per item for a null share below 10%, by smallest-category share).
# Unweighted (table-balanced sample) columns, as in the Phase 5 report.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

ex <- utils::read.csv(rd("phase5", "index5_excess_by_K.csv"))
ru <- utils::read.csv(rd("phase5", "index5_rule_of_thumb.csv"), check.names = FALSE)
d <- merge(ex, ru, by = "K")
tab <- data.frame(K = d$K, obs = f2(d$observed_share), null = f2(d$null_share),
                  excess = sprintf("%s [%s, %s]", f2(d$excess), f2(d$excess_lo), f2(d$excess_hi)),
                  item = f2(d$item_level_excess_rate),
                  r10 = cnt(d[["smallest category 0.1"]]), r05 = cnt(d[["smallest category 0.05"]]), r01 = cnt(d[["smallest category 0.01"]]))
write_tabular(tab, "tab_S5_index5_null.tex", "rrrlrrrr",
  header = c("& \\multicolumn{4}{c}{Share of items with Index 5 $< 0$} & \\multicolumn{3}{c}{Responses per item, smallest category} \\\\",
             "\\cmidrule(lr){2-5} \\cmidrule(lr){6-8}",
             "$K$ & Observed & Null & Excess [95\\% CI] & Below own null & 0.10 & 0.05 & 0.01 \\\\"))
