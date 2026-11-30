# tab_merging.R -- Table 1 (Section 3.4): a seven-category GRM item merged to
# five and three categories by three rules, c = 0 and c = 1.5.
# Input: report/tables/e3_merged_items.csv (Phase 1-2 E3, oracle, N = 200,000).
# Surviving thresholds are the item's original K = 7 boundaries, numbered
# 0 to 5 as in E3 (boundary k separates categories k and k + 1).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

e3 <- utils::read.csv(rt("e3_merged_items.csv"), stringsAsFactors = FALSE)
e3 <- e3[e3$dgm == "grm" & e3$brief_item, ]
rules <- c(extremes_inward = "Extremes in", middle_outward = "Middle out", most_frequent = "Most frequent")
rows <- do.call(rbind, lapply(c(0, 1.5), function(cc) {
  d <- e3[e3$c == cc, ]
  full <- d[d$K == 7, ][1, ]
  merged <- do.call(rbind, lapply(names(rules), function(r) d[d$scheme == r & d$K %in% c(5, 3), ][order(-d$K[d$scheme == r & d$K %in% c(5, 3)]), ]))
  out <- rbind(transform(full, rule = "none"), transform(merged, rule = rules[merged$scheme]))
  out$c <- cc
  out
}))
tab <- data.frame(Rule = rows$rule, K = rows$K, Information = f3(rows$expected_info),
                  oc = f3(rows$omega_c1), ot = f3(rows$omega_t),
                  Surv = gsub(",", ", ", rows$surviving_thresholds))
write_tabular(tab, "tab_merging.tex", "llrrrl",
  header = "Rule & $K$ & Information & $\\oc$ & $\\ot$ & Surviving thresholds \\\\",
  blocks = ifelse(rows$c == 0, "$c = 0$", "$c = 1.5$"))
