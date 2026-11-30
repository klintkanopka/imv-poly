# tab_A_scheme.R -- appendix: the evaluation schemes of S2 compared, by index, K,
# frequency profile and N, each row the equal-weight mean over the four cells of
# that row (2 generating models x 2 test lengths).
# Input: report_v3/tables/s2_eval_scheme_cells.csv (s23/analyze.R): the package
# default (five folds, item values averaged), pooled out-of-fold predictions and
# a parallel draw scored with the full-data fit, means over 200 replications.
# Relative differences: (default - other) / other, in percent, per cell, then averaged.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

ev <- utils::read.csv(rt("s2_eval_scheme_cells.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(ev) == 192, all(ev$reps == 200))
qs <- c("default", "pooled", "parallel", "rel_diff_pooled", "rel_diff_parallel")
m <- aggregate(ev[, qs], ev[, c("index", "K", "profile", "N")], mean)
cells <- aggregate(cell ~ index + K + profile + N, ev, length)
stopifnot(all(cells$cell == 4))
g <- unique(m[, c("K", "profile", "N")])
g <- g[order(g$K, match(g$profile, c("symmetric", "skewed")), g$N), ]
cols <- function(ix) {
  d <- merge(g, m[m$index == ix, ], by = c("K", "profile", "N"), sort = FALSE)
  d <- d[order(d$K, match(d$profile, c("symmetric", "skewed")), d$N), ]
  data.frame(f3(d$default), f3(d$pooled), f3(d$parallel), num(100 * d$rel_diff_pooled, 1), num(100 * d$rel_diff_parallel, 1))
}
first <- !duplicated(g[, c("K", "profile")])
tab <- data.frame(K = ifelse(!duplicated(g$K), g$K, ""), profile = ifelse(first, c(symmetric = "Sym.", skewed = "Skew.")[g$profile], ""),
                  N = cnt(g$N), cols("omega_t"), cols("omega_c"))
write_tabular(tab, "tab_A_scheme.tex", tight(c("l", "l", rep("r", 11)), "4pt"),
  header = c("& & & \\multicolumn{5}{c}{$\\ot$} & \\multicolumn{5}{c}{$\\oc$} \\\\", "\\cmidrule(lr){4-8} \\cmidrule(lr){9-13}",
             "& & & Cross- & & & \\multicolumn{2}{c}{Rel.\\ diff.\\ (\\%)} & Cross- & & & \\multicolumn{2}{c}{Rel.\\ diff.\\ (\\%)} \\\\",
             "\\cmidrule(lr){7-8} \\cmidrule(lr){12-13}",
             "$K$ & Profile & $N$ & validated & Pooled & Parallel & Pooled & Parallel & validated & Pooled & Parallel & Pooled & Parallel \\\\"),
  midrule_after = which(diff(match(paste(g$K, g$profile), unique(paste(g$K, g$profile)))) != 0))
