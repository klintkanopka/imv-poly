# tab_A_stress.R -- appendix, study S6 Part B: the stress design by item.
# IMV(true, misspecified) under plug-in, marginal and known-ability predictions,
# package default, mean over 20 replications; "All" is the test-level value.
# The misspecified model differs from the true one only in item 5 (slope 1.2
# against 8). Input: report_v3/tables/s6_partB_items.csv (s6/collect.R).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

b <- utils::read.csv(rt("s6_partB_items.csv"), stringsAsFactors = FALSE)
b <- b[b$estimator == "default", ]
stopifnot(nrow(b) == 36, all(b$reps == 20))
items <- c("1", "2", "3", "4", "5", "all")
pr <- c("plugin", "marginal", "known")
v <- function(it, ix) vapply(pr, function(p) f3(b$mean[b$item == it & b$index == ix & b$prediction == p]), "")
sl <- function(it, col) { x <- b[[col]][b$item == it][1]; if (is.na(x)) "" else formatC(x, format = "fg", digits = 2) }
tab <- do.call(rbind, lapply(items, function(it) data.frame(t(c(if (it == "all") "All" else it, sl(it, "slope_true"), sl(it, "slope_mis"),
                                                                 v(it, "t"), v(it, "c"))))))
write_tabular(tab, "tab_A_stress.tex", tight(c("l", "r", "r", rep("r", 6)), "5pt"),
  header = c("& \\multicolumn{2}{c}{Slope} & \\multicolumn{3}{c}{$\\ot$} & \\multicolumn{3}{c}{$\\oc$} \\\\",
             "\\cmidrule(lr){2-3} \\cmidrule(lr){4-6} \\cmidrule(lr){7-9}",
             "Item & True & Misspec. & Plug-in & Marginal & Known & Plug-in & Marginal & Known \\\\"),
  midrule_after = 5)
