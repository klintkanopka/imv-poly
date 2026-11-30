# tab_A_marginal_irw.R -- appendix, study S6 Part C: plug-in against marginal
# predictions for IMV(CTT, GRM) in the 108 sampled IRW tables, by the item's GRM
# slope and by the table's number of polytomous items J. Items pooled over
# tables; difference = marginal - plug-in, mean (SE) over items.
# Inputs: report_v3/tables/s6_partC_items_vs_slope.csv, s6_partC_items_vs_J.csv
# (s6/collect.R), comparison ctt_grm.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

rdc <- function(f) { d <- utils::read.csv(rt(f), stringsAsFactors = FALSE); d[d$comparison == "ctt_grm" & !grepl("^Spearman", d$bin), ] }
sl <- rdc("s6_partC_items_vs_slope.csv"); jb <- rdc("s6_partC_items_vs_J.csv")
bins <- list(slope = c("<1" = "below 1", "1-1.5" = "1--1.5", "1.5-2" = "1.5--2", "2-3" = "2--3", ">3" = "above 3"),
             J = c("J<=8" = "8 or fewer", "J9-20" = "9--20", "J>20" = "more than 20"))
stopifnot(setequal(sl$bin, names(bins$slope)), setequal(jb$bin, names(bins$J)), nrow(sl) == 10, nrow(jb) == 6)
part <- function(d, bn) do.call(rbind, lapply(names(bn), function(k) {
  x <- d[d$bin == k, ]; t <- x[x$index == "t", ]; c1 <- x[x$index == "c1", ]
  stopifnot(t$items == c1$items)
  data.frame(bin = bn[[k]], items = cnt(t$items), tables = t$tables,
             pt = f3(t$mean_plugin), mt = f3(t$mean_marginal), dt = with_se(t$mean_diff, t$se_diff, 5),
             pc = f3(c1$mean_plugin), mc = f3(c1$mean_marginal), dc = with_se(c1$mean_diff, c1$se_diff, 5))
}))
tab <- rbind(part(sl, bins$slope), part(jb, bins$J))
write_tabular(tab, "tab_A_marginal_irw.tex", tight(c("l", "r", "r", rep("r", 6)), "5pt"),
  header = c("& & & \\multicolumn{3}{c}{$\\ot$} & \\multicolumn{3}{c}{$\\oc$} \\\\", "\\cmidrule(lr){4-6} \\cmidrule(lr){7-9}",
             "& Items & Tables & Plug-in & Marginal & Difference & Plug-in & Marginal & Difference \\\\"),
  blocks = c(rep("A. By the item's GRM slope", 5), rep("B. By the number of polytomous items in the table", 3)))
