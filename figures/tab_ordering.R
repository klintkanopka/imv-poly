# tab_ordering.R -- Section 4.5 (tests with altered items): IMV(GRM, NRM) on the
# three altered items, omega_c and omega_t, mean (Monte Carlo SE) over 200
# replications, and the share of altered and of unaltered items with
# IMV(GRM, NRM) > 0 on omega_c, by condition and N. Writes tab_ordering.tex (16
# rows) and tab_ordering_n2500.tex (N = 2,500 only).
# Input: report_v3/tables/s3_ordering_table.csv (s23/ordering_table.R).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

d <- utils::read.csv(rt("s3_ordering_table.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(d) == 16, all(d$reps == 200))
imv_se <- function(m, se) ifelse(is.na(m), "n/a", paste0(num(m, 3), " (", formatC(se, digits = 4, format = "f"), ")"))
pct <- function(x) ifelse(is.na(x), "n/a", num(100 * x, 0))
cols <- function(x) data.frame(oc = imv_se(x$altered_c, x$altered_c_se), ot = imv_se(x$altered_t, x$altered_t_se),
                               fa = pct(x$altered_flagged), fu = pct(x$clean_flagged))
head2 <- c("& \\multicolumn{2}{c}{$\\IMV(\\text{GRM}, \\text{NRM})$, altered items} & \\multicolumn{2}{c}{Flagged (\\%)} \\\\",
           "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}")

write_tabular(cbind(N = cnt(d$N), cols(d)), "tab_ordering.tex", "lrrrr",
  header = c(head2, "$N$ & $\\oc$ & $\\ot$ & Altered & Unaltered \\\\"),
  blocks = paste("Altered items:", tolower(d$condition)))

l <- d[d$N == 2500, ]
write_tabular(cbind(condition = l$condition, cols(l)), "tab_ordering_n2500.tex", "lrrrr",
  header = c(head2, "Altered items & $\\oc$ & $\\ot$ & Altered & Unaltered \\\\"))
