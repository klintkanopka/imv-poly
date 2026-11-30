# tab_scheme.R -- appendix Table tab:scheme (Appendix "Cross-validation against a parallel
# draw"): relative difference between the cross-validated and the parallel-draw value of
# IMV(CTT, M*), by index, test length J and sample size N, each entry the equal-weight mean
# of the 12 cell-level relative differences (2 generating models x 3 K x 2 profiles), in
# percent with one decimal and an explicit sign. Replaces the copy typed in appendix.tex.
# Input: report_v3/tables/s2_eval_scheme_cells.csv (s23/analyze.R), 200 replications per cell.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

ev <- utils::read.csv(rt("s2_eval_scheme_cells.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(ev) == 192, all(ev$reps == 200))
m <- stats::aggregate(rel_diff_parallel ~ index + J + N, ev, mean)
m <- merge(m, stats::aggregate(cbind(cells = cell) ~ index + J + N, ev, length))
stopifnot(nrow(m) == 16, all(m$cells == 12))
pc <- function(x) {
  s <- formatC(100 * x, format = "f", digits = 1)
  ifelse(as.numeric(s) == 0, "$0.0\\%$", ifelse(x > 0, sprintf("$+%s\\%%$", s), sprintf("$-%s\\%%$", sub("^-", "", s))))
}
Ns <- c(250, 500, 1000, 2500)
rows <- expand.grid(index = c("omega_c", "omega_t"), J = c(10, 25), stringsAsFactors = FALSE)
tab <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
  d <- m[m$index == rows$index[i] & m$J == rows$J[i], ]; d <- d[match(Ns, d$N), ]
  data.frame(Index = c(omega_c = "$\\oc$", omega_t = "$\\ot$")[[rows$index[i]]], J = rows$J[i],
             t(pc(d$rel_diff_parallel)), stringsAsFactors = FALSE)
}))
write_tabular(tab, "tab_scheme.tex", "llrrrr",
  header = "Index & $J$ & $N = 250$ & $500$ & $1{,}000$ & $2{,}500$ \\\\")
