# tab_A_marginal_models.R -- appendix, study S6 Part A: plug-in against marginal
# predictions for the three comparisons between models, by J, N and index:
# IMV(Mbar, M*), IMV(M*, NRM), and IMV(GPCM, GRM) separately on GRM- and on
# GPCM-generated data (it favours the generating model with opposite signs).
# Package default, all items; equal-weight means of the S6 cell means (6 cells
# per J and N, 3 per generating model for IMV(GPCM, GRM)), 200 replications each.
# Values are IMVs, to five decimals.
# Input: report_v3/tables/s6_partA_cells.csv (s6/collect.R).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

a <- utils::read.csv(rt("s6_partA_cells.csv"), stringsAsFactors = FALSE)
a <- a[a$scope == "all" & a$estimator == "default", ]
stopifnot(nrow(a) == 192, all(a$reps == 200))
a$block <- ifelse(a$role == "gpcm_grm", paste0("gpcm_grm.", a$dgm), a$role)
blocks <- c(wrong_true = sprintf("A. %s", H_BAR), true_nrm = sprintf("B. %s", H_NRM),
            gpcm_grm.grm = "C. GPCM$\\to$GRM, GRM-generated data", gpcm_grm.gpcm = "D. GPCM$\\to$GRM, GPCM-generated data")
m <- aggregate(cbind(mean_plugin, mean_marginal) ~ block + J + N + index, a, mean)
m <- merge(m, aggregate(cbind(cells = cell) ~ block + J + N + index, a, length))
stopifnot(all(m$cells[m$block %in% c("wrong_true", "true_nrm")] == 6), all(m$cells[grepl("^gpcm_grm", m$block)] == 3))
jn <- unique(m[order(m$J, m$N), c("J", "N")])
rows <- unlist(lapply(names(blocks), function(bk) {
  vals <- lapply(c("t", "c"), function(ix) {
    d <- m[m$block == bk & m$index == ix, ]; d <- d[match(paste(jn$J, jn$N), paste(d$J, d$N)), ]
    cbind(d$mean_plugin, d$mean_marginal, d$mean_marginal - d$mean_plugin)
  })
  vals <- lapply(vals, function(v) apply(v, 2, num, 5))
  c(if (bk != names(blocks)[1]) "\\midrule", sprintf("\\multicolumn{8}{@{}l}{\\emph{%s}} \\\\", blocks[[bk]]),
    paste0(apply(cbind(ifelse(duplicated(jn$J), "", jn$J), cnt(jn$N), vals[[1]], vals[[2]]), 1, paste, collapse = " & "), " \\\\"))
}))
out <- c(sprintf("\\begin{tabular}{%s}", tight(c("r", "r", rep("r", 6)), "5pt")), "\\toprule",
         "& & \\multicolumn{3}{c}{$\\ot$} & \\multicolumn{3}{c}{$\\oc$} \\\\", "\\cmidrule(lr){3-5} \\cmidrule(lr){6-8}",
         "$J$ & $N$ & Plug-in & Marginal & Difference & Plug-in & Marginal & Difference \\\\", "\\midrule",
         rows, "\\bottomrule", "\\end{tabular}")
writeLines(out, file.path(TAB, "tab_A_marginal_models.tex"))
message("wrote ", file.path(basename(TAB), "tab_A_marginal_models.tex"))
