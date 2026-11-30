# tab_A_merge.R -- appendix: the sparse-category rule (D4) in S2.
# Upper panel: within-cell merge sensitivity, GPCM-generated data, by N. In each
# cell with at least 50 replications without a merged item, the quantity is
# computed on all replications and on those without a merged item, and the cell
# values are averaged with equal weights (the same cells enter both columns).
# Lower panel: share of replications with a merged item and share of items
# merged, i.e. whose realized K differs from the generated K, by K and profile
# (cells weighted equally over generating model and J) and N.
# Inputs: report_v3/tables/s2_merge_sensitivity_within.csv, s2_realized_k.csv
# (s23/stage3_checks.R).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

ms <- utils::read.csv(rt("s2_merge_sensitivity_within.csv"), stringsAsFactors = FALSE)
rk <- utils::read.csv(rt("s2_realized_k.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(ms) == 8, nrow(rk) == 96)
Ns <- sort(unique(ms$N))
a <- ms[ms$subset == "all", ]; a <- a[match(Ns, a$N), ]
b <- ms[ms$subset == "no merged item", ]; b <- b[match(Ns, b$N), ]
rows_a <- sprintf("%s & %d & %s & %s & %s & %s & %s & %s & %s & %s \\\\", cnt(Ns), a$cells, cnt(a$reps), cnt(b$reps),
                  num(a$wrong_true_t, 6), num(b$wrong_true_t, 6), f2(a$bic), f2(b$bic), f2(a$imv_pos), f2(b$imv_pos))
g <- aggregate(cbind(reps_changed, items_changed) ~ K + profile + N, rk, mean)
kp <- unique(g[order(g$K, match(g$profile, c("symmetric", "skewed"))), c("K", "profile")])
rows_b <- vapply(seq_len(nrow(kp)), function(i) {
  d <- g[g$K == kp$K[i] & g$profile == kp$profile[i], ]; d <- d[match(Ns, d$N), ]
  paste0(paste(c(kp$K[i], c(symmetric = "Sym.", skewed = "Skew.")[[kp$profile[i]]], num(100 * d$reps_changed, 1), num(100 * d$items_changed, 1)),
               collapse = " & "), " \\\\")
}, "")
out <- c(sprintf("\\begin{tabular}{%s}", tight(c("l", "l", rep("r", 8)), "5pt")), "\\toprule",
         "\\multicolumn{10}{@{}l}{\\emph{A. Within-cell sensitivity, GPCM data: all replications against those without a merged item}} \\\\",
         "\\midrule",
         "& & \\multicolumn{2}{c}{Replications} & \\multicolumn{2}{c}{$\\IMV(\\bar{M}, M^*)$, $\\ot$} & \\multicolumn{2}{c}{BIC decisive} & \\multicolumn{2}{c}{$\\IMV(\\bar{M}, M^*) > 0$} \\\\",
         "\\cmidrule(lr){3-4} \\cmidrule(lr){5-6} \\cmidrule(lr){7-8} \\cmidrule(lr){9-10}",
         "$N$ & Cells & All & No merge & All & No merge & All & No merge & All & No merge \\\\",
         "\\midrule", rows_a, "\\midrule",
         "\\multicolumn{10}{@{}l}{\\emph{B. Realized $K$ below the generated $K$ (\\%), all cells of the multi-item design}} \\\\",
         "\\midrule",
         sprintf("& & \\multicolumn{4}{c}{Replications with a merged item} & \\multicolumn{4}{c}{Items merged} \\\\"),
         "\\cmidrule(lr){3-6} \\cmidrule(lr){7-10}",
         paste0("$K$ & Profile & ", paste(rep(paste0("$N = ", cnt(Ns), "$"), 2), collapse = " & "), " \\\\"),
         "\\midrule", rows_b, "\\bottomrule", "\\end{tabular}")
writeLines(out, file.path(TAB, "tab_A_merge.tex"))
message("wrote ", file.path(basename(TAB), "tab_A_merge.tex"))
