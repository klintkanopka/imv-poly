# tab_S2_benchmark_full.R -- Table S2 (Appendix E): the full Part A grid
# (DGM x K x profile x N x J = 96 cells), as a complete longtable. Values are the
# cross-validated test-level IMVs at the package default (t.<role>, c1.<role>);
# Oracle and Overfit come from the parallel draw.
# Input: report/data/partA_replication_summary.rds (Phase 3 Part A).
# Means over replications to three decimals; Monte Carlo SEs are written to the
# companion manuscript/tab/tab_S2_benchmark_full_se.csv.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

pa <- readRDS(rd("partA_replication_summary.rds"))
cells <- unique(pa[, c("dgm", "K", "profile", "N", "J")])
cells <- cells[order(match(cells$dgm, c("grm", "gpcm")), cells$K, match(cells$profile, c("symmetric", "skewed")), cells$N, cells$J), ]
qs <- c(t_ctt = "t.ctt_true", t_bar = "t.wrong_true", t_nrm = "t.true_nrm", t_oracle = "t.oracle", t_overfit = "t.overfit",
        c_ctt = "c1.ctt_true", c_bar = "c1.wrong_true", c_nrm = "c1.true_nrm")
st <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  x <- merge(cells[i, ], pa)
  m <- vapply(qs, function(q) mean(x[[q]]), 0); s <- vapply(qs, function(q) stats::sd(x[[q]]) / sqrt(nrow(x)), 0)
  cbind(cells[i, ], reps = nrow(x), as.data.frame(t(m)), stats::setNames(as.data.frame(t(s)), paste0(names(qs), "_se")))
}))
utils::write.csv(st, file.path(TAB, "tab_S2_benchmark_full_se.csv"), row.names = FALSE)
message("wrote ", file.path(basename(TAB), "tab_S2_benchmark_full_se.csv"), " (means and Monte Carlo SEs)")
lab <- c(grm = "GRM", gpcm = "GPCM")
first <- !duplicated(st[, c("dgm", "K", "profile")])
tab <- data.frame(DGM = ifelse(!duplicated(st$dgm), lab[st$dgm], ""),
                  K = ifelse(first, st$K, ""), Profile = ifelse(first, c(symmetric = "Sym.", skewed = "Skew.")[st$profile], ""),
                  N = cnt(st$N), J = st$J,
                  lapply(st[, names(qs)], f3))
write_tabular(tab, "tab_S2_benchmark_full.tex", tight(c("l", "l", "l", rep("r", 10)), "4pt"),
  header = c("& & & & & \\multicolumn{5}{c}{$\\ot$} & \\multicolumn{3}{c}{$\\oc$} \\\\",
             "\\cmidrule(lr){6-10} \\cmidrule(lr){11-13}",
             sprintf("DGM & $K$ & Profile & $N$ & $J$ & %s & %s & %s & Oracle & Overfit & %s & %s & %s \\\\", H_CTT, H_BAR, H_NRM, H_CTT, H_BAR, H_NRM)),
  midrule_after = which(diff(match(st$dgm, c("grm", "gpcm"))) != 0),
  longtable = list(caption = "Full multi-item benchmark grid (Section~\\ref{sec:multiitem}): cross-validated test-level IMVs (five folds), mean over 200 replications, by generating model, $K$ (the generated number of categories, before any merging of sparse categories), frequency profile (symmetric or skewed), $N$, and $J$. The Oracle and Overfit columns are computed on a parallel draw from the generating model, not by cross-validation. $M^*$ is the generating model and $\\bar{M}$ the other ordered model.",
                   label = "tab:S2"))
