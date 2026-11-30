# tab_benchmark.R -- Table 2 (Section 4.2): benchmark IMVs at N = 1,000, J = 25.
# Input: report/data/partA_replication_summary.rds (Phase 3 Part A, one row per
# replication; IMVs are item means). Entries: mean over replications with the
# Monte Carlo SE (SD / sqrt(reps)) in parentheses. omega_c is the single-stage
# omega_c(1).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

pa <- readRDS(rd("partA_replication_summary.rds"))
reps <- table(pa$cell)
message(sprintf("Phase 3 Part A: %d replications in %d cells (%s per cell) -- the full cluster run, not the pilot",
                nrow(pa), length(reps), paste(unique(range(reps)), collapse = " to ")))
d <- pa[pa$N == 1000 & pa$J == 25, ]
cells <- unique(d[, c("dgm", "K", "profile")])
cells <- cells[order(match(cells$dgm, c("grm", "gpcm")), cells$K, match(cells$profile, c("symmetric", "skewed"))), ]
ms <- function(x) with_se(mean(x), stats::sd(x) / sqrt(length(x)))
vals <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  x <- d[d$dgm == cells$dgm[i] & d$K == cells$K[i] & d$profile == cells$profile[i], ]
  data.frame(t1 = ms(x$t.ctt_true), t2 = ms(x$t.wrong_true), t3 = ms(x$t.true_nrm),
             c1 = ms(x$c1.ctt_true), c2 = ms(x$c1.wrong_true), c3 = ms(x$c1.true_nrm))
}))
lab <- c(grm = "GRM", gpcm = "GPCM")
tab <- data.frame(DGM = ifelse(!duplicated(cells$dgm), lab[cells$dgm], ""), K = cells$K,
                  Profile = c(symmetric = "Sym.", skewed = "Skew.")[cells$profile], vals)
write_tabular(tab, "tab_benchmark.tex", tight(c("l", "l", "l", rep("r", 6)), "5pt"),
  header = c("& & & \\multicolumn{3}{c}{$\\ot$} & \\multicolumn{3}{c}{$\\oc$} \\\\",
             "\\cmidrule(lr){4-6} \\cmidrule(lr){7-9}",
             sprintf("DGM & $K$ & Profile & %s & %s & %s & %s & %s & %s \\\\", H_CTT, H_BAR, H_NRM, H_CTT, H_BAR, H_NRM)),
  midrule_after = which(diff(match(cells$dgm, c("grm", "gpcm"))) != 0))
