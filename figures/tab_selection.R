# tab_selection.R -- Table 3 (Section 4.3): model selection and prediction by N,
# pooled over J, K, and frequency profile, within generating-model blocks.
# Input: report/data/partA_replication_summary.rds (Phase 3 Part A).
# Decisive: |dBIC| > 10, |dAIC| > 4, Vuong p < 0.05 (as in phase3/analyze_A.R).
# IMV(M-bar, M*) > 0 on omega_t is the IMV's own selection accuracy. BIC decisive with a small
# IMV: |dBIC| > 10 and IMV(M-bar, M*) < 0.001 on omega_t. LRT: GPCM against NRM at 0.05, GRM-generated data only.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

pa <- readRDS(rd("partA_replication_summary.rds"))
g <- unique(pa[, c("dgm", "N")]); g <- g[order(match(g$dgm, c("grm", "gpcm")), g$N), ]
st <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
  x <- pa[pa$dgm == g$dgm[i] & pa$N == g$N[i], ]
  data.frame(N = cnt(g$N[i]),
             bic = f2(mean(abs(x$dBIC) > 10, na.rm = TRUE)), aic = f2(mean(abs(x$dAIC) > 4, na.rm = TRUE)),
             vuong = f2(mean(x$vuong_p < 0.05, na.rm = TRUE)), imv = f2(mean(x$t.wrong_true > 0)),
             bic_small = f2(mean(abs(x$dBIC) > 10 & x$t.wrong_true < 0.001, na.rm = TRUE)),
             med_nrm = f3(stats::median(x$t.true_nrm)),
             lrt = if (g$dgm[i] == "grm") f2(mean(x$lrt_p < 0.05, na.rm = TRUE)) else "n/a")
}))
message(sprintf("overall share with |dBIC| > 10 and IMV < 0.001: %.3f", mean(abs(pa$dBIC) > 10 & pa$t.wrong_true < 0.001, na.rm = TRUE)))
write_tabular(st, "tab_selection.tex", "lrrrrrrr",
  header = c("& \\multicolumn{3}{c}{Decisive preference} & & BIC decisive, & Median & LRT \\\\", "\\cmidrule(lr){2-4}",
             "$N$ & BIC & AIC & Vuong & $\\IMV(\\bar{M}, M^*) > 0$ & $\\IMV(\\bar{M}, M^*) < 0.001$ & $\\IMV(M^*, \\text{NRM})$ & rejects \\\\"),
  blocks = ifelse(g$dgm == "grm", "Generating model: GRM", "Generating model: GPCM"))
