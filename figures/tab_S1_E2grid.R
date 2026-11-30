# tab_S1_E2grid.R -- Table S1 (Appendix E): the E2 grid. omega_c(1), omega_c(2)
# and omega_t (oracle, against CTT) by K and threshold center c, for GRM items
# and their frequency- and information-matched GPCM counterparts.
# Input: report/tables/e2_items.csv (Phase 1-2 E2, N = 200,000).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

e2 <- utils::read.csv(rt("e2_items.csv"), stringsAsFactors = FALSE)
w <- reshape(e2[, c("dgm", "K", "c", "omega_c1", "omega_c2", "omega_t")], idvar = c("K", "c"), timevar = "dgm", direction = "wide")
w <- w[order(w$K, w$c), ]
tab <- data.frame(K = ifelse(!duplicated(w$K), w$K, ""), c = formatC(w$c, format = "f", digits = 1),
                  lapply(w[, c("omega_c1.grm", "omega_c2.grm", "omega_t.grm", "omega_c1.gpcm", "omega_c2.gpcm", "omega_t.gpcm")], f3))
write_tabular(tab, "tab_S1_E2grid.tex", "rrrrrrrr",
  header = c("& & \\multicolumn{3}{c}{GRM} & \\multicolumn{3}{c}{Matched GPCM} \\\\",
             "\\cmidrule(lr){3-5} \\cmidrule(lr){6-8}",
             "$K$ & $c$ & $\\oc^{(1)}$ & $\\oc^{(2)}$ & $\\ot$ & $\\oc^{(1)}$ & $\\oc^{(2)}$ & $\\ot$ \\\\"),
  midrule_after = which(diff(w$K) != 0))
