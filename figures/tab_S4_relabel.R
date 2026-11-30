# tab_S4_relabel.R -- Table S4 (Appendix E): relabeling. Mean omega_c(1) and
# omega_t against prevalence (CTT) under each relabeling, for oracle predictions
# and for fitted GRM and NRM.
# Input: report/tables/e1_summary.csv (Phase 1-2 E1, N = 2,000, 500 replications).
# E1 was run under a GRM and a GPCM generating model; the spec does not say which,
# so this table uses the GRM generating model (set E1_DGM=gpcm for the other).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

dgm <- Sys.getenv("E1_DGM", "grm")
e1 <- utils::read.csv(rt("e1_summary.csv"), stringsAsFactors = FALSE)
e1 <- e1[e1$dgm == dgm, ]
message("E1 generating model: ", dgm)
rl <- c(identity = "Identity", mid_swap = "Middle swap", top_swap = "Top swap", extremes_swap = "Extreme swap",
        reversal = "Reversal", random = "Random")
cmp <- c(oracle = "CTT -> oracle", grm = "CTT -> grm", nrm = "CTT -> nrm")
g <- expand.grid(K = sort(unique(e1$K)), relabel = names(rl), stringsAsFactors = FALSE)
g <- g[order(match(g$relabel, names(rl)), g$K), ]
vals <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
  x <- e1[e1$K == g$K[i] & e1$relabel == g$relabel[i], ]
  v <- unlist(lapply(cmp, function(cm) { r <- x[x$comparison == cm, ]; c(f3(r$omega_c1), f3(r$omega_t)) }))
  as.data.frame(t(v))
}))
tab <- data.frame(Relabeling = ifelse(!duplicated(g$relabel), rl[g$relabel], ""), K = g$K, vals)
write_tabular(tab, "tab_S4_relabel.tex", "lrrrrrrr",
  header = c("& & \\multicolumn{2}{c}{Oracle} & \\multicolumn{2}{c}{GRM fit} & \\multicolumn{2}{c}{NRM fit} \\\\",
             "\\cmidrule(lr){3-4} \\cmidrule(lr){5-6} \\cmidrule(lr){7-8}",
             "Relabeling & $K$ & $\\oc$ & $\\ot$ & $\\oc$ & $\\ot$ & $\\oc$ & $\\ot$ \\\\"),
  midrule_after = which(diff(match(g$relabel, names(rl))) != 0))
