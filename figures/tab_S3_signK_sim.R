# tab_S3_signK_sim.R -- Table S3 (Appendix E): mean omega_c(1) - omega_t for the
# generating model against CTT, IMV(CTT, M*), by K and frequency profile,
# pooled over N and J; GRM and GPCM generating models as columns.
# Input: report/data/partA_replication_summary.rds (Phase 3 Part A).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

pa <- readRDS(rd("partA_replication_summary.rds"))
pa$d <- pa$c1.ctt_true - pa$t.ctt_true
a <- aggregate(d ~ K + profile + dgm, pa, mean)
w <- reshape(a, idvar = c("K", "profile"), timevar = "dgm", direction = "wide")
w <- w[order(w$K, match(w$profile, c("symmetric", "skewed"))), ]
tab <- data.frame(K = ifelse(!duplicated(w$K), w$K, ""), Profile = tools::toTitleCase(w$profile),
                  GRM = f3(w$d.grm), GPCM = f3(w$d.gpcm))
write_tabular(tab, "tab_S3_signK_sim.tex", "llrr",
  header = c("& & \\multicolumn{2}{c}{Generating model} \\\\", "\\cmidrule(lr){3-4}", "$K$ & Profile & GRM & GPCM \\\\"))
