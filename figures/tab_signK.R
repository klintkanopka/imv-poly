# tab_signK.R -- Section 6.6: mean omega_c(1) - omega_t of IMV(CTT, GRM) by K and
# skewness of the item's frequency profile, with item counts.
# Input: report/data/phase4_items.csv (Phase 4, items of the usable tables).
# Skewness = |standardized mean category| = |mean x - (K-1)/2| / ((K-1)/2), binned
# as in Phase 4 analysis 7: near-symmetric < 0.15, moderate, skewed > 0.35.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

it <- p4_items_usable()
it <- it[is.finite(it$ctt_grm_c1) & is.finite(it$ctt_grm_t) & it$K %in% 3:7, ]
it$bin <- cut(abs(it$mean_cat_std), c(-Inf, 0.15, 0.35, Inf), labels = c("sym", "mod", "skew"))
it$d <- it$ctt_grm_c1 - it$ctt_grm_t
m <- tapply(it$d, list(it$K, it$bin), mean); n <- tapply(it$d, list(it$K, it$bin), length)
tab <- data.frame(K = rownames(m), f3(m[, 1]), f3(m[, 2]), f3(m[, 3]), cnt(n[, 1]), cnt(n[, 2]), cnt(n[, 3]))
write_tabular(tab, "tab_signK.tex", "lrrrrrr",
  header = c("& \\multicolumn{3}{c}{Mean $\\oc - \\ot$} & \\multicolumn{3}{c}{Items} \\\\",
             "\\cmidrule(lr){2-4} \\cmidrule(lr){5-7}",
             "$K$ & Near-symmetric & Moderate & Skewed & Near-symmetric & Moderate & Skewed \\\\"))
message(sprintf("%d items; bins: near-symmetric < 0.15 <= moderate <= 0.35 < skewed", nrow(it)))
