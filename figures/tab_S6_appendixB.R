# tab_S6_appendixB.R -- Table S6 (Appendix B): agreement between the single-stage
# omega_c(1) and two-stage omega_c(2) aggregations across IRW items, by model
# comparison (Phase 4 analysis 8, as extended in Phase 5 Part 4).
# Input: report/data/phase4_items.csv (items of the tables with usable results).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

it <- p4_items_usable()
cmp <- c(ctt_grm = "CTT$\\to$GRM", ctt_gpcm = "CTT$\\to$GPCM", ctt_nrm = "CTT$\\to$NRM",
         gpcm_grm = "GPCM$\\to$GRM", grm_nrm = "GRM$\\to$NRM", gpcm_nrm = "GPCM$\\to$NRM")
st <- do.call(rbind, lapply(names(cmp), function(p) {
  a <- it[[paste0(p, "_c1")]]; b <- it[[paste0(p, "_c2")]]; ok <- is.finite(a) & is.finite(b)
  a <- a[ok]; b <- b[ok]; dis <- sign(a) != sign(b)
  data.frame(cmp = cmp[[p]], items = sum(ok), r = stats::cor(a, b), mad = mean(abs(a - b)), dis = mean(dis),
             maxabs = if (any(dis)) max(abs(a[dis])) else NA)
}))
message("items per comparison: ", paste(st$items, collapse = ", "))
tab <- data.frame(st$cmp, cnt(st$items), f3(st$r), f3(st$mad), f3(st$dis), f3(st$maxabs))
write_tabular(tab, "tab_S6_appendixB.tex", "lrrrrr",
  header = c("& & & Mean & Sign & Largest $|\\oc^{(1)}|$ \\\\",
             "Comparison & Items & Correlation & $|\\oc^{(1)} - \\oc^{(2)}|$ & disagreement & among disagreements \\\\"))
