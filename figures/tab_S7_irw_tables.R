# tab_S7_irw_tables.R -- Table S7 (Appendix F): one row per analyzed IRW table with
# usable results, as a complete longtable.
# Input: report/data/phase4_tables.csv (Phase 4). Merged: items whose sparse
# categories were merged by the D4 rule (threshold 5). Subsampled: the table was
# subsampled to N = 10,000 respondents. Non-converged: at least one fold or
# full-data fit stopped at the 2,000-cycle cap. Table-level IMVs are means over
# the table's items, omega_t. dBIC = BIC(GRM) - BIC(GPCM) on the full data
# (negative favors the GRM); blank where the full-data fits failed.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

tb <- p4_tables_usable()
tb <- tb[order(tolower(tb$table)), ]
yn <- function(x) ifelse(x, "yes", "")
message(sprintf("%d tables; %d subsampled; %d with a non-converged fit", nrow(tb), sum(!is.na(tb$n_subsampled)),
                sum(tb$n_fits_nonconverged > 0, na.rm = TRUE)))
#' Table name for a narrow p column: break points after "_" and "-", and every
#' 15 characters within longer runs.
breakable <- function(x) vapply(x, function(z) {
  seg <- regmatches(z, gregexpr("[^_-]+[_-]?", z))[[1]]
  seg <- vapply(seg, function(g) paste(substring(g, seq(1, nchar(g), 15), pmin(nchar(g), seq(15, nchar(g) + 14, 15))), collapse = "\x01"), "")
  paste(gsub("\x01", "\\allowbreak{}", gsub("_", "\\_", seg, fixed = TRUE), fixed = TRUE), collapse = "\\allowbreak{}")
}, "", USE.NAMES = FALSE)
tab <- data.frame(name = sprintf("\\raggedright\\texttt{%s}", breakable(tb$table)), N = cnt(tb$N), J = cnt(tb$J), Jp = cnt(tb$J_poly), mrg = cnt(tb$items_merged),
                  K = f2(tb$mean_K), rr = f2(tb$response_rate), sub = yn(!is.na(tb$n_subsampled)),
                  nc = yn(tb$n_fits_nonconverged %in% 1:1e6),
                  a = f3(tb$mean_ctt_grm_t), b = f3(tb$mean_gpcm_grm_t), c = f3(tb$mean_grm_nrm_t),
                  bic = ifelse(is.finite(tb$dBIC), num(round(tb$dBIC), 0), ""))
big <- abs(tb$dBIC) >= 1000 & is.finite(tb$dBIC)
tab$bic[big] <- sub("^(\\$-)?([0-9]+)([0-9]{3})(\\$?)$", "\\1\\2{,}\\3\\4", tab$bic[big])
write_tabular(tab, "tab_S7_irw_tables.tex", tight(c("p{2.8cm}", "r", "r", "r", "r", "r", "r", "c", "c", "r", "r", "r", "r"), "4pt"),
  header = c("& & & & & & & & & \\multicolumn{3}{c}{$\\ot$} & \\\\", "\\cmidrule(lr){10-12}",
             "& & & & Items & Mean & Resp. & & Non- & CTT$\\to$ & GPCM$\\to$ & GRM$\\to$ & \\\\",
             "Table & $N$ & $J$ & Poly. & merged & $K$ & rate & Subs. & conv. & GRM & GRM & NRM & $\\Delta$BIC \\\\"),
  longtable = list(caption = "Analyzed IRW tables (Section~\\ref{sec:irw}): size, polytomous items, items whose sparse categories were merged (fewer than 5 responses in a category), mean number of categories after merging, response rate, whether respondents were subsampled to 10{,}000, whether any fold or full-data fit stopped at the iteration cap, table-mean IMVs on $\\ot$, and $\\Delta\\text{BIC} = \\text{BIC}(\\text{GRM}) - \\text{BIC}(\\text{GPCM})$ (negative favors the GRM).",
                   label = "tab:S7"))
