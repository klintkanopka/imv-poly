# tab_exemplars.R -- Section 6.5: exemplar items. Upper block: items whose GRM
# boundaries are contradicted by the data (GRM boundary furthest below zero);
# lower block: items with a weakly separated lower NRM boundary and otherwise
# clearly positive boundaries. Items already in the upper block are not repeated.
# Input: report/data/phase5/exemplars.csv (Phase 5 Part 1.5, with the n_min >= 30
# boundary filter in force; "*" there marks an excluded boundary, written "excl.").
# Boundary IMVs against prevalence and their 95% bootstrap intervals to two
# decimals; Index 5 and the IMVs (omega_c(1)) to three.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

ex <- utils::read.csv(rd("phase5", "exemplars.csv"), stringsAsFactors = FALSE)
ex <- ex[ex$why != "candidate worked example", ]           # duplicate of the first upper-block row
ex <- ex[!duplicated(paste(ex$table, ex$item)), ]
ex$block <- ifelse(grepl("^GRM", ex$why), "Contradicted GRM boundaries", "Weakly separated lower NRM boundary")
n2 <- function(s) num(as.numeric(s), 2)
prof <- function(s) {
  b <- strsplit(s, "; ", fixed = TRUE)[[1]]
  vapply(b, function(z) {
    m <- regmatches(z, regexec("^(\\d+)\\|(\\d+) (\\*?)(-?[0-9.]+) \\[(-?[0-9.]+), (-?[0-9.]+)\\]$", z))[[1]]
    lab <- sprintf("$%s|%s$", m[2], m[3])
    if (m[4] == "*") paste(lab, "excl.") else sprintf("%s %s [%s, %s]", lab, n2(m[5]), n2(m[6]), n2(m[7]))
  }, "", USE.NAMES = FALSE)
}
rows <- character(); blocks <- character()
first <- data.frame(Item = sprintf("\\texttt{%s}", esc(ex$item)), K = ex$K, I5 = f3(ex$index5),
                    a = f3(ex$ctt_grm_c1), b = f3(ex$grm_nrm_c1))
second <- sprintf("\\multicolumn{5}{p{0.95\\linewidth}}{Table \\texttt{%s}; frequencies %s. GRM: %s. NRM: %s.} \\\\",
                  esc(ex$table), vapply(strsplit(ex$category_freq, "/"), function(f) paste(cnt(as.numeric(f)), collapse = ", "), ""),
                  vapply(ex$GRM_boundaries, function(s) paste(prof(s), collapse = "; "), ""),
                  vapply(ex$NRM_boundaries, function(s) paste(prof(s), collapse = "; "), ""))
write_tabular(first, "tab_exemplars.tex", "lrrrr",
  header = sprintf("Item & $K$ & Index 5 & %s & %s \\\\", "CTT$\\to$GRM", "GRM$\\to$NRM"),
  blocks = ex$block)
# insert each item's full-width second row after its first row
x <- readLines(file.path(TAB, "tab_exemplars.tex"))
for (i in rev(seq_len(nrow(ex)))) {
  j <- grep(sprintf("^\\\\texttt\\{%s\\} &", gsub("([\\\\{}])", "\\\\\\1", esc(ex$item[i]))), x)[1]
  x <- append(x, c(second[i], "\\addlinespace"), after = j)
}
x <- x[!(x == "\\addlinespace" & c(x[-1], "") %in% c("\\midrule", "\\bottomrule"))]
writeLines(x, file.path(TAB, "tab_exemplars.tex"))
