# tab_funnel.R -- Table 4 (Section 6.1): IRW data funnel and descriptives of the
# analyzed tables.
# Inputs: report/data/phase4_funnel.csv (every examined table and its fate);
# report/data/phase4_tables.csv (Phase 4 results; the tables with usable results).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

fu <- utils::read.csv(rd("phase4_funnel.csv"), stringsAsFactors = FALSE)
tb <- p4_tables_usable()
n <- function(pat) sum(grepl(pat, fu$funnel))
b1 <- data.frame(label = c("Tables examined", "Dichotomous", "Too small", "Non-integer or $K > 10$", "$J > 500$",
                           "Unavailable", "Analyzed"),
                 count = c(nrow(fu), n("dichotomous"), n("too small"), n("non-integer"), n("more than 500"),
                           n("not in current|fetch or preprocessing"), n("^analysed$")))
stopifnot(sum(b1$count[2:7]) == b1$count[1])
q <- function(x, d) { v <- stats::quantile(x, c(0.5, 0.1, 0.9), na.rm = TRUE); num(v, d) }
b2 <- rbind(c("Respondents $N$", q(tb$N, 0)), c("Items $J$", q(tb$J, 0)), c("Polytomous items", q(tb$J_poly, 0)),
            c("Mean $K$", q(tb$mean_K, 1)), c("Response rate", q(tb$response_rate, 2)))
b2[1:3, 2:4] <- cnt(as.numeric(b2[1:3, 2:4]))
tab <- rbind(data.frame(a = b1$label, b = cnt(b1$count), c = "", d = ""),
             data.frame(a = b2[, 1], b = b2[, 2], c = b2[, 3], d = b2[, 4]))
write_tabular(tab, "tab_funnel.tex", "lrrr",
  header = "& Tables & & \\\\",
  blocks = c(rep("Funnel", nrow(b1)), rep(sprintf("Analyzed tables (%s)", cnt(nrow(tb))), nrow(b2))))
# second block gets its own column heads
x <- readLines(file.path(TAB, "tab_funnel.tex"))
i <- grep("Analyzed tables \\(", x)
x <- append(x, "& Median & 10th pct. & 90th pct. \\\\", after = i)
writeLines(x, file.path(TAB, "tab_funnel.tex"))
