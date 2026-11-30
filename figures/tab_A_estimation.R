# tab_A_estimation.R -- appendix: model fits by study: number of fits, refits
# (decision D7: a failed fold fit refitted with nlminb), fits stopped at the
# 2,000-cycle limit, and fits that failed outright.
# Input: report_v3/tables/estimation_counts.csv (s23/estimation_counts.R).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

ec <- utils::read.csv(rt("estimation_counts.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(ec) == 6)
na <- function(x) ifelse(is.na(x), "--", cnt(x))
studies <- c("S1 (E4)" = "Single-item simulations", S2 = "Multi-item simulations", S3 = "Tests with altered items", S4 = "Application")
stopifnot(all(ec$study %in% names(studies)))
fits <- c("known theta" = "Known ability", "full data" = "Full data", fold = "Cross-validation folds")
tab <- data.frame(study = ifelse(!duplicated(ec$study), studies[ec$study], ""), fits = fits[ec$fits], n = cnt(ec$n),
                  refits = na(ec$refits), cap = na(ec$at_cap), failed = na(ec$failed))
write_tabular(tab, "tab_A_estimation.tex", tight(c("l", "l", rep("r", 4)), "6pt"),
  header = "Study & Fits & Number & Refitted & At the cycle limit & Failed \\\\")
