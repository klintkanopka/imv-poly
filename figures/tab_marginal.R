# tab_marginal.R -- study S6: plug-in against marginal
# predictions from the same fold fits.
# Inputs (FIG_RT, from s6/collect.R): s6_partA_by_JN.csv (Part A, 24 S2 cells,
# 200 replications each: IMV(CTT, generating model), package default, all
# items, means over the 6 cells of each J and N); s6_partB_items.csv (Part B,
# stress design: IMV(true, misspecified) of the fifth item, slope 8 against
# 1.2, mean over 20 replications, package default).
# Relative difference: (marginal - plug-in) / |plug-in|, in percent.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))

a <- utils::read.csv(rt("s6_partA_by_JN.csv"), stringsAsFactors = FALSE)
a <- a[a$role == "ctt_true" & a$scope == "all" & a$estimator == "default", ]
b <- utils::read.csv(rt("s6_partB_items.csv"), stringsAsFactors = FALSE)
b <- b[b$item == "5" & b$estimator == "default", ]
stopifnot(nrow(a) == 8, all(a$cells == 6), nrow(b) == 6)

jn <- unique(a[order(a$J, a$N), c("J", "N")])
cols <- function(ix) {
  d <- merge(jn, a[a$index == ix, ], by = c("J", "N"), sort = FALSE)
  d <- d[order(d$J, d$N), ]
  cbind(f3(d$mean_plugin), f3(d$mean_marginal), num(100 * d$rel_diff, 1))
}
up <- cbind(ifelse(duplicated(jn$J), "", jn$J), cnt(jn$N), cols("t"), cols("c"))
rows_a <- paste0(apply(up, 1, paste, collapse = " & "), " \\\\")

pb <- function(p, ix) f3(b$mean[b$prediction == p & b$index == ix])
lab <- c(plugin = "Plug-in", marginal = "Marginal", known = "Known ability")
rows_b <- sprintf("\\multicolumn{2}{@{}l}{%s} & \\multicolumn{3}{c}{%s} & \\multicolumn{3}{c}{%s} \\\\",
                  lab, vapply(names(lab), pb, "", ix = "t"), vapply(names(lab), pb, "", ix = "c"))

out <- c(sprintf("\\begin{tabular}{%s}", tight(c("r", "r", rep("r", 6)), "5pt")), "\\toprule",
         "& & \\multicolumn{3}{c}{$\\ot$} & \\multicolumn{3}{c}{$\\oc$} \\\\",
         "\\cmidrule(lr){3-5} \\cmidrule(lr){6-8}",
         "$J$ & $N$ & Plug-in & Marginal & Rel.\\ diff.\\ (\\%) & Plug-in & Marginal & Rel.\\ diff.\\ (\\%) \\\\",
         "\\midrule",
         sprintf("\\multicolumn{8}{@{}l}{\\emph{A. %s, simulated data (6 cells $\\times$ 200 replications each)}} \\\\", H_CTT),
         rows_a,
         "\\midrule",
         "\\multicolumn{8}{@{}l}{\\emph{B. $\\IMV(M^*, M')$, fifth item of the stress design (slope 8; $M'$: slope 1.2; 20 replications)}} \\\\",
         rows_b,
         "\\bottomrule", "\\end{tabular}")
writeLines(out, file.path(TAB, "tab_marginal.tex"))
message("wrote ", file.path(basename(TAB), "tab_marginal.tex"))
