# fig5_clusters.R -- which design factor separates the clusters of Figure 5
# (study S2, 96 cells x 200 replications).
#
# Usage: Rscript s23/fig5_clusters.R
# Input: report_v3/data/partA_replication_summary.rds. Within each N, linear
# models of each outcome on J, K, profile and generating model as factors:
# R^2 of each factor alone, of all four jointly, and each factor's unique share
# (joint R^2 minus the R^2 without it). Outcomes: log10 |dBIC| (|dBIC| floored at
# 0.01, as Figure 5 draws it) and IMV(M-bar, M*) on omega_t. Output:
# report_v3/tables/s2_fig5_clusters.csv.

ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
w <- readRDS(file.path(ROOT, "report_v3", "data", "partA_replication_summary.rds"))
stopifnot(nrow(w) == 19200, !anyNA(w$dBIC), !anyNA(w$t.wrong_true))
message(sum(abs(w$dBIC) < 0.01), " replications with |dBIC| < 0.01 are drawn at 0.01 (none dropped)")
d <- data.frame(N = w$N, J = factor(w$J), K = factor(w$K), profile = factor(w$profile), dgm = factor(w$dgm),
                log_bic = log10(pmax(abs(w$dBIC), 0.01)), imv_t = w$t.wrong_true)
fac <- c("J", "K", "profile", "dgm")
r2 <- function(x, y, f) if (length(f)) summary(stats::lm(stats::reformulate(f, y), x))$r.squared else 0
out <- do.call(rbind, lapply(sort(unique(d$N)), function(n) do.call(rbind, lapply(c("log_bic", "imv_t"), function(y) {
  x <- d[d$N == n, ]; joint <- r2(x, y, fac)
  data.frame(N = n, outcome = y, factor = c(fac, "all four"), n = nrow(x),
             alone = c(vapply(fac, function(f) r2(x, y, f), 0), joint),
             unique = c(vapply(fac, function(f) joint - r2(x, y, setdiff(fac, f)), 0), joint))
}))))
utils::write.csv(out, file.path(ROOT, "report_v3", "tables", "s2_fig5_clusters.csv"), row.names = FALSE)
print(within(out, { alone <- round(alone, 3); unique <- round(unique, 3) }), row.names = FALSE)
