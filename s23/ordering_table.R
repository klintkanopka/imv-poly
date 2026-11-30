# ordering_table.R -- the Section 4.5 table (study S3, tests with altered
# items): one row per condition and N, from the item-level S3 output.
#
# Usage: Rscript s23/ordering_table.R
# Input: report_v3/data/partB_items.rds (one row per replication and item; 15
# five-category items, items 1-3 altered except under D0). Output:
# report_v3/tables/s3_ordering_table.csv. Columns: mean IMV(GRM, NRM) on the
# three altered items, omega_c and omega_t, with Monte Carlo SEs over the 200
# replications (each replication's mean over its three items); the share of
# altered items and of the 12 unaltered items with IMV(GRM, NRM) > 0 on omega_c,
# with SEs computed the same way. Before writing, every mean and share is
# checked against s3_summary.csv, p3b_detection.csv and s3_premium_fpr.csv.

ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
TB <- file.path(ROOT, "report_v3", "tables")
p <- readRDS(file.path(ROOT, "report_v3", "data", "partB_items.rds"))
stopifnot(nrow(p) == 16 * 200 * 15, !anyNA(p[, c("premium_grm_c1", "premium_grm_t")]))
conds <- c(D0 = "None", D1 = "Swapped", D2 = "Indistinct", D3 = "Scrambled")

# mean and Monte Carlo SE over replications of a per-replication mean
mc <- function(v, rep) { r <- tapply(v, rep, mean); c(mean = mean(r), se = stats::sd(r) / sqrt(length(r)), reps = length(r)) }
rows <- do.call(rbind, lapply(names(conds), function(d) do.call(rbind, lapply(c(250, 500, 1000, 2500), function(n) {
  x <- p[p$departure == d & p$N == n, ]; a <- x[x$target, ]; u <- x[!x$target, ]
  oc <- mc(a$premium_grm_c1, a$rep); ot <- mc(a$premium_grm_t, a$rep)
  fa <- mc(a$premium_grm_c1 > 0, a$rep); fu <- mc(u$premium_grm_c1 > 0, u$rep)
  altered <- d != "D0"
  data.frame(departure = d, condition = conds[[d]], N = n, reps = oc[["reps"]],
             altered_c = if (altered) oc[["mean"]] else NA, altered_c_se = if (altered) oc[["se"]] else NA,
             altered_t = if (altered) ot[["mean"]] else NA, altered_t_se = if (altered) ot[["se"]] else NA,
             altered_flagged = if (altered) fa[["mean"]] else NA, altered_flagged_se = if (altered) fa[["se"]] else NA,
             clean_flagged = fu[["mean"]], clean_flagged_se = fu[["se"]])
}))))

# the same quantities as stored by the S3 analysis
s <- utils::read.csv(file.path(TB, "s3_summary.csv")); s <- s[s$target, ]
dt <- utils::read.csv(file.path(TB, "p3b_detection.csv")); dt <- dt[dt$quantity == "premium omega_c(1) (GRM -> NRM)", ]
fp <- utils::read.csv(file.path(TB, "s3_premium_fpr.csv"))
k <- function(d) paste(d$departure, d$N)
al <- rows$departure != "D0"
stopifnot(isTRUE(all.equal(rows$altered_c[al], s$premium_grm_c1[match(k(rows), k(s))][al], tolerance = 1e-12)),
          isTRUE(all.equal(rows$altered_t[al], s$premium_grm_t[match(k(rows), k(s))][al], tolerance = 1e-12)),
          isTRUE(all.equal(rows$altered_flagged[al], dt$TPR[match(k(rows), k(dt))][al], tolerance = 1e-12)),
          isTRUE(all.equal(rows$clean_flagged, fp$fpr[match(k(rows), k(fp))], tolerance = 1e-12)))
utils::write.csv(rows, file.path(TB, "s3_ordering_table.csv"), row.names = FALSE)
message("wrote report_v3/tables/s3_ordering_table.csv (", nrow(rows), " rows; matches s3_summary, p3b_detection and s3_premium_fpr)")
