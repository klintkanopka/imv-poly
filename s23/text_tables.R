# text_tables.R -- S2 and S3 summaries that the text of Sections 4 and 5 cites,
# written to report_v3/tables so that figures/values_v3.R reads only that
# folder.
#
# Usage: Rscript s23/text_tables.R
#   s2_cell_means.csv     per design cell: means of IMV(CTT, M*), IMV(Mbar, M*),
#                         IMV(M*, NRM), Oracle and Overfit on both indices (package default)
#   s2_selection.csv      by generating model and N, plus "all" rows: decisive shares
#                         of BIC, AIC and Vuong, IMV(Mbar, M*) > 0, decisive BIC with a
#                         gain below 1 per thousand, median |dBIC|, LRT rejections
#   s2_lrt_by_k.csv       LRT rejections of the GPCM against the NRM, GRM data, by K
#   s3_summary.csv        by departure, N and target/clean: mean premiums, mean
#                         boundary IMVs, share whose labelled order maximises omega_t
#   s3_premium_fpr.csv    false-positive rate of premium omega_c(1) (GRM -> NRM) > 0 on
#                         clean items, by departure and N
#   s3_nrm_boundary_flags.csv  share of NRM boundaries whose bootstrap interval
#                         includes zero, clean and target items, by departure and N
root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), ".."))
D <- file.path(root, "report_v3", "data"); OUT <- file.path(root, "report_v3", "tables")
w <- readRDS(file.path(D, "partA_replication_summary.rds"))

q <- c("t.ctt_true", "c1.ctt_true", "t.wrong_true", "c1.wrong_true", "t.true_nrm", "c1.true_nrm", "t.oracle", "c1.oracle",
       "t.overfit", "c1.overfit")
cm <- aggregate(w[, q], w[, c("cell", "dgm", "N", "J", "K", "profile")], mean)
utils::write.csv(cm[order(cm$cell), ], file.path(OUT, "s2_cell_means.csv"), row.names = FALSE)

sel <- function(x) data.frame(reps = nrow(x),
  bic_decisive = mean(abs(x$dBIC) > 10, na.rm = TRUE), aic_decisive = mean(abs(x$dAIC) > 4, na.rm = TRUE),
  vuong_decisive = mean(x$vuong_p < 0.05, na.rm = TRUE), imv_positive = mean(x$t.wrong_true > 0),
  bic_decisive_gain_below_1 = mean(abs(x$dBIC) > 10 & 1000 * x$t.wrong_true < 1, na.rm = TRUE),
  median_abs_dbic = stats::median(abs(x$dBIC), na.rm = TRUE), median_true_nrm_t = stats::median(x$t.true_nrm),
  lrt_reject = mean(x$lrt_p < 0.05, na.rm = TRUE))
s <- rbind(
  do.call(rbind, lapply(split(w, list(w$dgm, w$N)), function(x) cbind(dgm = x$dgm[1], N = as.character(x$N[1]), J = "all", sel(x)))),
  do.call(rbind, lapply(split(w, w$N), function(x) cbind(dgm = "all", N = as.character(x$N[1]), J = "all", sel(x)))),
  cbind(dgm = "all", N = "2500", J = "25", sel(w[w$N == 2500 & w$J == 25, ])),
  cbind(dgm = "all", N = "all", J = "all", sel(w)))
utils::write.csv(s, file.path(OUT, "s2_selection.csv"), row.names = FALSE)
# LRT rejections of the GPCM against the NRM on GRM data, by K (the text's breakdown)
lk <- aggregate(cbind(lrt_reject = lrt_p < 0.05) ~ K, w[w$dgm == "grm", ], mean)
utils::write.csv(lk, file.path(OUT, "s2_lrt_by_k.csv"), row.names = FALSE)

B <- readRDS(file.path(D, "partB_items.rds"))
B$labelled_order_best <- B$order_rank == 1
v <- c("premium_grm_c1", "premium_grm_t", "premium_gpcm_c1", "sep_nrm_01", "sep_nrm_12", "sep_nrm_23", "sep_nrm_34",
       "sep_grm_01", "sep_grm_12", "sep_grm_23", "sep_grm_34", "labelled_order_best")
s3 <- aggregate(B[, v], list(departure = B$departure, N = B$N, target = B$target), mean, na.rm = TRUE)
utils::write.csv(s3[order(s3$departure, s3$N, -s3$target), ], file.path(OUT, "s3_summary.csv"), row.names = FALSE)
fp <- aggregate(cbind(fpr = premium_grm_c1 > 0) ~ departure + N, B[!B$target, ], mean)
utils::write.csv(fp, file.path(OUT, "s3_premium_fpr.csv"), row.names = FALSE)
bn <- readRDS(file.path(D, "partB0_boot_nrm.rds"))
bn$includes_zero <- bn$lo <= 0 & bn$hi >= 0
bn$items <- ifelse(bn$item <= 3, "target", "clean")
fl <- aggregate(includes_zero ~ departure + N + items, bn, mean)
utils::write.csv(fl, file.path(OUT, "s3_nrm_boundary_flags.csv"), row.names = FALSE)
message("wrote s2_cell_means.csv, s2_selection.csv, s3_summary.csv, s3_premium_fpr.csv, s3_nrm_boundary_flags.csv")
