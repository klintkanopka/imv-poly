# stage3_checks.R -- S2 and S3 checks asked for in stage 3 (task C).
#
# Usage: Rscript s23/stage3_checks.R    (reads report_v3/data, report/; writes report_v3/tables)
#   s2_merge_sensitivity_within.csv  GPCM-generated data: IMV(wrong, true) and the
#       selection shares of Table 3, computed within each design cell on all
#       replications and on those with no merged item, then averaged (equal
#       weights) over the cells with at least 50 replications without a merge,
#       by N; the same cells enter both columns
#   p3b_fpr_old_new.csv  Figure 5: false-positive rate on clean items (items
#       4-15, every departure) of every diagnostic, by N, old beside new
#   s2_realized_k.csv    share of replications (and of items) whose realized K
#       differs from the generated K, by design cell
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), ".."))
D <- file.path(root, "report_v3", "data"); OUT <- file.path(root, "report_v3", "tables"); OLD <- file.path(root, "report")

# ---- merge sensitivity within cell -------------------------------------------------
w <- readRDS(file.path(D, "partA_replication_summary.rds"))
st <- function(x) c(wrong_true_t = mean(x$t.wrong_true), wrong_true_c = mean(x$c1.wrong_true),
                    bic = mean(abs(x$dBIC) > 10, na.rm = TRUE), aic = mean(abs(x$dAIC) > 4, na.rm = TRUE),
                    vuong = mean(x$vuong_p < 0.05, na.rm = TRUE), imv_pos = mean(x$t.wrong_true > 0),
                    bic_small = mean(abs(x$dBIC) > 10 & 1000 * x$t.wrong_true < 1, na.rm = TRUE),
                    med_nrm = stats::median(x$t.true_nrm))
gp <- w[w$dgm == "gpcm", ]
per <- do.call(rbind, lapply(split(gp, gp$cell), function(x) {
  nm <- x[!x$any_merged, ]
  if (nrow(nm) < 50) return(NULL)
  rbind(data.frame(cell = x$cell[1], N = x$N[1], J = x$J[1], K = x$K[1], profile = x$profile[1], subset = "all",
                   reps = nrow(x), t(st(x))),
        data.frame(cell = x$cell[1], N = x$N[1], J = x$J[1], K = x$K[1], profile = x$profile[1], subset = "no merged item",
                   reps = nrow(nm), t(st(nm))))
}))
qs <- c("wrong_true_t", "wrong_true_c", "bic", "aic", "vuong", "imv_pos", "bic_small", "med_nrm")
avg <- do.call(rbind, lapply(split(per, list(per$N, per$subset)), function(x)
  data.frame(N = x$N[1], subset = x$subset[1], cells = nrow(x), reps = sum(x$reps), t(colMeans(x[, qs])))))
avg <- avg[order(avg$N, avg$subset), ]
avg$cells_excluded <- 12 - avg$cells   # 12 GPCM cells per N (2 J x 3 K x 2 profiles)
utils::write.csv(avg, file.path(OUT, "s2_merge_sensitivity_within.csv"), row.names = FALSE)
utils::write.csv(per, file.path(OUT, "s2_merge_sensitivity_cells.csv"), row.names = FALSE)

# ---- Figure 5: false-positive rates on clean items, old and new ----------------------
fpr <- function(B, bg, det) {
  B <- B[!B$target, ]
  adj_n <- c("sep_nrm_01", "sep_nrm_12", "sep_nrm_23", "sep_nrm_34")
  weak <- aggregate(cbind(rate = apply(B[, adj_n], 1, function(v) any(v < 0.01, na.rm = TRUE))) ~ N, B, mean)
  neg <- aggregate(cbind(rate = hi < 0) ~ N, bg[bg$item > 3, ], mean)
  d <- aggregate(FPR_clean ~ quantity + N, det, mean)
  rbind(data.frame(quantity = d$quantity, N = d$N, rate = d$FPR_clean),
        data.frame(quantity = "weak NRM boundary (absolute)", N = weak$N, rate = weak$rate),
        data.frame(quantity = "negative GRM boundary (bootstrap)", N = neg$N, rate = neg$rate))
}
old <- fpr(readRDS(file.path(OLD, "data", "partB_items.rds")), readRDS(file.path(OLD, "data", "partB0_boot_grm.rds")),
           utils::read.csv(file.path(OLD, "tables", "p3b_detection.csv"), stringsAsFactors = FALSE))
new <- fpr(readRDS(file.path(D, "partB_items.rds")), readRDS(file.path(D, "partB0_boot_grm.rds")),
           utils::read.csv(file.path(OUT, "p3b_detection.csv"), stringsAsFactors = FALSE))
f5 <- merge(old, new, by = c("quantity", "N"), suffixes = c("_old", "_new"))
f5 <- f5[order(f5$quantity, f5$N), ]
utils::write.csv(f5, file.path(OUT, "p3b_fpr_old_new.csv"), row.names = FALSE)

# ---- realized K -------------------------------------------------------------------------
m <- readRDS(file.path(D, "s2_merge.rds"))
m$changed <- m$K_final != m$K_orig
rk <- merge(aggregate(cbind(items_changed = changed) ~ cell + dgm + N + J + K + profile, m, mean),
            aggregate(cbind(reps_changed = changed) ~ cell + rep, m, any), by = "cell")
rk <- aggregate(cbind(reps_changed, items_changed) ~ cell + dgm + N + J + K + profile, rk, mean)
rk <- rk[order(rk$cell), ]
utils::write.csv(rk, file.path(OUT, "s2_realized_k.csv"), row.names = FALSE)
message("wrote s2_merge_sensitivity_within.csv, p3b_fpr_old_new.csv, s2_realized_k.csv")
