# part_c.R -- E6 Part C: the NRM deficit in S2 against N.
#
# Usage: Rscript e6/part_c.R
# Inputs: report_v3/tables/s2_cell_means.csv (cell means) and
# report_v3/data/partA_replication_summary.rds (the 200 replications per cell,
# for Monte Carlo SEs, which s2_cell_means.csv does not store; the cell means are
# checked against it). The deficit is -IMV(M*, NRM), so positive when the NRM
# predicts worse; deficit x N is constant in N if the deficit is estimation
# error of order 1/N. For each J, K, profile and generating model: the slope of
# log deficit on log N (-1 when deficit x N is constant) and the ratio of the
# largest to the smallest deficit x N over the four N.
# Output: report_v3/tables/e6_s2_link.csv (one row per cell and index); item 3,
# the per-parameter cost from Part B, is added when e6_estimation_cost.csv exists.

ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(ROOT, "e6", "common.R"))
cm <- utils::read.csv(file.path(E6_TABLES, "s2_cell_means.csv"), stringsAsFactors = FALSE)
w <- readRDS(file.path(ROOT, "report_v3", "data", "partA_replication_summary.rds"))
stopifnot(nrow(cm) == 96, nrow(w) == 19200)

out <- do.call(rbind, lapply(c(t = "t", c = "c1"), function(ix) {
  col <- paste0(ix, ".true_nrm")
  m <- tapply(w[[col]], w$cell, mean); se <- tapply(w[[col]], w$cell, function(v) stats::sd(v) / sqrt(length(v)))
  n <- tapply(w[[col]], w$cell, length)
  stopifnot(isTRUE(all.equal(as.numeric(m[as.character(cm$cell)]), cm[[col]], tolerance = 1e-10)))
  data.frame(cm[, c("cell", "dgm", "N", "J", "K", "profile")], index = c(t = "omega_t", c1 = "omega_c")[[ix]],
             reps = as.integer(n[as.character(cm$cell)]), deficit = -cm[[col]], deficit_se = unname(se[as.character(cm$cell)]),
             deficit_x_N = -cm[[col]] * cm$N, deficit_x_N_se = unname(se[as.character(cm$cell)]) * cm$N)
}))
grp <- interaction(out$dgm, out$J, out$K, out$profile, out$index, drop = TRUE)
out$slope_log_N <- stats::ave(seq_len(nrow(out)), grp, FUN = function(i) {
  d <- out[i, ]; if (all(d$deficit > 0)) unname(stats::coef(stats::lm(log(d$deficit) ~ log(d$N)))[2]) else NA_real_
})
out$ratio_max_min <- stats::ave(out$deficit_x_N, grp, FUN = function(v) if (all(v > 0)) max(v) / min(v) else NA_real_)
# item 3: beside the per-parameter cost of Part B for the matching single item (same family and K;
# c = 0 for the symmetric profile, 1.5 for the skewed one, whose S2 items have random slopes and
# thresholds centred at 1.5, so the match is approximate): N x mean cost over the non-excluded N >= 1,000,
# divided by the item's K parameters, times the NRM's K - 2 extra parameters per item
cost_file <- file.path(E6_TABLES, "e6_estimation_cost.csv")
if (file.exists(cost_file)) {
  ec <- utils::read.csv(cost_file, stringsAsFactors = FALSE)
  ec <- ec[!ec$excluded & ec$N >= 1000 & ec$family != "2PL", ]
  pp <- aggregate(N_x_mean ~ item + index + K, ec, mean); pp$per_param_x_N <- pp$N_x_mean / pp$K
  out$e6_item <- sprintf("%s K=%d c=%s", toupper(out$dgm), out$K, ifelse(out$profile == "symmetric", "0", "1.5"))
  out$e6_per_param_x_N <- pp$per_param_x_N[match(paste(out$e6_item, out$index), paste(pp$item, pp$index))]
  out$e6_extra_x_N <- (out$K - 2) * out$e6_per_param_x_N
  out$deficit_over_e6 <- out$deficit_x_N / out$e6_extra_x_N
}
write_e6(out, "e6_s2_link.csv")

g <- out[!duplicated(grp), ]
for (ix in c("omega_t", "omega_c")) {
  s <- g[g$index == ix, ]
  cat(sprintf("%s: %d groups; deficit positive at every N in %d; slope of log deficit on log N median %.2f (range %.2f to %.2f); max/min of deficit x N median %.2f (range %.2f to %.2f)\n",
              ix, nrow(s), sum(!is.na(s$slope_log_N)), stats::median(s$slope_log_N, na.rm = TRUE), min(s$slope_log_N, na.rm = TRUE),
              max(s$slope_log_N, na.rm = TRUE), stats::median(s$ratio_max_min, na.rm = TRUE), min(s$ratio_max_min, na.rm = TRUE),
              max(s$ratio_max_min, na.rm = TRUE)))
}
