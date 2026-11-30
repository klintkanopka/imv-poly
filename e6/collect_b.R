# collect_b.R -- E6 Part B: collect the element files, compare with Claim 2, run
# gate G4 and the decision rule.
#
# Usage: Rscript e6/collect_b.R [--in DIR] [--chunks 1]
# Inputs: DIR/e6b_<cell>_<chunk>.rds (e6/part_b.R; default
# report_v3/data/e6_part_b) and report_v3/tables/e6_claim2.csv (e6/claim2.R).
# A replication with a category below 5 responses is discarded and counted; a
# cell losing more than 5 percent is reported but excluded from summaries.
# Fits that failed (error) are counted and left out; fits that did not report
# convergence are counted and kept. Outputs:
#   report_v3/data/e6_part_b.rds               every replication
#   report_v3/tables/e6_estimation_cost.csv    one row per item, N and index: replications
#       kept, discarded, failed and not converged; mean, Monte Carlo SE, median,
#       N x mean (with SE), the Claim 2 prediction and the ratio of simulated to
#       predicted with its 95 percent interval
#   report_v3/tables/e6_cost_targets.csv       N at which the mean cost equals each
#       Part A target, interpolated on the log-log scale (NA outside 100 to 10,000)
#   report_v3/tables/e6_decision.csv           G4 and the decision rule, row by row

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(ROOT, "e6", "common.R"))
in_dir <- opt("in", file.path(ROOT, "report_v3", "data", "e6_part_b"))
chunks <- as.integer(opt("chunks", "1"))
TARGETS <- c(0.0004, 0.0005, 0.001, 0.0044, 0.0057, 0.01)

files <- list.files(in_dir, "^e6b_\\d{3}_\\d{2}\\.rds$", full.names = TRUE)
expected <- 20 * 7 * chunks
if (length(files) != expected) stop(sprintf("%d of %d element files in %s: run what is missing first", length(files), expected, in_dir))
el <- lapply(files, readRDS)
reps <- do.call(rbind, lapply(el, function(e) cbind(cell = e$cell, item = e$item, family = e$family, K = e$K, N = e$N, e$results)))
stopifnot(nrow(reps) == 20 * 7 * 1000, !anyDuplicated(reps[, c("cell", "rep")]))
saveRDS(reps, file.path(ROOT, "report_v3", "data", "e6_part_b.rds"))
sec <- sum(vapply(el, `[[`, 0, "seconds"))

pred <- utils::read.csv(file.path(E6_TABLES, "e6_claim2.csv"), stringsAsFactors = FALSE)
pred <- pred[pred$task %in% c("imv", "omega_t", "omega_c"), ]
long <- do.call(rbind, lapply(c("imv", "omega_t", "omega_c"), function(ix) {
  d <- reps[(reps$family == "2PL") == (ix == "imv"), ]   # 2PL items have the dichotomous IMV only
  do.call(rbind, lapply(split(d, d$cell), function(x) {
    ok <- !x$discarded & is.na(x$error); v <- x[[ix]][ok]
    m <- mean(v); se <- stats::sd(v) / sqrt(length(v))
    p <- pred$pred_x_N[pred$item == x$item[1] & pred$task == ix] / x$N[1]
    data.frame(item = x$item[1], family = x$family[1], K = x$K[1], N = x$N[1], index = ix, reps = nrow(x),
               discarded = sum(x$discarded), failed = sum(!is.na(x$error)), not_converged = sum(ok & !x$converged %in% TRUE),
               excluded = mean(x$discarded) > 0.05, kept = sum(ok), mean = m, se = se, median = stats::median(v),
               N_x_mean = x$N[1] * m, N_x_se = x$N[1] * se, predicted = p, ratio = m / p,
               ratio_lo = (m - 1.96 * se) / p, ratio_hi = (m + 1.96 * se) / p)
  }))
}))
long <- long[order(match(long$item, vapply(e6_items(), `[[`, "", "id")), long$index, long$N), ]
write_e6(long, "e6_estimation_cost.csv")

tg <- do.call(rbind, lapply(split(long, interaction(long$item, long$index, drop = TRUE)), function(d) {
  d <- d[!d$excluded & d$mean > 0, ]; d <- d[order(d$N), ]
  n_at <- vapply(TARGETS, function(t) {
    k <- which(d$mean[-nrow(d)] >= t & d$mean[-1] < t)[1]
    if (is.na(k)) return(NA_real_)
    x <- log(d$N[k + 0:1]); y <- log(d$mean[k + 0:1])
    exp(x[1] + (log(t) - y[1]) * diff(x) / diff(y))
  }, 0)
  cbind(d[1, c("item", "family", "K", "index")], as.data.frame(setNames(as.list(n_at), paste0("N_at_", formatC(TARGETS, format = "fg")))))
}))
write_e6(tg, "e6_cost_targets.csv")

# G4: 2PL at N >= 500 within 10 percent of k / (2N w logit w), k = 2 (the Claim 2 prediction, whose trace is 2)
g4 <- long[long$family == "2PL" & long$N >= 500, ]
dec <- long[long$family != "2PL" & long$N >= 1000 & long$index %in% c("omega_t", "omega_c"), ]
out <- rbind(cbind(check = "G4", g4[, c("item", "N", "index", "excluded", "ratio", "ratio_lo", "ratio_hi")], pass = !g4$excluded & abs(g4$ratio - 1) <= 0.10),
             cbind(check = "decision rule", dec[, c("item", "N", "index", "excluded", "ratio", "ratio_lo", "ratio_hi")],
                   pass = !dec$excluded & dec$ratio >= 0.9 & dec$ratio <= 1.1))
write_e6(out, "e6_decision.csv")
cat(sprintf("Part B: %d replications, %.1f CPU hours; %d discarded, %d failed fits, %d not converged; %d cells excluded\n",
            nrow(reps), sec / 3600, sum(reps$discarded), sum(!is.na(reps$error)),
            sum(!reps$discarded & is.na(reps$error) & !reps$converged %in% TRUE), sum(long$excluded[!duplicated(long[, c("item", "N")])])))
for (k in c("G4", "decision rule")) {
  x <- out[out$check == k, ]
  cat(sprintf("%s: %d of %d rows pass; ratio %.3f to %.3f\n", k, sum(x$pass), nrow(x), min(x$ratio), max(x$ratio)))
}
