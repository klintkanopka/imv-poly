# gates_revised.R -- E6 gates as revised, the ones in force. The original gates and their outcomes stay in
# report_v3/tables/e6_gates.csv (e6/gates.R).
#
# Usage: Rscript e6/gates_revised.R
#   G1'  2PL, b = 0, common shift: delta at an IMV of 0.004 within 0.001 of the
#        crossings in Ben's artifact, 0.2005, 0.1576, 0.1400, 0.1297.
#   G2'  the 24 item-by-index checks: mean of the 20 package draws already in
#        e6_gates.csv (gate G2, seeds 92000 + 100 i + r) against the population
#        value; relative difference under 2 percent, with its 95 percent interval.
#   G3'  GRM K = 3, c = 0, common shift 0.2 and 0.3: mean of 200 package samples
#        of N = 200,000 (seeds 94000 + 1000 delta + r, the diagnostic of the first
#        report; one scored draw each, the baseline being the shifted item)
#        against the population value; relative difference under 2 percent.
# Output: report_v3/tables/e6_gates_revised.csv.

ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(ROOT, "e6", "common.R"))
load_imv_pkg(ROOT)
CORES <- max(1L, parallel::detectCores() - 1L)
row <- function(gate, item, check, pop, mean, se, n, pass, ref = NA) {
  rel <- (mean - pop) / pop
  data.frame(gate = gate, item = item, check = check, population = pop, reference = ref, package_mean = mean, package_se = se,
             samples = n, rel_diff = rel, rel_lo = rel - 1.96 * se / abs(pop), rel_hi = rel + 1.96 * se / abs(pop), pass = pass)
}

# G1'
ben <- c(0.2005, 0.1576, 0.1400, 0.1297)
g1 <- do.call(rbind, lapply(seq_along(ben), function(i) {
  it <- item_2pl(c(0.5, 1, 1.5, 2)[i], 0)
  d <- stats::uniroot(function(x) pop_imv(it, perturb(it, "common", x))$omega_t - 0.004, c(1e-4, 1), tol = 1e-10)$root
  out <- row("G1'", it$id, "delta at IMV = 0.004", d, NA, NA, NA, abs(d - ben[i]) <= 0.001, ben[i])
  out$rel_diff <- out$rel_lo <- out$rel_hi <- NA
  out
}))

# G2', from the stored 20-draw means
old <- utils::read.csv(file.path(E6_TABLES, "e6_gates.csv"), stringsAsFactors = FALSE)
old <- old[old$gate == "G2", ]
stopifnot(nrow(old) == 24, all(old$reps == 20))
g2 <- row("G2'", old$item, old$check, old$value, old$mc_mean, old$mc_se, old$reps,
          abs(old$mc_mean - old$value) / abs(old$value) < 0.02, old$target)

# G3', 200 samples per shift
it <- item_grm(3, 0)
g3 <- do.call(rbind, lapply(c(0.2, 0.3), function(dl) {
  bs <- perturb(it, "common", dl); pv <- pop_imv(it, bs)
  mc <- do.call(rbind, parallel::mclapply(1:200, function(r) {
    set.seed(94000 + 1000 * dl + r)
    th <- stats::rnorm(200000); P1 <- item_prob(it, th); x <- sample_multinomial(P1)
    v <- pkg_polytomous_imv(x, item_prob(bs, th), P1, it$K)
    c(t = v$omega_t, c = v$omega_c1)
  }, mc.cores = CORES))
  m <- colMeans(mc); se <- apply(mc, 2, stats::sd) / sqrt(nrow(mc)); pop <- c(pv$omega_t, pv$omega_c)
  row("G3'", sprintf("%s, common shift %.1f", it$id, dl), c("omega_t", "omega_c"), pop, m, se, nrow(mc), abs(m - pop) / pop < 0.02)
}))

g <- rbind(g1, g2, g3)
write_e6(g, "e6_gates_revised.csv")
for (k in c("G1'", "G2'", "G3'")) cat(sprintf("%s: %d of %d checks pass\n", k, sum(g$pass[g$gate == k]), sum(g$gate == k)))
x <- g[g$gate != "G1'", ]
cat(sprintf("relative differences: %d negative of %d; range %.2f%% to %.2f%%; largest |diff| %.2f%% (%s, %s)\n",
            sum(x$rel_diff < 0), nrow(x), 100 * min(x$rel_diff), 100 * max(x$rel_diff),
            100 * max(abs(x$rel_diff)), x$item[which.max(abs(x$rel_diff))], x$check[which.max(abs(x$rel_diff))]))
