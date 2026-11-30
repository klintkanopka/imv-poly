# gates.R -- E6 gates G1 to G3, as first specified; G4 needs Part B.
#
# Usage: Rscript e6/gates.R
#   G1  2PL, b = 0, common shift: the delta at which the IMV equals 0.004, for
#       a = 0.5, 1, 1.5, 2; pass when it rounds to 0.200, 0.158, 0.140, 0.130.
#   G2  population omega_t and omega_c of oracle over prevalence for the 12
#       polytomous items, against Table A1 (report_v3/tables/e2_items.csv, one
#       E2 draw per item). The Monte Carlo SD of one draw comes from 20 further
#       draws of the E2 protocol (seeds 92000 + 100 i + r); pass when Table A1
#       is within two SDs of the population value.
#   G3  GRM K = 3, c = 0, common shift delta = 0.2 and 0.3: population values
#       against imv_t() and imv_c() on 20 samples of N = 200,000 (seeds 93000 +
#       100 j + r); the shifted item is the baseline, the true item the enhanced
#       prediction. Pass when the population value is within two SEs of the mean.
# Output: report_v3/tables/e6_gates.csv.

ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(ROOT, "e6", "common.R"))
load_imv_pkg(ROOT)
CORES <- max(1L, parallel::detectCores() - 1L)
N_MC <- 200000

# G1
g1 <- do.call(rbind, lapply(c(0.5, 1, 1.5, 2), function(a) {
  it <- item_2pl(a, 0)
  d <- stats::uniroot(function(x) pop_imv(it, perturb(it, "common", x))$omega_t - 0.004, c(1e-4, 1), tol = 1e-10)$root
  want <- c(`0.5` = 0.200, `1` = 0.158, `1.5` = 0.140, `2` = 0.130)[[as.character(a)]]
  data.frame(gate = "G1", item = it$id, check = "delta at IMV = 0.004", value = d, target = want, mc_sd = NA, mc_se = NA,
             mc_mean = NA, reps = NA, pass = round(d, 3) == want)
}))

# G2
a1 <- utils::read.csv(file.path(E6_TABLES, "e2_items.csv"), stringsAsFactors = FALSE)
pol <- Filter(function(it) it$family != "2PL", e6_items())
g2 <- do.call(rbind, parallel::mclapply(seq_along(pol), function(i) {
  it <- pol[[i]]; pv <- pop_imv(it, "prevalence")
  mc <- t(vapply(1:20, function(r) {
    set.seed(92000 + 100 * i + r)
    xb <- sample_multinomial(item_prob(it, stats::rnorm(N_MC)))
    P <- item_prob(it, stats::rnorm(N_MC)); x <- sample_multinomial(P)
    v <- pkg_polytomous_imv(x, tabulate(xb + 1L, it$K) / N_MC, P, it$K)
    c(t = v$omega_t, c = v$omega_c1)
  }, c(t = 0, c = 0)))
  row <- a1[a1$dgm == it$model & a1$K == it$K & abs(a1$c - it$c) < 1e-9, ]
  stopifnot(nrow(row) == 1)
  sd <- apply(mc, 2, stats::sd)
  data.frame(gate = "G2", item = it$id, check = c("omega_t", "omega_c"), value = c(pv$omega_t, pv$omega_c),
             target = c(row$omega_t, row$omega_c1), mc_sd = sd, mc_se = sd / sqrt(20), mc_mean = colMeans(mc), reps = 20,
             pass = abs(c(row$omega_t, row$omega_c1) - c(pv$omega_t, pv$omega_c)) <= 2 * sd)
}, mc.cores = CORES))

# G3
it <- item_grm(3, 0)
g3 <- do.call(rbind, lapply(seq_along(c(0.2, 0.3)), function(j) {
  dl <- c(0.2, 0.3)[j]; bs <- perturb(it, "common", dl); pv <- pop_imv(it, bs)
  mc <- do.call(rbind, parallel::mclapply(1:20, function(r) {
    set.seed(93000 + 100 * j + r)
    th <- stats::rnorm(N_MC); P1 <- item_prob(it, th); x <- sample_multinomial(P1)
    v <- pkg_polytomous_imv(x, item_prob(bs, th), P1, it$K)
    c(t = v$omega_t, c = v$omega_c1)
  }, mc.cores = CORES))
  se <- apply(mc, 2, stats::sd) / sqrt(20)
  data.frame(gate = "G3", item = sprintf("%s, common shift %.1f", it$id, dl), check = c("omega_t", "omega_c"),
             value = c(pv$omega_t, pv$omega_c), target = colMeans(mc), mc_sd = apply(mc, 2, stats::sd), mc_se = se,
             mc_mean = colMeans(mc), reps = 20, pass = abs(c(pv$omega_t, pv$omega_c) - colMeans(mc)) <= 2 * se)
}))

g <- rbind(g1, g2, g3)
write_e6(g, "e6_gates.csv")
for (k in c("G1", "G2", "G3")) cat(sprintf("%s: %d of %d checks pass\n", k, sum(g$pass[g$gate == k]), sum(g$gate == k)))
print(g[!g$pass, c("gate", "item", "check", "value", "target", "mc_sd", "mc_se")], row.names = FALSE)
