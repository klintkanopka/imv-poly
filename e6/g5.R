# g5.R -- E6 diagnostic G5: is the small gap
# between the package and the population values finite-sample bias?
#
# Usage: Rscript e6/g5.R
# Item: GRM K = 3, c = 0. Cases: (a) oracle over prevalence, the E2 protocol (a
# first draw of N gives the prevalence baseline, a second draw is scored);
# (b) common shift delta = 0.2, the shifted item the baseline, one scored draw.
# For N = 50,000, 200,000 and 800,000, package samples are added in batches of
# 50 until the SE of the relative difference (package mean - population) /
# population is at most 0.15 percent on both omega_t and omega_c. Seeds:
# 9.5e7 + 1e6 case + 1e5 n + r. Pass: the gap at N = 800,000 is at most half the
# gap at N = 50,000, or the 95 percent intervals at all three N include zero
# (checked per case and index). Output: report_v3/tables/e6_g5.csv.

ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(ROOT, "e6", "common.R"))
load_imv_pkg(ROOT)
CORES <- max(1L, parallel::detectCores() - 1L)
NS <- c(50000, 200000, 800000)
TOL <- 0.0015
`%||%` <- function(a, b) if (is.null(a)) b else a
it <- item_grm(3, 0); bs <- perturb(it, "common", 0.2)
cases <- list(a = list(label = "oracle over prevalence", pop = pop_imv(it, "prevalence")),
              b = list(label = "common shift 0.2", pop = pop_imv(it, bs)))

one <- function(case, N, seed) {
  set.seed(seed)
  if (case == "a") {
    xb <- sample_multinomial(item_prob(it, stats::rnorm(N)))
    P1 <- item_prob(it, stats::rnorm(N)); x <- sample_multinomial(P1); P0 <- tabulate(xb + 1L, it$K) / N
  } else {
    th <- stats::rnorm(N); P1 <- item_prob(it, th); x <- sample_multinomial(P1); P0 <- item_prob(bs, th)
  }
  v <- pkg_polytomous_imv(x, P0, P1, it$K)
  c(omega_t = v$omega_t, omega_c = v$omega_c1)
}

out <- do.call(rbind, lapply(seq_along(cases), function(ci) do.call(rbind, lapply(seq_along(NS), function(ni) {
  case <- names(cases)[ci]; N <- NS[ni]; pop <- c(cases[[case]]$pop$omega_t, cases[[case]]$pop$omega_c)
  base <- 9.5e7 + 1e6 * ci + 1e5 * ni
  draws <- NULL
  repeat {
    r <- nrow(draws) %||% 0L
    draws <- rbind(draws, do.call(rbind, parallel::mclapply(r + 1:50, function(k) one(case, N, base + k), mc.cores = CORES)))
    se_rel <- apply(draws, 2, stats::sd) / sqrt(nrow(draws)) / pop
    if (all(se_rel <= TOL) || nrow(draws) >= 20000) break
  }
  rel <- (colMeans(draws) - pop) / pop
  message(sprintf("case %s, N = %s: %d samples", case, format(N, big.mark = ","), nrow(draws)))
  data.frame(case = cases[[case]]$label, N = N, index = c("omega_t", "omega_c"), samples = nrow(draws), population = pop,
             package_mean = colMeans(draws), rel_diff = rel, rel_se = se_rel, rel_lo = rel - 1.96 * se_rel, rel_hi = rel + 1.96 * se_rel)
}))))

g <- split(out, interaction(out$case, out$index, drop = TRUE))
verdict <- do.call(rbind, lapply(g, function(d) {
  d <- d[order(d$N), ]
  halves <- abs(d$rel_diff[3]) <= abs(d$rel_diff[1]) / 2
  zero <- all(d$rel_lo <= 0 & d$rel_hi >= 0)
  data.frame(case = d$case[1], index = d$index[1], gap_50k = d$rel_diff[1], gap_200k = d$rel_diff[2], gap_800k = d$rel_diff[3],
             halves = halves, all_include_zero = zero, pass = halves || zero)
}))
out$pass <- verdict$pass[match(paste(out$case, out$index), paste(verdict$case, verdict$index))]
write_e6(out, "e6_g5.csv")
print(verdict, row.names = FALSE, digits = 3)
cat(sprintf("G5: %s\n", if (all(verdict$pass)) "PASS" else "FAIL"))
