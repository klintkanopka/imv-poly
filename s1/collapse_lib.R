# collapse_lib.R -- collapse convergence (Proposition 2) on the package engine,
# shared by the Figure 1 study (s1/collapse.R, out of sample) and gate G3
# (gates/g3_identities.R, in sample as in Phase 0). Adapted from
# tests/test_weights.R; requires R/simulators.R, R/imv_poly.R (collapse_*),
# R/imv_pkg.R.
#
# GRM, a = 1, theta ~ N(0, 1), N = 200,000, oracle enhanced model, prevalence
# baseline. One category's frequency f is driven to zero. K = 3: the reference
# is the dichotomous IMV of the merged split; K = 5: the same index of the
# merged four-category item. With oos = FALSE the baseline is the prevalence
# of the scored draw (Phase 0); with oos = TRUE it is the prevalence of a first
# draw and a second, independent draw of N is scored (scope, S1). Seeds are
# those of tests/test_weights.R; the first draw is the Phase 0 draw.
#
# Indices (column names as in tests/test_weights.R, so figures/fig_collapse.R
# can read the output):
#   omega_c_pairs     imv_c() default (pair weights N_k N_k', single-stage)
#   omega_c_pairs_2s  two-stage omega_c from imv_c()'s components
#   omega_c_either_2s imv_c(weights = "legacy") (two-stage, N_k + N_k')
#   omega_t_varadj    imv_t() default (cut weights N_<=k (N - N_<=k)(N_k + N_k+1) / N)
#   omega_t_pairs     imv_t()'s cut IMVs under weights N_<=k (N - N_<=k) (components)
#   omega_t_category  imv_t(weights = "legacy") (cut weights N_k)
# The repository's single-stage "either" and "min" omega_c and omega_m have no
# package counterpart and are not computed.

COLLAPSE_N <- 200000

collapse_seqs3 <- function() rbind(
  data.frame(sequence = "middle", b1 = 0,
             b2 = c(0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002), vanish = 1,
             extended = rep(c(FALSE, TRUE), c(6, 2))),
  data.frame(sequence = "top", b1 = 0, b2 = 2:8, vanish = 2,
             extended = rep(c(FALSE, TRUE), c(5, 2))),
  data.frame(sequence = "bottom", b1 = -(2:8), b2 = 0, vanish = 0,
             extended = rep(c(FALSE, TRUE), c(5, 2))),
  data.frame(sequence = "unbalanced middle", b1 = 0.5, b2 = 0.52, vanish = 1,
             extended = FALSE))
merge_map3 <- list(`0` = c(0, 0, 1), `1` = c(0, 1, 1), `2` = c(0, 1, 1))

collapse_seqs5 <- function() {
  d5 <- c(0.25, 0.1, 0.05, 0.025, 0.01, 0.005, 0.0025, 0.001)
  s <- rbind(
    data.frame(sequence = "bottom", b1 = -(2:9), b2 = -0.5, b3 = 0.5, b4 = 1.5, vanish = 0),
    data.frame(sequence = "middle", b1 = -1.5, b2 = -d5, b3 = d5, b4 = 1.5, vanish = 2),
    data.frame(sequence = "top", b1 = -1.5, b2 = -0.5, b3 = 0.5, b4 = 2:9, vanish = 4))
  s$extended <- rep(rep(c(FALSE, TRUE), c(6, 2)), 3)
  s
}
merge_map5 <- list(`0` = c(0, 0, 1, 2, 3), `2` = c(0, 1, 1, 2, 3), `4` = c(0, 1, 2, 3, 3))

#' Draws of one configuration: list(base = baseline draw, test = scored draw).
collapse_draws <- function(b, seed, oos) {
  set.seed(seed)
  d1 <- sim_grm(stats::rnorm(COLLAPSE_N), 1, b)
  d2 <- if (oos) sim_grm(stats::rnorm(COLLAPSE_N), 1, b) else d1
  list(base = d1, test = d2)
}

#' The six indices of one item (see the header).
collapse_indices <- function(x, pk, P, K) {
  v <- pkg_polytomous_imv(x, pk, P, K)
  l <- pkg_legacy_imv(x, pk, P, K)
  c(omega_c_pairs = v$omega_c1, omega_c_pairs_2s = v$omega_c2, omega_c_either_2s = l[["omega_c_legacy"]],
    omega_t_varadj = v$omega_t, omega_t_pairs = v$omega_t_pairs, omega_t_category = l[["omega_t_legacy"]])
}

collapse_one3 <- function(b1, b2, vanish, seed, oos) {
  dr <- collapse_draws(c(b1, b2), seed, oos)
  x <- dr$test$x; P <- dr$test$P
  Nk <- tabulate(x + 1, 3)                      # counts of the scored responses
  pk <- tabulate(dr$base$x + 1, 3) / COLLAPSE_N  # baseline prevalence
  map <- merge_map3[[as.character(vanish)]]
  xb <- collapse_categories(x, map)
  pb <- mean(collapse_categories(dr$base$x, map))
  omega <- pkg_imv_bin(xb, pb, collapse_prob(P, map)[, 2])
  sv <- setdiff(0:2, vanish)
  fa <- Nk[sv[1] + 1] / sum(Nk[sv + 1]); fb <- 1 - fa
  v <- collapse_indices(x, pk, P, 3)
  cbind(data.frame(f = Nk[vanish + 1] / COLLAPSE_N, f_baseline = pk[vanish + 1],
                   N0 = Nk[1], N1 = Nk[2], N2 = Nk[3], omega = omega),
        t(v), pred_either_2s = fa / (1 + fa) + fb / (1 + fb),
        pred_category_top = Nk[1] / (Nk[1] + Nk[2]))
}

collapse_one5 <- function(b, vanish, seed, oos) {
  dr <- collapse_draws(b, seed, oos)
  x <- dr$test$x; P <- dr$test$P
  pk <- tabulate(dr$base$x + 1, 5) / COLLAPSE_N
  map <- merge_map5[[as.character(vanish)]]
  xm <- collapse_categories(x, map); Pm <- collapse_prob(P, map)
  pkm <- tabulate(collapse_categories(dr$base$x, map) + 1, 4) / COLLAPSE_N
  v5 <- collapse_indices(x, pk, P, 5); v4 <- collapse_indices(xm, pkm, Pm, 4)
  cbind(data.frame(f = tabulate(x + 1, 5)[vanish + 1] / COLLAPSE_N, f_baseline = pk[vanish + 1]),
        t(v5), setNames(as.data.frame(t(v4)), paste0(names(v4), "_K4")),
        setNames(as.data.frame(t(v5 / v4)), paste0("r_", names(v5))))
}

#' Both collapse tables. Seeds 520 + i (K = 3) and 540 + i (K = 5), as in
#' tests/test_weights.R. Output: list(k3, k5).
collapse_tables <- function(oos, cores = 1L) {
  s3 <- collapse_seqs3(); s5 <- collapse_seqs5()
  k3 <- do.call(rbind, parallel::mclapply(seq_len(nrow(s3)), function(i) {
    cbind(s3[i, ], collapse_one3(s3$b1[i], s3$b2[i], s3$vanish[i], seed = 520 + i, oos = oos))
  }, mc.cores = cores))
  rc <- c("omega_c_pairs", "omega_c_pairs_2s", "omega_c_either_2s", "omega_t_varadj", "omega_t_pairs", "omega_t_category")
  for (r in rc) k3[[paste0("r_", r)]] <- k3[[r]] / k3$omega
  k5 <- do.call(rbind, parallel::mclapply(seq_len(nrow(s5)), function(i) {
    cbind(s5[i, ], collapse_one5(unlist(s5[i, c("b1", "b2", "b3", "b4")]), s5$vanish[i], seed = 540 + i, oos = oos))
  }, mc.cores = cores))
  rownames(k3) <- rownames(k5) <- NULL
  list(k3 = k3, k5 = k5)
}

#' Convergence checks of tests/test_weights.R: a ratio converges to its limit
#' L when |ratio - L| is smaller at the smallest f than at the largest and the
#' linear extrapolation to f = 0 from the three smallest-f points is within
#' tol of L. Output: one row per check (sequence, quantity, limit, ratios,
#' extrapolated limit, pass), plus the two non-convergence checks of the
#' alternatives at K = 5 and the unbalanced-middle formula.
collapse_limits <- function(tabs, tol = 0.02) {
  rows <- list()
  conv <- function(d, col, limit, label, expect_converge = TRUE) {
    d <- d[order(d$f), ]
    lim <- if (is.character(limit)) d[[limit]] else rep(limit, nrow(d))
    dev <- d[[col]] - lim
    t3 <- d[1:3, ]
    icpt <- unname(stats::coef(stats::lm(I(t3[[col]] - lim[1:3]) ~ t3$f))[1])
    end <- which(!d$extended)[1]
    converges <- abs(dev[1]) < abs(dev[nrow(d)]) && abs(icpt) < tol
    rows[[length(rows) + 1]] <<- data.frame(
      sequence = d$sequence[1], quantity = label, limit = lim[1],
      ratio_end_of_brief_grid = d[[col]][end], f_end_of_brief_grid = d$f[end],
      ratio_smallest_f = d[[col]][1], f_smallest = d$f[1], extrapolated_limit = lim[1] + icpt,
      expected = if (expect_converge) "converges" else "does not converge",
      pass = if (expect_converge) converges else abs(icpt) > tol)
  }
  k3 <- tabs$k3
  for (s in c("middle", "top", "bottom")) {
    d <- k3[k3$sequence == s, ]
    conv(d, "r_omega_c_pairs", 1, "omega_c (default) / omega")
    conv(d, "r_omega_t_varadj", 1, "omega_t (default) / omega")
    conv(d, "r_omega_t_pairs", 1, "omega_t (pairs weights, components) / omega")
    conv(d, "r_omega_c_either_2s", "pred_either_2s", "omega_c (legacy) / omega vs fa/(1+fa) + fb/(1+fb)")
    conv(d, "r_omega_t_category", if (s == "top") "pred_category_top" else 1,
         sprintf("omega_t (legacy) / omega vs %s", if (s == "top") "N0/(N0+N1)" else "1"))
  }
  k5 <- tabs$k5
  for (s in c("bottom", "middle", "top")) {
    d <- k5[k5$sequence == s, ]
    d$sequence <- paste("K = 5", s)
    conv(d, "r_omega_t_varadj", 1, "K = 5 omega_t (default) / its K = 4 value")
    conv(d, "r_omega_c_pairs", 1, "K = 5 omega_c (default) / its K = 4 value")
  }
  d <- k5[k5$sequence == "middle", ]; d$sequence <- "K = 5 middle"
  conv(d, "r_omega_t_pairs", 1, "K = 5 omega_t (pairs weights) / its K = 4 value", expect_converge = FALSE)
  d <- k5[k5$sequence == "top", ]; d$sequence <- "K = 5 top"
  conv(d, "r_omega_t_category", 1, "K = 5 omega_t (legacy) / its K = 4 value", expect_converge = FALSE)
  out <- do.call(rbind, rows)
  ub <- k3[k3$sequence == "unbalanced middle", ]
  rbind(out, data.frame(sequence = "unbalanced middle", quantity = "omega_c (legacy) / omega vs fa/(1+fa) + fb/(1+fb)",
                        limit = ub$pred_either_2s, ratio_end_of_brief_grid = NA, f_end_of_brief_grid = NA,
                        ratio_smallest_f = ub$r_omega_c_either_2s, f_smallest = ub$f, extrapolated_limit = NA,
                        expected = "within tol", pass = abs(ub$r_omega_c_either_2s - ub$pred_either_2s) < tol))
}
