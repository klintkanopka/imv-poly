# identity_data.R -- the Phase 0 identity datasets of tests/test_identities.R,
# rebuilt by replaying its random draws in the same order from set.seed(51).
# Used by gates G2 and G3. Requires R/simulators.R.
#
# Output of identity_datasets(): a list of datasets, each list(set, K, x, P0,
# P1, perm, base), in the order the test draws them:
#   "K = 2 identity"   25 datasets, N in {50, 500, 5000}
#   "permutation"      K = 3 and 5, N = 20,000: the base dataset (perm = NULL)
#                      and 20 non-identity relabelings of it (perm = the
#                      relabeling, base = index of the base dataset)
#   "reversal"         K = 3 and 5, N = 20,000 (relabelings built by the caller)
#   "pair symmetry"    K = 5, N = 20,000
#   "old versus new"   198 datasets, K in {3, 5}, N in {500, 2000}
# tests/test_identities.R draws nothing else between these, so the datasets are
# the ones it used (gate G2 checks this against report/tables/identities_old_vs_new.csv).

identity_datasets <- function() {
  out <- list()
  add <- function(...) { out[[length(out) + 1]] <<- list(...); length(out) }
  set.seed(51)
  rand_prob <- function(N, K, conc = 2) {
    G <- matrix(stats::rgamma(N * K, conc), N, K)
    G / rowSums(G)
  }
  for (r in 1:25) {
    N <- sample(c(50, 500, 5000), 1)
    theta <- stats::rnorm(N)
    x <- sim_grm(theta, stats::runif(1, 0.5, 2), stats::rnorm(1))$x
    P0 <- if (r %% 2) rand_prob(N, 2) else matrix(rep(tabulate(x + 1, 2) / N, each = N), N)
    P1 <- 0.5 * prob_grm(theta, 1, 0) + 0.5 * rand_prob(N, 2)
    add(set = "K = 2 identity", K = 2, x = x, P0 = P0, P1 = P1, perm = NULL, base = NA)
  }
  for (K in c(3, 5)) {
    N <- 20000
    theta <- stats::rnorm(N)
    b <- sort(stats::rnorm(K - 1, 0, 1))
    x <- sim_grm(theta, 1.2, b)$x
    P1 <- prob_grm(theta, 1.2, b)
    P0 <- prob_gpcm(theta, 0.7, stats::rnorm(K - 1))
    bi <- add(set = "permutation", K = K, x = x, P0 = P0, P1 = P1, perm = NULL, base = NA)
    for (r in 1:20) {
      perm <- sample(0:(K - 1))
      while (all(perm == 0:(K - 1))) perm <- sample(0:(K - 1))
      inv <- order(perm)
      add(set = "permutation", K = K, x = perm[x + 1], P0 = P0[, inv], P1 = P1[, inv], perm = perm, base = bi)
    }
  }
  for (K in c(3, 5)) {
    N <- 20000; theta <- stats::rnorm(N); b <- sort(stats::rnorm(K - 1))
    x <- sim_grm(theta, 1, b)$x; P1 <- prob_grm(theta, 1, b)
    P0 <- prob_gpcm(theta, 0.5, stats::rnorm(K - 1))
    add(set = "reversal", K = K, x = x, P0 = P0, P1 = P1, perm = NULL, base = NA)
  }
  K <- 5; N <- 20000
  theta <- stats::rnorm(N)
  x <- sim_gpcm(theta, 1, c(-1, 0.3, -0.2, 1))$x
  P1 <- prob_gpcm(theta, 1, c(-1, 0.3, -0.2, 1))
  add(set = "pair symmetry", K = K, x = x, P0 = rand_prob(N, K), P1 = P1, perm = NULL, base = NA)
  for (K in c(3, 5)) {
    for (r in 1:100) {
      N <- sample(c(500, 2000), 1)
      theta <- stats::rnorm(N)
      a <- stats::runif(1, 0.5, 2.5)
      b <- sort(stats::rnorm(K - 1, 0, 1.2))
      x <- sim_grm(theta, a, b)$x
      if (any(tabulate(x + 1, K) == 0)) next
      pctt <- tabulate(x + 1, K) / N
      P1 <- prob_grm(theta, a * stats::runif(1, 0.6, 1.2), b + stats::rnorm(K - 1, 0, 0.2))
      add(set = "old versus new", K = K, x = x, P0 = pctt, P1 = P1, perm = NULL, base = NA)
    }
  }
  out
}
