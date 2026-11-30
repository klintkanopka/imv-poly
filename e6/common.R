# common.R -- study E6 (parameter shift and estimation cost): items, perturbations and the population versions of
# the dichotomous IMV, omega_t and omega_c by Gauss-Hermite quadrature.
#
# Sourced by e6/gates.R, e6/part_a.R and e6/part_c.R with ROOT set. Ability is
# theta ~ N(0, 1) and known. A model is an item list (model, K, a, b) as in
# s1/common.R; a 2PL item is a K = 2 GRM item, whose one threshold task is its
# dichotomous IMV. Population definitions:
#   threshold k: r = sum_{v <= k} p_v; mean log score of r~ is
#     E[r log r~ + (1 - r) log(1 - r~)];
#   pair {k, k'}: r = p_k / (p_k + p_k'), s = p_k + p_k'; mean log score
#     E[s (r log r~ + (1 - r) log(1 - r~))] / E[s];
#   coin w from Eq. (4), w = 1/2 when the score is below -log 2 (the package's
#   rule); predictions clipped to [sigma, 1 - sigma], sigma = 1e-4 (package default);
#   weights pi_k pi_k' (pair), F_k (1 - F_k)(pi_k + pi_{k+1}) (threshold), pi the
#   marginal category proportions under the true model, F their cumulative sums.

for (f in c("imv_core.R", "imv_poly.R", "simulators.R")) source(file.path(ROOT, "R", f))   # fit_known_theta needs imv_poly.R
source(file.path(ROOT, "R", "imv_pkg.R"))
E0_MATCHES <- readRDS(file.path(ROOT, "report_v3", "inputs", "e0_matches.rds"))
SIGMA <- 1e-4
E6_TABLES <- file.path(ROOT, "report_v3", "tables")

# ---- items ---------------------------------------------------------------------------
item_2pl <- function(a, b) list(family = "2PL", model = "grm", K = 2, a = a, b = b, c = b, id = sprintf("2PL a=%g b=%g", a, b))
item_grm <- function(K, c) list(family = "GRM", model = "grm", K = K, a = 1, b = c + seq(-1, 1, length.out = K - 1), c = c,
                                id = sprintf("GRM K=%d c=%g", K, c))
item_gpcm <- function(K, c) {
  m <- E0_MATCHES[[sprintf("K%d_c%.2f", K, c)]]
  list(family = "GPCM", model = "gpcm", K = K, a = m$a, b = m$b, c = c, id = sprintf("GPCM K=%d c=%g", K, c))
}
e6_items <- function() {
  it <- c(lapply(seq_len(8), function(i) item_2pl(c(0.5, 1, 1.5, 2)[(i - 1) %% 4 + 1], c(0, 1)[(i - 1) %/% 4 + 1])),
          do.call(c, lapply(c(3, 5, 7), function(K) do.call(c, lapply(c(0, 1.5), function(cc) list(item_grm(K, cc), item_gpcm(K, cc)))))))
  stopifnot(length(it) == 20, all(vapply(it, function(x) !is.null(x$family), TRUE)))
  it
}
item_prob <- function(it, theta) if (it$model == "grm") prob_grm(theta, it$a, it$b) else prob_gpcm(theta, it$a, it$b)

# ---- perturbations (Part A) ----------------------------------------------------------
perturb <- function(it, type, delta) {
  switch(type,
    common = { it$b <- it$b + delta },
    single = { j <- which.min(abs(it$b)); it$b[j] <- it$b[j] + delta },   # which.min takes the lower index on a tie
    slope = { it$a <- it$a * exp(delta) })
  it
}

# ---- quadrature -------------------------------------------------------------------------------
#' Gauss-Hermite nodes and weights for N(0, 1) (Golub-Welsch on the probabilists' Hermite recurrence).
gh_normal <- function(n = 101) {
  J <- matrix(0, n, n); J[cbind(1:(n - 1), 2:n)] <- sqrt(1:(n - 1)); J <- J + t(J)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}
GH <- gh_normal(101)

# ---- coin and population IMVs -------------------------------------------------------------
#' Coin weight w in [1/2, 1) with w log w + (1 - w) log(1 - w) = L (Eq. 4); 1/2 when L <= -log 2.
coin <- function(L) vapply(L, function(l) {
  if (l <= -log(2)) return(0.5)
  if (l >= -1e-15) return(1)
  stats::uniroot(function(w) w * log(w) + (1 - w) * log(1 - w) - l, c(0.5, 1 - 1e-15), tol = 1e-14)$root
}, 0)
clip <- function(p) pmin(pmax(p, SIGMA), 1 - SIGMA)
score <- function(r, rt, s = 1) { rt <- clip(rt); sum(GH$w * s * (r * log(rt) + (1 - r) * log(1 - rt))) / sum(GH$w * s) }

#' Components and indices of `enh` over `base` when responses follow `truth`
#' (by default the enhanced model). base may be "prevalence" (the true marginal
#' proportions as a constant prediction). Output: list(components = data.frame
#' (type, k, kp, weight, L1, L0, w1, w0, imv, dbar, approx), omega_t, omega_c,
#' approx_t, approx_c); for K = 2, omega_t = omega_c = the dichotomous IMV.
pop_imv <- function(enh, base, truth = enh) {
  K <- truth$K
  P <- item_prob(truth, GH$x); P1 <- item_prob(enh, GH$x)
  pi <- colSums(GH$w * P); F <- cumsum(pi)
  P0 <- if (identical(base, "prevalence")) matrix(pi, length(GH$x), K, byrow = TRUE) else item_prob(base, GH$x)
  comp <- function(type, k, kp, r, r1, r0, s, weight) {
    L1 <- score(r, r1, s); L0 <- score(r, r0, s); Lt <- score(r, r, s)
    w1 <- coin(L1); w0 <- coin(L0)
    data.frame(type = type, k = k, kp = kp, weight = weight, L1 = L1, L0 = L0, w1 = w1, w0 = w0, imv = (w1 - w0) / w0,
               dbar = L1 - L0, approx = (L1 - L0) / (w1 * stats::qlogis(w1)))
  }
  thr <- do.call(rbind, lapply(0:(K - 2), function(k) {
    cs <- function(M) rowSums(M[, 1:(k + 1), drop = FALSE])
    comp("threshold", k, NA, cs(P), cs(P1), cs(P0), 1, F[k + 1] * (1 - F[k + 1]) * (pi[k + 1] + pi[k + 2]))
  }))
  prs <- do.call(rbind, lapply(utils::combn(0:(K - 1), 2, simplify = FALSE), function(kk) {
    cr <- function(M) M[, kk[1] + 1] / (M[, kk[1] + 1] + M[, kk[2] + 1])
    comp("pair", kk[1], kk[2], cr(P), cr(P1), cr(P0), P[, kk[1] + 1] + P[, kk[2] + 1], pi[kk[1] + 1] * pi[kk[2] + 1])
  }))
  wm <- function(d, v) sum(d$weight * d[[v]]) / sum(d$weight)
  list(components = rbind(thr, prs), omega_t = wm(thr, "imv"), omega_c = wm(prs, "imv"),
       approx_t = wm(thr, "approx"), approx_c = wm(prs, "approx"))
}

e6_settings <- function() data.frame(imv_version = IMV_VERSION, imv_sha = IMV_SHA, gh_nodes = length(GH$x), sigma = SIGMA)
write_e6 <- function(d, name) {
  f <- file.path(E6_TABLES, name); tmp <- paste0(f, ".tmp")
  utils::write.csv(cbind(d, e6_settings()), tmp, row.names = FALSE); file.rename(tmp, f)
  message("wrote report_v3/tables/", name, " (", nrow(d), " rows)")
}
