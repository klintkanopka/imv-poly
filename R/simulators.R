# simulators.R -- response functions, simulators, mirt parameter conversion,
# and maximum likelihood with known theta.
#
# Response functions are written by hand in the IRT (a, b) parameterisation
# used in the paper; mirt::simdata is not used for simulation (see defect 2).

#' Inverse-CDF multinomial sampler, vectorised over rows.
#'
#' Inputs: P, an N x K probability matrix (rows need not be exactly
#' normalised). Output: integer vector of N categories coded 0..K-1, drawn with
#' one uniform per row.
sample_multinomial <- function(P) {
  P <- as.matrix(P)
  K <- ncol(P)
  C <- P %*% (upper.tri(diag(K), diag = TRUE) * 1)
  u <- stats::runif(nrow(P)) * C[, K]
  as.integer(rowSums(C[, -K, drop = FALSE] < u))
}

#' Graded response model category probabilities.
#'
#' Inputs: theta (length N), a (scalar), b (K-1 thresholds; sorted
#' internally, increasing for a > 0 and decreasing for a < 0 so that P(x >= k)
#' decreases in k). Output: N x K matrix with
#' P(x >= k) = logistic(a (theta - b_k)), P(x = k) = P(x >= k) - P(x >= k + 1).
prob_grm <- function(theta, a, b) {
  b <- sort(b, decreasing = a < 0)
  N <- length(theta)
  K <- length(b) + 1
  S <- cbind(1, matrix(stats::plogis(a * outer(theta, b, "-")), N, K - 1), 0)
  pmax(S[, 1:K, drop = FALSE] - S[, 2:(K + 1), drop = FALSE], 0)
}

#' Generalised partial credit model category probabilities.
#'
#' Inputs: theta, a (scalar), b (K-1 step parameters, not necessarily
#' ordered). Output: N x K matrix with psi_0 = 1,
#' psi_k = exp(sum_{v <= k} a (theta - b_v)), P(x = k) = psi_k / sum(psi).
#' Computed on the log scale with the row maximum subtracted.
prob_gpcm <- function(theta, a, b) {
  N <- length(theta)
  K <- length(b) + 1
  Z <- cbind(0, outer(a * theta, 1:(K - 1)) -
                matrix(a * cumsum(b), N, K - 1, byrow = TRUE))
  softmax_rows(Z)
}

#' Nominal response model category probabilities.
#'
#' Inputs: theta; a_k and c_k, slopes and intercepts for categories 1..K-1
#' (category 0 is the reference with a_0 = c_0 = 0). Output: N x K matrix with
#' P(x = k) proportional to exp(a_k theta + c_k).
prob_nrm <- function(theta, a_k, c_k) {
  N <- length(theta)
  Z <- cbind(0, outer(theta, a_k) + matrix(c_k, N, length(c_k), byrow = TRUE))
  softmax_rows(Z)
}

softmax_rows <- function(Z) {
  Z <- Z - do.call(pmax, as.data.frame(Z))
  E <- exp(Z)
  E / rowSums(E)
}

#' Simulate GRM responses. Returns list(P = N x K probabilities, x = 0..K-1).
sim_grm <- function(theta, a, b) {
  P <- prob_grm(theta, a, b)
  list(P = P, x = sample_multinomial(P))
}

#' Simulate GPCM responses. Returns list(P, x).
sim_gpcm <- function(theta, a, b) {
  P <- prob_gpcm(theta, a, b)
  list(P = P, x = sample_multinomial(P))
}

#' Simulate NRM responses. Returns list(P, x).
sim_nrm <- function(theta, a_k, c_k) {
  P <- prob_nrm(theta, a_k, c_k)
  list(P = P, x = sample_multinomial(P))
}

#' Convert (a, b) to mirt's slope-intercept form.
#'
#' Inputs: model, "graded" or "gpcm"; a; b. Output: list(a, d) where for
#' graded d_k = -a b_k (K-1 values, decreasing when b is increasing) and for
#' gpcm d is the K cumulative intercepts d_0 = 0, d_k = -a sum_{v <= k} b_v.
#' mirt's gpcm expects all K values including the leading 0; passing only K-1
#' values (as newsimhelper*.R did) silently produces a K-1 category item.
to_mirt_pars <- function(model = c("graded", "gpcm"), a, b) {
  model <- match.arg(model)
  d <- switch(model,
              graded = -a * sort(b),
              gpcm   = c(0, -a * cumsum(b)))
  list(a = a, d = d)
}

# ---------------------------------------------------------------------------
# Maximum likelihood over item parameters with theta known
# ---------------------------------------------------------------------------
#
# Internal parameterisation (slope-intercept, linear predictors):
#   grm : P(x >= k) = logistic(a theta + d_k), d_1 > ... > d_{K-1},
#         par = (slope?, d_1, log(d_k - d_{k+1}), ...)
#   gpcm: P(x = k) proportional to exp(a k theta + D_k), D_0 = 0,
#         par = (slope?, D_1, ..., D_{K-1})
#   nrm : P(x = k) proportional to exp(a_k theta + c_k), a_0 = c_0 = 0,
#         par = (a_1, ..., a_{K-1}, c_1, ..., c_{K-1})
#   1pl : the gpcm with K = 2 (a 2PL when the slope is estimated)
# "slope?" is absent when fix_a = TRUE (a = 1), log(a) when slope = "positive"
# and a itself when slope = "free". IRT parameters are derived:
# grm b_k = -d_k / a; gpcm b_v = -(D_v - D_{v-1}) / a.

ktfit_unpack <- function(par, model, K, fix_a, slope) {
  if (model == "nrm") {
    return(list(a_k = par[1:(K - 1)], c_k = par[K:(2 * K - 2)]))
  }
  a <- if (fix_a) 1 else if (slope == "positive") exp(par[1]) else par[1]
  q <- if (fix_a) par else par[-1]
  if (model == "grm") {
    d <- q[1] - cumsum(c(0, exp(q[-1])))
    list(a = a, d = d)
  } else {
    list(a = a, D = c(0, q))
  }
}

# log-likelihood (probabilities bounded below at 1e-10) and its gradient
ktfit_loglik <- function(par, x, theta, model, K, fix_a, slope, grad = FALSE) {
  N <- length(x)
  ix <- cbind(seq_len(N), x + 1L)
  pp <- ktfit_unpack(par, model, K, fix_a, slope)
  if (model == "grm") {
    S <- matrix(stats::plogis(outer(pp$a * theta, pp$d, "+")), N, K - 1)
    Sx <- cbind(1, S, 0)
    P <- Sx[, 1:K, drop = FALSE] - Sx[, 2:(K + 1), drop = FALSE]
    px <- P[ix]
    ll <- sum(log(pmax(px, 1e-10)))
    if (!grad) return(ll)
    ok <- px > 1e-10
    inv <- ifelse(ok, 1 / px, 0)
    # dll_i / dS_k: +1/P for k = x_i, -1/P for k = x_i + 1 (S_0, S_K constant)
    G <- matrix(0, N, K + 1)
    G[ix] <- inv
    G[cbind(seq_len(N), x + 2L)] <- G[cbind(seq_len(N), x + 2L)] - inv
    G <- G[, 2:K, drop = FALSE]
    Gs <- G * S * (1 - S)                  # dll_i / d eta_k
    g_d <- colSums(Gs)
    g_a <- sum(Gs * theta)
    # d = d1 - cumsum(c(0, exp(g))): dd_k/dd1 = 1, dd_k/dg_m = -exp(g_m) for k > m
    q <- if (fix_a) par else par[-1]
    g_q <- sum(g_d)
    if (K > 2) {
      tail_sum <- rev(cumsum(rev(g_d)))[-1]        # sum over k > m
      g_q <- c(g_q, -exp(q[-1]) * tail_sum)
    }
  } else {
    if (model == "nrm") {
      Z <- cbind(0, outer(theta, pp$a_k) + matrix(pp$c_k, N, K - 1, byrow = TRUE))
    } else {
      Z <- outer(pp$a * theta, 0:(K - 1)) + matrix(pp$D, N, K, byrow = TRUE)
    }
    P <- softmax_rows(Z)
    px <- P[ix]
    ll <- sum(log(pmax(px, 1e-10)))
    if (!grad) return(ll)
    ok <- px > 1e-10
    R <- -P
    R[ix] <- R[ix] + 1                      # dll_i / dz_ik = I(x_i = k) - P_ik
    R[!ok, ] <- 0
    if (model == "nrm") {
      return(structure(ll, gradient = c(colSums(R[, -1, drop = FALSE] * theta),
                                         colSums(R[, -1, drop = FALSE]))))
    }
    g_a <- sum(R %*% (0:(K - 1)) * theta)
    g_q <- colSums(R[, -1, drop = FALSE])
  }
  g <- if (fix_a) g_q else c(if (slope == "positive") g_a * pp$a else g_a, g_q)
  structure(ll, gradient = g)
}

ktfit_start <- function(x, model, K, fix_a, slope) {
  N <- length(x)
  pk <- (tabulate(x + 1L, K) + 0.5) / (N + 0.5 * K)
  if (model == "nrm") return(c(rep(0, K - 1), log(pk[-1] / pk[1])))
  s0 <- if (fix_a) NULL else if (slope == "positive") 0 else 1
  if (model == "grm") {
    pc <- rev(cumsum(rev(pk)))[-1]          # P(x >= k), k = 1..K-1
    d0 <- 1.2 * stats::qlogis(pc)
    return(c(s0, d0[1], if (K > 2) log(pmax(-diff(d0), 1e-2))))
  }
  c(s0, cumsum(log(pk[-1] / pk[-K])))       # adjacent-category logits
}

#' Fit an item model by maximum likelihood with theta treated as known.
#'
#' Inputs: x, responses coded 0..K-1 (0/1 for "1pl"); theta, the known
#' abilities; model, "grm", "gpcm", "nrm" or "1pl" (with fix_a = FALSE the
#' "1pl" is a 2PL); fix_a, fix the slope at 1 (default) or estimate it (ignored
#' by the nrm, whose slopes are always free); slope, "positive" (constrained
#' a > 0; estimated on the raw scale, see below) or "free" (any sign, so that an item whose categories are
#' reversed is still in the model family); K, the number of categories
#' (required for grm, gpcm and nrm, never inferred). Estimation is optim/BFGS
#' with analytic gradients on the slope-intercept parameterisation described
#' above; GRM intercepts are kept ordered through log gaps; the likelihood
#' bounds probabilities below at 1e-10. Output: object of class "ktfit" with
#' a and b (IRT parameterisation; a_k and c_k for the nrm), loglik,
#' convergence; predict(fit, theta) returns the N x K probability matrix at
#' new theta.
fit_known_theta <- function(x, theta, model = c("grm", "gpcm", "1pl", "nrm"),
                            fix_a = TRUE, K = NULL,
                            slope = c("positive", "free")) {
  model <- match.arg(model)
  slope <- match.arg(slope)
  if (model == "1pl") K <- 2
  if (is.null(K)) stop("K must be passed explicitly for model ", model)
  x <- check_responses(x, K)
  inner <- if (model == "1pl") "gpcm" else model
  if (inner == "nrm") fix_a <- FALSE

  # A positive slope is estimated on the raw scale, not the log scale: the
  # log-likelihood is concave in (a, intercepts) for the divide-by-total
  # models, whereas on the log scale the gradient a * dl/da vanishes as a -> 0
  # and BFGS can stall there after one bad step (seen with the small-slope,
  # extreme-step matched GPCM items of Phase 1-2). The unconstrained maximum
  # is accepted when its slope is positive; otherwise the fit is redone with
  # a bounded below at 1e-6.
  sl <- if (!fix_a && slope == "positive") "free" else slope
  fn <- function(par) -ktfit_loglik(par, x, theta, inner, K, fix_a, sl)
  gr <- function(par) -attr(ktfit_loglik(par, x, theta, inner, K, fix_a, sl, TRUE), "gradient")
  opt <- stats::optim(ktfit_start(x, inner, K, fix_a, sl), fn, gr, method = "BFGS",
                      control = list(maxit = 2000, reltol = 1e-12))
  if (slope == "positive" && !fix_a && inner != "nrm" && opt$par[1] <= 0) {
    p0 <- opt$par; p0[1] <- 0.1
    opt <- stats::optim(p0, fn, gr, method = "L-BFGS-B", lower = c(1e-6, rep(-Inf, length(p0) - 1)),
                        control = list(maxit = 2000, factr = 10))
  }
  pp <- ktfit_unpack(opt$par, inner, K, fix_a, sl)
  out <- list(model = model, inner = inner, K = K, par = opt$par, internal = pp,
              loglik = -opt$value, convergence = opt$convergence,
              n = length(x), fix_a = fix_a, slope = slope)
  if (inner == "grm") {
    out$a <- pp$a; out$b <- -pp$d / pp$a
  } else if (inner == "gpcm") {
    out$a <- pp$a; out$b <- -diff(pp$D) / pp$a
  } else {
    out$a_k <- pp$a_k; out$c_k <- pp$c_k
  }
  structure(out, class = "ktfit")
}

#' Predicted N x K category probabilities from a ktfit at new theta.
predict.ktfit <- function(object, theta, ...) {
  pp <- object$internal
  K <- object$K
  N <- length(theta)
  if (object$inner == "grm") {
    S <- matrix(stats::plogis(outer(pp$a * theta, pp$d, "+")), N, K - 1)
    Sx <- cbind(1, S, 0)
    return(pmax(Sx[, 1:K, drop = FALSE] - Sx[, 2:(K + 1), drop = FALSE], 0))
  }
  if (object$inner == "nrm") return(prob_nrm(theta, pp$a_k, pp$c_k))
  softmax_rows(outer(pp$a * theta, 0:(K - 1)) + matrix(pp$D, N, K, byrow = TRUE))
}
