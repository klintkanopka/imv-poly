# information.R -- item information, Gauss-Hermite integration under
# theta ~ N(0, 1), and GRM <-> GPCM matching (Phase 1-2 brief, E0).
#
# Requires simulators.R.

#' Gauss-Hermite rule for the standard normal.
#'
#' Inputs: n, the number of nodes (61 in the brief). Output: list(x, w) with
#' sum(w * f(x)) approximating E f(theta), theta ~ N(0, 1). Computed by the
#' Golub-Welsch eigenvalue method for the probabilists' Hermite polynomials.
gauss_hermite_normal <- function(n = 61) {
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1))
  J[cbind(1:(n - 1), 2:n)] <- off
  J[cbind(2:n, 1:(n - 1))] <- off
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = e$vectors[1, o]^2)
}
GH61 <- gauss_hermite_normal(61)

#' Category probabilities and their theta-derivatives.
#'
#' Inputs: theta; model, "grm", "gpcm" or "nrm"; pars, list(a, b) for grm and
#' gpcm (IRT parameterisation as in prob_grm / prob_gpcm) or list(a_k, c_k)
#' for nrm (categories 1..K-1). Output: list(P, dP), both N x K.
prob_deriv <- function(theta, model, pars) {
  if (model == "grm") {
    a <- pars$a
    b <- sort(pars$b, decreasing = a < 0)
    K <- length(b) + 1
    S <- stats::plogis(a * outer(theta, b, "-"))
    S <- matrix(S, length(theta), K - 1)
    dS <- a * S * (1 - S)
    Sx <- cbind(1, S, 0); dSx <- cbind(0, dS, 0)
    P <- pmax(Sx[, 1:K, drop = FALSE] - Sx[, 2:(K + 1), drop = FALSE], 0)
    dP <- dSx[, 1:K, drop = FALSE] - dSx[, 2:(K + 1), drop = FALSE]
    return(list(P = P, dP = dP))
  }
  if (model == "gpcm") {
    K <- length(pars$b) + 1
    P <- prob_gpcm(theta, pars$a, pars$b)
    slope <- pars$a * (0:(K - 1))
  } else if (model == "nrm") {
    P <- prob_nrm(theta, pars$a_k, pars$c_k)
    slope <- c(0, pars$a_k)
  } else stop("unknown model ", model)
  m <- as.vector(P %*% slope)
  list(P = P, dP = P * outer(-m, slope, "+"))
}

#' Item information I(theta) = sum_k (dP_k/dtheta)^2 / P_k.
#'
#' Inputs: P and dP (N x K), e.g. from prob_deriv or from collapse_prob applied
#' to both (merging categories sums probabilities and derivatives). Output:
#' length-N vector; categories with P = 0 contribute 0.
item_info_from <- function(P, dP) {
  r <- ifelse(P > 0, dP^2 / P, 0)
  rowSums(r)
}

item_info <- function(theta, model, pars) {
  pd <- prob_deriv(theta, model, pars)
  item_info_from(pd$P, pd$dP)
}

#' Expected information and marginal category frequencies under N(0, 1).
#'
#' Output: list(info = integral of I(theta) phi(theta), freq = length-K
#' marginal category probabilities), both from the 61-point rule.
item_moments <- function(model, pars, gh = GH61) {
  pd <- prob_deriv(gh$x, model, pars)
  list(info = sum(gh$w * item_info_from(pd$P, pd$dP)),
       freq = colSums(gh$w * pd$P))
}

# Solve the square system f(z) = 0: optim (BFGS on the sum of squares) then
# Newton polishing with a forward-difference Jacobian and step halving.
solve_square <- function(f, z0, tol = 1e-12) {
  ss <- function(z) sum(f(z)^2)
  z <- stats::optim(z0, ss, method = "BFGS",
                    control = list(maxit = 2000, reltol = 1e-16))$par
  for (it in 1:100) {
    r <- f(z)
    if (max(abs(r)) < tol) break
    h <- 1e-7 * pmax(1, abs(z))
    J <- sapply(seq_along(z), function(j) {
      zz <- z; zz[j] <- zz[j] + h[j]; (f(zz) - r) / h[j]
    })
    step <- tryCatch(solve(J, r), error = function(e) NULL)
    if (is.null(step)) break
    lam <- 1
    while (lam > 1e-6) {
      zn <- z - lam * step
      if (all(is.finite(f(zn))) && sum(f(zn)^2) < sum(r^2)) break
      lam <- lam / 2
    }
    if (lam <= 1e-6) break
    z <- zn
  }
  z
}

#' Location parameters of a GRM or GPCM item with slope a that reproduce
#' target marginal category frequencies under N(0, 1) (K - 1 equations in the
#' K - 1 locations).
#'
#' GRM: each cumulative frequency P(x >= k) = E logistic(a theta + d_k)
#' depends on d_k alone and is monotone in it, so every intercept is a 1-D
#' root (uniroot). GPCM: intercepts from divide_by_total_intercepts with
#' slopes a * k. Both return the IRT locations b. (b0 is accepted for
#' backward compatibility and ignored.)
match_freq_locations <- function(model, a, target_freq, b0 = NULL, gh = GH61) {
  K <- length(target_freq)
  if (model == "grm") {
    cum <- rev(cumsum(rev(target_freq)))[-1]            # P(x >= k), k = 1..K-1
    d <- vapply(cum, function(t) {
      stats::uniroot(function(dd) sum(gh$w * stats::plogis(a * gh$x + dd)) - t,
                     c(-60, 60), tol = 1e-14)$root
    }, 0)
    return(-d / a)
  }
  D <- divide_by_total_intercepts(a * (0:(K - 1)), target_freq, gh)
  -diff(c(0, D)) / a
}

#' Intercepts of a divide-by-total item (P(x = k) proportional to
#' exp(s_k theta + D_k), s_0 = D_0 = 0) that reproduce target marginal
#' frequencies under N(0, 1).
#'
#' Inputs: slopes, the K category slopes s_0..s_{K-1} (s_0 = 0; GPCM: a * k;
#' NRM: a_k); target_freq (length K). Output: D_1..D_{K-1}. The frequencies
#' are the gradient of the convex function E logsumexp(s theta + D), so
#' Newton's method on Phi(D) = E logsumexp - sum_k t_k D_k with backtracking
#' converges globally.
divide_by_total_intercepts <- function(slopes, target_freq, gh = GH61) {
  K <- length(target_freq)
  tk <- target_freq[-1]
  Zs <- outer(gh$x, slopes)
  Zof <- function(D) Zs + matrix(c(0, D), length(gh$x), K, byrow = TRUE)
  Phi <- function(D) {
    Z <- Zof(D)
    m <- do.call(pmax, as.data.frame(Z))
    sum(gh$w * (m + log(rowSums(exp(Z - m))))) - sum(tk * D)
  }
  D <- log(target_freq[-1] / target_freq[1])             # start: zero-slope solution
  for (it in 1:200) {
    P <- softmax_rows(Zof(D))
    Pw <- P[, -1, drop = FALSE] * gh$w
    g <- colSums(Pw) - tk
    if (max(abs(g)) < 1e-14) break
    H <- diag(colSums(Pw), K - 1) - crossprod(P[, -1, drop = FALSE], Pw)
    step <- solve(H, g)
    lam <- 1; f0 <- Phi(D)
    while (Phi(D - lam * step) > f0 - 1e-4 * lam * sum(g * step) && lam > 1e-10) lam <- lam / 2
    D <- D - lam * step
  }
  D
}

# Match an item of type `model` to target frequencies and information.
# For each slope the locations are solved from the frequencies
# (match_freq_locations); the slope is the root of the information gap,
# bracketed by stepping outward from a_start on the log scale and refined by
# uniroot. With check_unique = TRUE, n_sign_changes counts sign changes of the
# gap on a 30-point grid of slopes in [0.05, 8], as a check that the solution
# is unique (used by E0; off by default because it dominates the run time).
match_item <- function(model, tgt, tol_freq, tol_info, a_start = 1, check_unique = FALSE) {
  gap <- function(la) {
    a <- exp(la)
    item_moments(model, list(a = a, b = match_freq_locations(model, a, tgt$freq)))$info / tgt$info - 1
  }
  n_sc <- NA_integer_
  if (check_unique) {
    grid <- seq(log(0.05), log(8), length.out = 30)
    gg <- vapply(grid, function(l) tryCatch(gap(l), error = function(e) NA_real_), 0)
    n_sc <- sum(diff(sign(gg[!is.na(gg)])) != 0)
  }
  la <- log(a_start); g0 <- gap(la); step <- if (g0 > 0) -0.25 else 0.25
  lo <- la; hi <- NA
  for (i in 1:80) {
    la2 <- lo + step
    if (la2 < log(0.005) || la2 > log(100)) break
    g2 <- gap(la2)
    if (sign(g2) != sign(g0)) { hi <- la2; break }
    lo <- la2; g0 <- g2
  }
  if (is.na(hi)) {
    # both constraints cannot be met: fall back to matching information only,
    # keeping the locations of the original item
    out <- list(a = match_info_slope(model, tgt$b, tgt$info), b = tgt$b, n_sign_changes = n_sc)
    return(finish_match(out, model, tgt, "info only (joint match failed)"))
  }
  root <- stats::uniroot(gap, sort(c(lo, hi)), tol = 1e-13)$root
  out <- list(a = exp(root), b = match_freq_locations(model, exp(root), tgt$freq), n_sign_changes = n_sc)
  status <- "matched"
  m <- item_moments(model, out)
  if (max(abs(m$freq - tgt$freq)) > tol_freq || abs(m$info / tgt$info - 1) > tol_info) {
    out$a <- match_info_slope(model, out$b, tgt$info)
    status <- "info only (frequency tolerance not met)"
  }
  finish_match(out, model, tgt, status)
}

#' GPCM item matched to a GRM item (E0).
#'
#' Inputs: a_grm, b_grm (GRM item, K = length(b_grm) + 1). Output: list(a, b)
#' of the GPCM item whose marginal category frequencies under N(0, 1) match
#' the GRM's (K - 1 constraints) and whose expected information matches (one
#' constraint), over the K free GPCM parameters, with diagnostics freq,
#' info, freq_maxdiff, info_reldiff and status ("matched", or "info only ..."
#' when both constraints cannot be met within 1e-6, in which case only the
#' information is matched). The K-equation system is solved as nested root
#' searches: steps from frequencies given the slope (optim + Newton), slope
#' from information (uniroot).
match_gpcm_to_grm <- function(a_grm, b_grm, tol_freq = 1e-6, tol_info = 1e-6, check_unique = FALSE) {
  tgt <- item_moments("grm", list(a = a_grm, b = b_grm))
  tgt$b <- b_grm
  match_item("gpcm", tgt, tol_freq, tol_info, a_start = a_grm, check_unique = check_unique)
}

#' GRM item matched to a GPCM item (reverse of match_gpcm_to_grm).
match_grm_to_gpcm <- function(a_gpcm, b_gpcm, tol_freq = 1e-6, tol_info = 1e-6, check_unique = FALSE) {
  tgt <- item_moments("gpcm", list(a = a_gpcm, b = b_gpcm))
  tgt$b <- sort(b_gpcm)
  match_item("grm", tgt, tol_freq, tol_info, a_start = a_gpcm, check_unique = check_unique)
}

finish_match <- function(out, model, tgt, status) {
  m <- item_moments(model, out)
  out$freq <- m$freq
  out$info <- m$info
  out$freq_maxdiff <- max(abs(m$freq - tgt$freq))
  out$info_reldiff <- abs(m$info / tgt$info - 1)
  out$status <- status
  out
}

#' Slope that gives a GRM or GPCM item a target expected information, with
#' the location parameters b held fixed (used by E5 and as the E0 fallback).
match_info_slope <- function(model, b, target_info, lower = 0.02, upper = 20) {
  g <- function(la) item_moments(model, list(a = exp(la), b = b))$info - target_info
  exp(stats::uniroot(g, log(c(lower, upper)), tol = 1e-12)$root)
}
