# imv_core.R -- dichotomous InterModel Vigorish
#
# Conventions: "baseline" is always the
# first probability argument and "enhanced" the second; the IMV is positive when
# the enhanced model predicts better.

#' Binary entropy-type function h(w) = w log w + (1 - w) log(1 - w).
#'
#' Inputs: w in (0, 1). Output: h(w), which is the mean log-likelihood that a
#' coin with success probability w attains when predicting its own flips. On
#' [0.5, 1) it increases strictly from -log(2) toward 0, so it is invertible
#' there. Used by coin_from_loglik (paper Eq. 4).
coin_entropy <- function(w) w * log(w) + (1 - w) * log1p(-w)

#' Coin equivalent of a mean log-likelihood (paper Eq. 4).
#'
#' Inputs: A, the geometric-mean likelihood exp(mean log-likelihood), or
#' log_A directly (preferred, avoids a round trip through exp). Output: the
#' w in [0.5, 1 - 1e-9] with h(w) = log(A). The root is found with uniroot
#' on [0.5, 1 - 1e-9] (where h is strictly monotone, so the root is unique) and
#' then polished with Newton steps, using h'(w) = log(w / (1 - w)). Edge cases
#' are explicit: log(A) <= -log(2) returns 0.5 (the model is no better than a
#' fair coin), log(A) >= h(1 - 1e-9) returns 1 - 1e-9. This replaces the
#' getcoins/nlminb minimisation of |h(w) - log(A)| in imvhelper.R, whose
#' objective is non-smooth at the root and symmetric about 0.5 (defect 4).
coin_from_loglik <- function(A, log_A = log(A)) {
  w_hi <- 1 - 1e-9
  if (is.na(log_A)) return(NA_real_)
  if (log_A <= -log(2)) return(0.5)
  if (log_A >= coin_entropy(w_hi)) return(w_hi)
  f <- function(w) coin_entropy(w) - log_A
  w <- stats::uniroot(f, c(0.5, w_hi), f.lower = -log(2) - log_A,
                      f.upper = coin_entropy(w_hi) - log_A,
                      tol = 1e-15, maxiter = 1000)$root
  for (i in 1:3) {
    g <- log(w / (1 - w))
    if (!is.finite(g) || g <= 0) break
    w_new <- w - f(w) / g
    if (!is.finite(w_new) || w_new <= 0.5 || w_new >= w_hi) break
    w <- w_new
  }
  w
}

#' Mean Bernoulli log-likelihood with probabilities clipped to [eps, 1 - eps].
bernoulli_mean_loglik <- function(y, p, eps = 1e-6) {
  p <- pmin(pmax(p, eps), 1 - eps)
  mean(y * log(p) + (1 - y) * log1p(-p))
}

#' Dichotomous IMV (paper Eqs. 3 to 5).
#'
#' Inputs: y, a 0/1 vector; p0 and p1, predicted probabilities that y = 1
#' under the baseline and enhanced models (scalars are recycled); eps, the
#' clipping bound. Output: (w1 - w0) / w0, where w_m is the coin equivalent
#' (coin_from_loglik) of model m's mean log-likelihood. If y is empty or
#' constant the dichotomisation is degenerate: the function returns NA_real_
#' with attribute degenerate = TRUE and callers give it weight zero. Otherwise
#' the attribute degenerate is FALSE.
imv_bin <- function(y, p0, p1, eps = 1e-6) {
  n <- length(y)
  if (n == 0 || all(y == y[1])) {
    return(structure(NA_real_, degenerate = TRUE))
  }
  p0 <- rep_len(p0, n)
  p1 <- rep_len(p1, n)
  w0 <- coin_from_loglik(log_A = bernoulli_mean_loglik(y, p0, eps))
  w1 <- coin_from_loglik(log_A = bernoulli_mean_loglik(y, p1, eps))
  structure((w1 - w0) / w0, degenerate = FALSE)
}

#' Data-frame wrapper with the signature of the old imv(pr, p1, p2).
#'
#' Inputs: df with a 0/1 column resp; p1 and p2, names of the columns holding
#' the baseline and enhanced probabilities. Output: imv_bin(df$resp, df[[p1]],
#' df[[p2]]). Exists so that the old scripts can be checked against the new
#' root finder by substitution.
imv_bin_df <- function(df, p1, p2, eps = 1e-6) {
  imv_bin(df$resp, df[[p1]], df[[p2]], eps = eps)
}
