# imv_poly.R -- polytomous IMVs (omega_c, omega_t, omega_m) and helpers
#
# Requires imv_core.R. Categories are integers 0..K-1, K is always passed
# explicitly, probability matrices are N x K with columns in category order.

#' Coerce a probability argument to an N x K matrix.
#'
#' Inputs: P, either an N x K matrix or a length-K vector (e.g. a CTT category
#' prevalence, recycled over rows); N; K. Output: the N x K matrix. Errors if
#' the dimensions do not match K; K is never inferred.
as_prob_matrix <- function(P, N, K) {
  if (is.null(dim(P))) {
    if (length(P) != K) stop("probability vector must have length K = ", K)
    return(matrix(P, N, K, byrow = TRUE))
  }
  P <- as.matrix(P)
  if (nrow(P) != N || ncol(P) != K) {
    stop(sprintf("probability matrix is %d x %d, expected %d x %d",
                 nrow(P), ncol(P), N, K))
  }
  P
}

check_responses <- function(x, K) {
  if (missing(K) || is.null(K)) stop("K must be passed explicitly")
  if (any(is.na(x))) stop("x contains NA")
  if (any(x != round(x)) || any(x < 0) || any(x > K - 1)) {
    stop("x must be integers coded 0..K-1 with K = ", K)
  }
  as.integer(x)
}

#' Category-discrimination IMV omega_c (paper Eqs. 10 to 12).
#'
#' Inputs: x, responses coded 0..K-1; P0 and P1, N x K baseline and enhanced
#' category probabilities (or length-K vectors); K; weights, one of "pairs"
#' (N_k * N_k', default), "either" (N_k + N_k', the draft's Eq. 11 scheme) or
#' "min" (min(N_k, N_k')). For every unordered pair k < k' the rows with x in
#' {k, k'} are dichotomised as r = I(x == k) and scored with imv_bin against
#' the conditional probabilities P[, k] / (P[, k] + P[, k']). Output: the
#' single-stage weighted mean sum(w * omega) / sum(w) over unordered pairs, with
#' attributes pairs (data frame of pair-level IMVs, weights and degeneracy),
#' two_stage (the draft's aggregation: per-category weighted means over k' != k,
#' Eq. 11, then an N_k-weighted mean over categories, Eq. 12, using the same
#' pair weights) and weights. Departures from the draft: pairs are unordered
#' (omega_kk' = omega_k'k, so ordered pairs double count), the default weights
#' are N_k * N_k', and a degenerate pair (a category with no responses) gets
#' weight zero under every scheme, including "either", rather than entering the
#' average.
omega_c <- function(x, P0, P1, K, weights = c("pairs", "either", "min"),
                    eps = 1e-6) {
  weights <- match.arg(weights)
  x <- check_responses(x, K)
  N <- length(x)
  P0 <- as_prob_matrix(P0, N, K)
  P1 <- as_prob_matrix(P1, N, K)
  Nk <- as.numeric(tabulate(x + 1L, nbins = K))

  pr <- utils::combn(K, 2) - 1L
  n_pairs <- ncol(pr)
  om <- w <- numeric(n_pairs)
  degen <- logical(n_pairs)
  for (j in seq_len(n_pairs)) {
    k <- pr[1, j]
    kp <- pr[2, j]
    idx <- x == k | x == kp
    r <- as.numeric(x[idx] == k)
    q0 <- P0[idx, k + 1] / (P0[idx, k + 1] + P0[idx, kp + 1])
    q1 <- P1[idx, k + 1] / (P1[idx, k + 1] + P1[idx, kp + 1])
    # categories with zero probability under a model give 0/0; treat as 1/2
    q0[!is.finite(q0)] <- 0.5
    q1[!is.finite(q1)] <- 0.5
    o <- imv_bin(r, q0, q1, eps = eps)
    degen[j] <- isTRUE(attr(o, "degenerate"))
    om[j] <- as.numeric(o)
    w[j] <- switch(weights,
                   pairs  = Nk[k + 1] * Nk[kp + 1],
                   either = Nk[k + 1] + Nk[kp + 1],
                   min    = min(Nk[k + 1], Nk[kp + 1]))
  }
  w[degen] <- 0
  pairs <- data.frame(k = pr[1, ], kp = pr[2, ], omega = om, weight = w,
                      degenerate = degen)

  out <- weighted_mean_nz(om, w)

  # two-stage aggregate (draft Eqs. 11 and 12) with the same pair weights
  om_k <- rep(NA_real_, K)
  for (k in 0:(K - 1)) {
    sel <- pairs$k == k | pairs$kp == k
    om_k[k + 1] <- weighted_mean_nz(om[sel], w[sel])
  }
  two_stage <- weighted_mean_nz(om_k, ifelse(is.na(om_k), 0, Nk))

  structure(out, pairs = pairs, category_omega = om_k, two_stage = two_stage,
            weights = weights, Nk = Nk)
}

#' Weighted mean ignoring zero-weight (possibly NA) components.
#'
#' Returns NA_real_ when every weight is zero, so a fully degenerate item
#' never yields NaN.
weighted_mean_nz <- function(v, w) {
  keep <- w > 0
  if (!any(keep)) return(NA_real_)
  sum(w[keep] * v[keep]) / sum(w[keep])
}

#' Default omega_t weighting: IMV_OMEGA_T, or "varadj" when unset.
omega_t_default_weights <- function() {
  w <- Sys.getenv("IMV_OMEGA_T", "varadj")
  if (!w %in% c("varadj", "pairs", "category")) stop("IMV_OMEGA_T must be varadj, pairs or category (got '", w, "')")
  w
}

#' Threshold weights for omega_t.
#'
#' Inputs: Nk, the category counts (length K); weights, "varadj" (default),
#' "pairs" or "category". Output: the weights of the K - 1 cuts k = 0..K-2,
#' with n_lo = N(x <= k):
#'   varadj    n_lo * (N - n_lo) * (N_k + N_{k+1}) / N: the number of pairs the
#'             cut separates, times the share of the two categories bordering
#'             it. When a category empties, its tail cut (bottom or top) gets
#'             weight zero and the two cuts that merge (middle) share one cut's
#'             weight, so omega_t is continuous under collapse from every
#'             direction.
#'   pairs     n_lo * (N - n_lo): continuous for a tail category, but a
#'             vanishing middle category leaves two cuts at the same split,
#'             each with full weight, so that split is counted twice.
#'   category  N_k (the draft's Eq. 14): discontinuous when the top category
#'             empties.
#' Degenerate cuts are given weight zero by omega_t, not here.
omega_t_weights <- function(Nk, weights = c("varadj", "pairs", "category")) {
  weights <- match.arg(weights)
  K <- length(Nk); N <- sum(Nk)
  n_lo <- cumsum(Nk)[seq_len(K - 1)]
  switch(weights,
         varadj   = n_lo * (N - n_lo) * (Nk[-K] + Nk[-1]) / N,
         pairs    = n_lo * (N - n_lo),
         category = Nk[-K])
}

#' Varadj weights for threshold components stored under the pairs weight.
#'
#' Inputs: threshold rows of one or more items, as vectors: prev, N(x <= k) / N
#' (polytomous_imv's indicator_prev); k; weight, the pairs weight
#' N(x <= k) * N(x > k); group, an item identifier. Every item must have all
#' K - 1 of its thresholds. Output: the varadj weights in the input order. The
#' varadj weight is the pairs weight times (N_k + N_{k+1}) / N, and that share
#' is prev[k + 1] - prev[k - 1] (with 0 below the first cut and 1 above the
#' last), so stored results can be reweighted without the raw responses.
varadj_from_pairs_weights <- function(prev, k, weight, group) {
  o <- order(group, k)
  g <- group[o]; p <- prev[o]
  below <- c(NA, p[-length(p)]); below[!duplicated(g)] <- 0
  above <- c(p[-1], NA); above[!duplicated(g, fromLast = TRUE)] <- 1
  out <- numeric(length(prev))
  out[o] <- weight[o] * (above - below)
  out
}

#' Threshold IMV omega_t (paper Eqs. 13 and 14).
#'
#' Inputs: x coded 0..K-1; P0, P1 as in omega_c; K; weights, "varadj"
#' (default), "pairs" or "category" (see omega_t_weights). For each threshold
#' k in 0..K-2 the responses are dichotomised as
#' r = I(x <= k) and scored with imv_bin against the cumulative probabilities
#' rowSums(P[, 1:(k + 1)]). Output: the weighted mean over thresholds, with
#' attribute thresholds (data frame of threshold-level IMVs, weights and
#' degeneracy). Departures from the draft: the trivial top threshold (k = K-1,
#' where r is identically 1) is omitted, the default weights are varadj, and
#' degenerate thresholds get weight zero. When weights is not given, the
#' environment variable IMV_OMEGA_T (unset: "varadj") sets it, so a whole
#' phase can be rerun under another weighting.
omega_t <- function(x, P0, P1, K, weights = c("varadj", "pairs", "category"),
                    eps = 1e-6) {
  weights <- if (missing(weights)) omega_t_default_weights() else match.arg(weights)
  x <- check_responses(x, K)
  N <- length(x)
  P0 <- as_prob_matrix(P0, N, K)
  P1 <- as_prob_matrix(P1, N, K)
  Nk <- as.numeric(tabulate(x + 1L, nbins = K))
  U <- upper.tri(diag(K), diag = TRUE) * 1
  C0 <- P0 %*% U
  C1 <- P1 %*% U

  om <- numeric(K - 1)
  degen <- logical(K - 1)
  for (k in 0:(K - 2)) {
    r <- as.numeric(x <= k)
    o <- imv_bin(r, C0[, k + 1], C1[, k + 1], eps = eps)
    degen[k + 1] <- isTRUE(attr(o, "degenerate"))
    om[k + 1] <- as.numeric(o)
  }
  w <- omega_t_weights(Nk, weights)
  w[degen] <- 0
  thr <- data.frame(k = 0:(K - 2), omega = om, weight = w, degenerate = degen)
  structure(weighted_mean_nz(om, w), thresholds = thr, weights = weights,
            Nk = Nk)
}

#' Direct multinomial IMV omega_m (benchmark; no decomposition, no weights).
#'
#' Inputs: x coded 0..K-1; P0, P1 as in omega_c; K; eps. Output: (w1 - w0)/w0
#' where w_m = coin_from_loglik of the mean multinomial log-likelihood
#' mean(log P_m[i, x_i + 1]), probabilities clipped below at eps. Note that the
#' coin mapping is defined on the binary scale: any model whose mean
#' log-likelihood is below -log(2) (always the case for a near-uniform baseline
#' with K >= 3) maps to w = 0.5. Attribute saturated reports, for each model,
#' whether it hit that floor.
omega_m <- function(x, P0, P1, K, eps = 1e-6) {
  x <- check_responses(x, K)
  N <- length(x)
  P0 <- as_prob_matrix(P0, N, K)
  P1 <- as_prob_matrix(P1, N, K)
  ix <- cbind(seq_len(N), x + 1L)
  ll0 <- mean(log(pmax(P0[ix], eps)))
  ll1 <- mean(log(pmax(P1[ix], eps)))
  w0 <- coin_from_loglik(log_A = ll0)
  w1 <- coin_from_loglik(log_A = ll1)
  structure((w1 - w0) / w0, loglik = c(ll0, ll1),
            saturated = c(baseline = ll0 <= -log(2), enhanced = ll1 <= -log(2)))
}

#' Dichotomise at a cut: returns I(x >= cut) as 0/1 integers.
dichotomize <- function(x, cut) as.integer(x >= cut)

#' Relabel categories.
#'
#' Inputs: x, integer responses; map, a vector such that category k becomes
#' map[k + 1] (a named vector keyed by the old labels is also accepted).
#' Output: the relabelled integer vector. Used to merge categories, e.g.
#' collapse_categories(x, c(0, 1, 1)) merges categories 1 and 2 of a K = 3 item.
collapse_categories <- function(x, map) {
  if (!is.null(names(map))) return(as.integer(map[as.character(x)]))
  as.integer(map[x + 1])
}

#' Collapse a probability matrix consistently with collapse_categories.
#'
#' Inputs: P (N x K), map as in collapse_categories with values 0..K'-1.
#' Output: the N x K' matrix whose column j sums the columns of P mapped to j.
collapse_prob <- function(P, map) {
  Kn <- max(map) + 1
  sapply(0:(Kn - 1), function(j) rowSums(P[, map == j, drop = FALSE]))
}

#' Recode arbitrary response codes to 0..K-1 by rank.
#'
#' Inputs: x, a numeric (or character) response vector without NA; levels,
#' optionally the full sorted set of observed codes (so test-set data can be
#' recoded with the training lookup). Output: list(x = integer codes 0..K-1,
#' lookup = data.frame(code, original), K).
recode_categories <- function(x, levels = sort(unique(x))) {
  x_new <- match(x, levels) - 1L
  if (any(is.na(x_new))) stop("x contains codes not in levels")
  list(x = x_new,
       lookup = data.frame(code = seq_along(levels) - 1L, original = levels),
       K = length(levels))
}

#' All polytomous IMVs and their components in one call (Phase 1-2).
#'
#' Inputs: x coded 0..K-1; P0, P1 baseline and enhanced probabilities (N x K
#' matrices or length-K vectors); K. omega_c uses "pairs" weights, omega_t the
#' default weighting (omega_t_default_weights()). Output: list with
#' omega_c1 (single-stage omega_c), omega_c2 (two-stage, draft Eqs. 11-12),
#' omega_t (default weighting), omega_t_varadj, omega_t_pairs and
#' omega_t_code (the same cut IMVs under each named weighting; omega_t_code is
#' the draft's category counts), and components, a data frame with one row per pair and per
#' threshold: component_type ("pair" or "threshold"), k, kp (NA for
#' thresholds), indicator_prev (P(indicator = 1) in x: N_k / (N_k + N_k') for
#' the pair indicator I(x == k), N(x <= k) / N for the threshold indicator
#' I(x <= k)), weight, imv, and K.
polytomous_imv <- function(x, P0, P1, K) {
  oc <- omega_c(x, P0, P1, K, weights = "pairs")
  ot <- omega_t(x, P0, P1, K)
  Nk <- attr(oc, "Nk")
  pr <- attr(oc, "pairs")
  th <- attr(ot, "thresholds")
  comp <- rbind(
    data.frame(component_type = "pair", k = pr$k, kp = pr$kp,
               indicator_prev = Nk[pr$k + 1] / (Nk[pr$k + 1] + Nk[pr$kp + 1]),
               weight = pr$weight, imv = pr$omega),
    data.frame(component_type = "threshold", k = th$k, kp = NA_integer_,
               indicator_prev = cumsum(Nk)[th$k + 1] / sum(Nk),
               weight = th$weight, imv = th$omega))
  comp$K <- K
  # the same cut IMVs under each named weighting (no extra binary IMVs)
  ok <- !th$degenerate
  wm <- function(w) weighted_mean_nz(th$omega[ok], omega_t_weights(Nk, w)[ok])
  list(omega_c1 = as.numeric(oc), omega_c2 = attr(oc, "two_stage"),
       omega_t = as.numeric(ot), components = comp,
       omega_t_varadj = wm("varadj"), omega_t_pairs = wm("pairs"), omega_t_code = wm("category"))
}
