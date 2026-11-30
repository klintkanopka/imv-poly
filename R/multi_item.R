# multi_item.R -- multi-item simulation engine for Phase 3:
# test generation, mirt fitting, the parallel-draw
# out-of-sample design, information criteria, and the Part A and Part B
# replication functions.
#
# Requires imv_core.R, imv_poly.R, simulators.R, information.R (and
# irw_pipeline.R for the four-fold comparison). Categories 0..K-1, K explicit.

# ---------------------------------------------------------------------------
# items and responses
# ---------------------------------------------------------------------------

#' Draw a GRM test as in the Phase 3 design.
#'
#' Inputs: J items, K categories, mu (centre of the threshold-centre
#' distribution; 0 symmetric, 1.5 skewed). Item j: a_j ~ U(0.8, 1.6); thresholds
#' c_j + seq(-1, 1, length = K - 1) with c_j ~ N(mu, 0.5^2), plus N(0, 0.1^2)
#' jitter on each threshold, re-sorted. Output: list of items
#' list(model = "grm", K, a, b).
draw_grm_test <- function(J, K, mu, a_range = c(0.8, 1.6), span = 2, c_sd = 0.5, jitter_sd = 0.1) {
  lapply(seq_len(J), function(j) {
    a <- stats::runif(1, a_range[1], a_range[2])
    cj <- stats::rnorm(1, mu, c_sd)
    list(model = "grm", K = K, a = a,
         b = sort(cj + seq(-span / 2, span / 2, length.out = K - 1) + stats::rnorm(K - 1, 0, jitter_sd)))
  })
}

#' Matched GPCM version of each GRM item (match_gpcm_to_grm), keeping the
#' match status.
to_gpcm_test <- function(items) {
  lapply(items, function(it) {
    m <- match_gpcm_to_grm(it$a, it$b)
    list(model = "gpcm", K = it$K, a = m$a, b = m$b, match_status = m$status,
         match_freq_maxdiff = m$freq_maxdiff, match_info_reldiff = m$info_reldiff)
  })
}

#' Category probabilities of an item (grm, gpcm, or nrm with a_k, c_k).
item_prob <- function(it, theta) {
  switch(it$model,
         grm = prob_grm(theta, it$a, it$b),
         gpcm = prob_gpcm(theta, it$a, it$b),
         nrm = prob_nrm(theta, it$a_k, it$c_k))
}

prevalence <- function(x, K) tabulate(x + 1L, K) / length(x)

# ---------------------------------------------------------------------------
# mirt fitting and predictions
# ---------------------------------------------------------------------------

#' Fit a unidimensional mirt model, logging warnings and timing.
#'
#' Inputs: X, data frame of 0..K-1 responses (N x J); itemtype ("graded",
#' "gpcm", "nominal"); ncycles. Output: list(ok, model, seconds, converged,
#' iterations, logLik, AIC, BIC, npar, warnings, error). A fit that does not
#' converge is kept (converged = FALSE); an error gives ok = FALSE.
fit_mirt <- function(X, itemtype, ncycles = 2000, pars = NULL) {
  warns <- character()
  t0 <- proc.time()[["elapsed"]]
  m <- withCallingHandlers(
    tryCatch(if (is.null(pars)) mirt::mirt(X, 1, itemtype = itemtype, verbose = FALSE,
                                           technical = list(NCYCLES = ncycles))
             else mirt::mirt(X, 1, itemtype = itemtype, verbose = FALSE, pars = pars,
                             technical = list(NCYCLES = ncycles)),
             error = function(e) e),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(msg) invokeRestart("muffleMessage"))
  # mirt's default EM can stop with a NaN log-likelihood when a GRM item's
  # intercepts cross (a negative category probability); it then reports
  # convergence after a few cycles and EAP scoring fails. Refit such models
  # with the nlminb M-step and note it in the warnings.
  if (!inherits(m, "error") && !is.finite(mirt::extract.mirt(m, "logLik"))) {
    warns <- c(warns, "refit with optimizer = 'nlminb': EM log-likelihood was not finite")
    m <- withCallingHandlers(
      tryCatch(if (is.null(pars)) mirt::mirt(X, 1, itemtype = itemtype, verbose = FALSE, optimizer = "nlminb",
                                             technical = list(NCYCLES = ncycles))
               else mirt::mirt(X, 1, itemtype = itemtype, verbose = FALSE, optimizer = "nlminb", pars = pars,
                               technical = list(NCYCLES = ncycles)),
               error = function(e) e),
      warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
      message = function(msg) invokeRestart("muffleMessage"))
    if (!inherits(m, "error") && !is.finite(mirt::extract.mirt(m, "logLik"))) {
      m <- simpleError("log-likelihood not finite after the nlminb refit")
    }
  }
  secs <- proc.time()[["elapsed"]] - t0
  if (inherits(m, "error")) {
    return(list(ok = FALSE, error = conditionMessage(m), seconds = secs, warnings = warns))
  }
  ex <- function(n) mirt::extract.mirt(m, n)
  list(ok = TRUE, model = m, seconds = secs, converged = isTRUE(ex("converged")),
       iterations = ex("iterations"), logLik = ex("logLik"), AIC = ex("AIC"), BIC = ex("BIC"),
       npar = ex("nest"), warnings = warns, error = NA_character_)
}

#' Starting values for a nominal (NRM) fit from a fitted GPCM's parameter
#' table (mirt::mod2values). mirt's gpcm is the nominal model with the
#' category scoring ak fixed at 0..K-1, so copying a1, ak and d gives an NRM
#' start whose log-likelihood equals the GPCM's; EM then cannot end below the
#' GPCM. mirt's default nominal start can end far below it when items have
#' slopes of both signs (reverse-keyed items in real data).
nrm_start_from_gpcm <- function(X, gpcm_values) {
  sv <- mirt::mirt(X, 1, itemtype = "nominal", pars = "values")
  key_s <- paste(sv$item, sv$name); key_g <- paste(gpcm_values$item, gpcm_values$name)
  take <- grepl("^(a1|ak[0-9]+|d[0-9]+)$", sv$name) & key_s %in% key_g
  sv$value[take] <- gpcm_values$value[match(key_s[take], key_g)]
  sv
}

#' Item probability matrices (N x K, columns by category label) at theta.
#' levels_list[[j]] holds the categories of item j observed in the training
#' data, which are the categories mirt modelled (in sorted order).
mirt_item_probs <- function(m, theta, levels_list, K) {
  lapply(seq_along(levels_list), function(j) {
    pt <- mirt::probtrace(mirt::extract.item(m, j), matrix(theta))
    P <- matrix(0, length(theta), K)
    P[, levels_list[[j]] + 1L] <- pt
    P
  })
}

#' Per-respondent marginal log-likelihood contributions of a fitted mirt
#' model, integrated over theta ~ N(0, 1) with the 61-point Gauss-Hermite
#' rule (used for Vuong's test).
person_loglik <- function(m, X, levels_list, gh = GH61) {
  Q <- length(gh$x)
  L <- matrix(0, nrow(X), Q)
  for (j in seq_len(ncol(X))) {
    pt <- mirt::probtrace(mirt::extract.item(m, j), matrix(gh$x))       # Q x K_obs
    col <- match(X[[j]], levels_list[[j]])
    L <- L + t(log(pmax(pt[, col, drop = FALSE], 1e-300)))
  }
  L <- L + matrix(log(gh$w), nrow(L), Q, byrow = TRUE)
  mx <- do.call(pmax, as.data.frame(L))
  mx + log(rowSums(exp(L - mx)))
}

#' Vuong's non-nested test from per-respondent log-likelihood contributions.
#' Positive statistic favours model 1. The two models compared in Phase 3
#' (GRM, GPCM) have the same number of parameters, so no correction is
#' applied.
vuong_test <- function(l1, l2) {
  d <- l1 - l2
  z <- sqrt(length(d)) * mean(d) / stats::sd(d)
  c(stat = z, p = 2 * stats::pnorm(-abs(z)))
}

imv_triplet <- function(x, P0, P1, K) {
  v <- polytomous_imv(x, P0, P1, K)
  c(c1 = v$omega_c1, c2 = v$omega_c2, t = v$omega_t)
}

# ---------------------------------------------------------------------------
# Part A
# ---------------------------------------------------------------------------

#' One Part A replication.
#'
#' Inputs: cell (list with dgm, N, J, K, profile), seed, fourfold (also run
#' the four-fold response-level scheme of poly.anal), ncycles. Design:
#' parallel draws -- the models are fitted to training responses, EAP theta
#' is computed from the training responses, a fresh response matrix is drawn
#' for the same respondents from the true probabilities, and every IMV is
#' evaluated on the fresh responses. Output: list with item-level IMVs
#' (long format: item, comparison, c1, c2, t (default weighting), and t under the pairs, category-count
#' and varadj weights), component-level outputs (every pair and threshold IMV)
#' for every comparison including in-sample, training category frequencies, information criteria,
#' per-fit timing and convergence, and (optionally) the four-fold results.
partA_rep <- function(cell, seed, fourfold = FALSE, ncycles = 2000) {
  set.seed(seed)
  t_start <- proc.time()[["elapsed"]]
  N <- cell$N; J <- cell$J; K <- cell$K
  mu <- if (cell$profile == "symmetric") 0 else 1.5
  grm_items <- draw_grm_test(J, K, mu)
  t_match <- proc.time()[["elapsed"]]
  items <- if (cell$dgm == "grm") grm_items else to_gpcm_test(grm_items)
  t_match <- proc.time()[["elapsed"]] - t_match
  theta <- stats::rnorm(N)
  Ptrue <- lapply(items, item_prob, theta = theta)
  Xtr <- vapply(Ptrue, sample_multinomial, integer(N))
  Xfr <- vapply(Ptrue, sample_multinomial, integer(N))
  colnames(Xtr) <- paste0("i", seq_len(J))
  Xdf <- as.data.frame(Xtr)
  lev <- lapply(seq_len(J), function(j) sort(unique(Xtr[, j])))
  ctt <- lapply(seq_len(J), function(j) prevalence(Xtr[, j], K))

  types <- c(grm = "graded", gpcm = "gpcm", nrm = "nominal")
  fits <- lapply(types, function(it) fit_mirt(Xdf, it, ncycles))
  ok <- vapply(fits, `[[`, TRUE, "ok")
  Phat <- lapply(names(fits), function(m) {
    if (!ok[[m]]) return(NULL)
    th <- as.vector(mirt::fscores(fits[[m]]$model, method = "EAP"))
    mirt_item_probs(fits[[m]]$model, th, lev, K)
  })
  names(Phat) <- names(fits)
  true <- cell$dgm

  comps <- list(c("ctt", "grm"), c("ctt", "gpcm"), c("ctt", "nrm"),
                c("gpcm", "grm"), c("grm", "gpcm"), c("grm", "nrm"), c("gpcm", "nrm"),
                c(true, "oracle"))
  getP <- function(m, j) switch(m, ctt = ctt[[j]], oracle = Ptrue[[j]], Phat[[m]][[j]])
  item_rows <- list(); comp_rows <- list()
  for (j in seq_len(J)) {
    for (cp in comps) {
      if (any(!ok[intersect(cp, names(ok))])) next
      v <- polytomous_imv(Xfr[, j], getP(cp[1], j), getP(cp[2], j), K)
      item_rows[[length(item_rows) + 1]] <- data.frame(
        item = j, comparison = paste(cp, collapse = "->"), c1 = v$omega_c1, c2 = v$omega_c2, t = v$omega_t,
        t_pairs = v$omega_t_pairs, t_code = v$omega_t_code, t_varadj = v$omega_t_varadj)
      # every comparison keeps its pair and threshold IMVs, so any re-weighting is a recomputation
      comp_rows[[length(comp_rows) + 1]] <- cbind(item = j, comparison = paste(cp, collapse = "->"), v$components)
    }
    if (ok[[true]]) {
      v <- polytomous_imv(Xtr[, j], ctt[[j]], Phat[[true]][[j]], K)          # in sample
      cn_in <- paste0("ctt->", true, " (in sample)")
      item_rows[[length(item_rows) + 1]] <- data.frame(
        item = j, comparison = cn_in, c1 = v$omega_c1, c2 = v$omega_c2, t = v$omega_t,
        t_pairs = v$omega_t_pairs, t_code = v$omega_t_code, t_varadj = v$omega_t_varadj)
      comp_rows[[length(comp_rows) + 1]] <- cbind(item = j, comparison = cn_in, v$components)
    }
  }
  item_imv <- do.call(rbind, item_rows)

  # information criteria
  fit_tab <- do.call(rbind, lapply(names(fits), function(m) {
    f <- fits[[m]]
    data.frame(model = m, ok = f$ok, converged = if (f$ok) f$converged else NA,
               iterations = if (f$ok) f$iterations else NA, seconds = f$seconds,
               logLik = if (f$ok) f$logLik else NA, AIC = if (f$ok) f$AIC else NA,
               BIC = if (f$ok) f$BIC else NA, npar = if (f$ok) f$npar else NA,
               n_warnings = length(f$warnings),
               warnings = paste(unique(f$warnings), collapse = " | "),
               error = if (f$ok) NA_character_ else f$error)
  }))
  ic <- list(dAIC = NA, dBIC = NA, vuong_stat = NA, vuong_p = NA, lrt_stat = NA, lrt_df = NA, lrt_p = NA,
             gh_vs_mirt_loglik = NA)
  if (ok[["grm"]] && ok[["gpcm"]]) {
    ic$dAIC <- fits$grm$AIC - fits$gpcm$AIC
    ic$dBIC <- fits$grm$BIC - fits$gpcm$BIC
    l_grm <- person_loglik(fits$grm$model, Xdf, lev)
    l_gpcm <- person_loglik(fits$gpcm$model, Xdf, lev)
    vt <- vuong_test(l_grm, l_gpcm)
    ic$vuong_stat <- vt[["stat"]]; ic$vuong_p <- vt[["p"]]
    ic$gh_vs_mirt_loglik <- max(abs(c(sum(l_grm) - fits$grm$logLik, sum(l_gpcm) - fits$gpcm$logLik)))
  }
  if (ok[["gpcm"]] && ok[["nrm"]]) {
    ic$lrt_stat <- 2 * (fits$nrm$logLik - fits$gpcm$logLik)
    ic$lrt_df <- fits$nrm$npar - fits$gpcm$npar
    ic$lrt_p <- stats::pchisq(ic$lrt_stat, ic$lrt_df, lower.tail = FALSE)
  }

  ff <- NULL
  if (fourfold) {
    long <- data.frame(id = rep(seq_len(N), J), item = rep(colnames(Xtr), each = N), resp = as.vector(Xtr))
    ff <- poly.anal("simulated", seed = seed, fetch = function(t) long)
  }

  list(cell = cell, seed = seed,
       items = lapply(items, function(it) it[c("model", "K", "a", "b")]),
       match_status = if (cell$dgm == "gpcm") vapply(items, `[[`, "", "match_status") else NULL,
       item_imv = item_imv,
       components = do.call(rbind, comp_rows),
       freq = t(vapply(ctt, identity, numeric(K))),
       fits = fit_tab, ic = as.data.frame(ic),
       timing = c(match = t_match, total = proc.time()[["elapsed"]] - t_start),
       fourfold = ff)
}

# ---------------------------------------------------------------------------
# Part B
# ---------------------------------------------------------------------------

#' All orderings of 0..K-1 up to reversal (first element below the last):
#' K!/2 orderings, the identity first. Each ordering o lists the original
#' categories in their new order.
orderings_up_to_reversal <- function(K) {
  perms <- function(v) if (length(v) <= 1) list(v) else
    do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
  all <- perms(0:(K - 1))
  keep <- Filter(function(o) o[1] < o[K], all)
  id <- vapply(keep, function(o) all(o == 0:(K - 1)), TRUE)
  c(keep[id], keep[!id])
}

#' Index 5 (poly-anal.R) from the category slopes of a nominal fit (mirt IRT
#' parameterisation), with the divisor 3 replaced by K - 1: the mean of the
#' successive slope differences if all are positive, otherwise the mean of
#' the non-positive ones, divided by K - 1.
index5 <- function(slopes) {
  d <- diff(slopes)
  d <- d[!is.na(d)]
  K <- length(slopes)
  (if (all(d > 0)) mean(d) else mean(d[d <= 0])) / (K - 1)
}

#' Index 6 (poly-anal.R): for every pair of categories (low, high), the mean
#' over respondents of the finite-difference derivative of P_high / P_low
#' along theta; atan of each; the mean if all are positive, otherwise the
#' mean of the non-positive ones. Departure from poly-anal.R: respondents are
#' sorted by theta before differencing (the original differences in data
#' order, which makes each difference quotient a ratio of unrelated
#' quantities), and pairs of equal theta are dropped.
index6 <- function(P, theta) {
  o <- order(theta); P <- P[o, , drop = FALSE]; th <- theta[o]
  dth <- diff(th); keep <- dth > 0
  pr <- utils::combn(ncol(P), 2)
  v <- apply(pr, 2, function(p) {
    r <- P[, p[2]] / P[, p[1]]
    mean((diff(r) / dth)[keep])
  })
  d <- atan(v)
  if (all(d > 0)) mean(d) else mean(d[d <= 0])
}

#' One Part B replication.
#'
#' Inputs: cell (list with departure "D0".."D3", N), seed, targets (list of
#' the fixed D2 and D3 NRM items), ncycles. J = 15, K = 5, symmetric GRM base
#' test; items 1-3 carry the departure. D1 swaps categories 2 and 3 of the
#' target items in the training and fresh responses alike. Fitted models:
#' GRM, GPCM and mirt's default nominal model (an exact reparameterisation of
#' the order-free NRM; see the Phase 3 report). Output: list with one row per
#' item of premiums, separation profiles, order recovery and Indices 5 and 6.
partB_rep <- function(cell, seed, targets, ncycles = 2000, return_predictions = FALSE) {
  set.seed(seed)
  t_start <- proc.time()[["elapsed"]]
  N <- cell$N; J <- 15; K <- 5; tgt <- 1:3
  items <- draw_grm_test(J, K, 0)
  if (cell$departure %in% c("D2", "D3")) items[tgt] <- rep(list(targets[[cell$departure]]), 3)
  theta <- stats::rnorm(N)
  Ptrue <- lapply(items, item_prob, theta = theta)
  Xtr <- vapply(Ptrue, sample_multinomial, integer(N))
  Xfr <- vapply(Ptrue, sample_multinomial, integer(N))
  if (cell$departure == "D1") {
    p <- c(0, 1, 3, 2, 4)
    for (j in tgt) { Xtr[, j] <- p[Xtr[, j] + 1]; Xfr[, j] <- p[Xfr[, j] + 1]; Ptrue[[j]] <- Ptrue[[j]][, c(1, 2, 4, 3, 5)] }
  }
  colnames(Xtr) <- paste0("i", seq_len(J))
  Xdf <- as.data.frame(Xtr)
  lev <- lapply(seq_len(J), function(j) sort(unique(Xtr[, j])))
  ctt <- lapply(seq_len(J), function(j) prevalence(Xtr[, j], K))
  fits <- lapply(c(grm = "graded", gpcm = "gpcm", nrm = "nominal"), function(it) fit_mirt(Xdf, it, ncycles))
  if (!all(vapply(fits, `[[`, TRUE, "ok"))) {
    return(list(cell = cell, seed = seed, error = paste(vapply(fits, function(f) if (f$ok) "" else f$error, ""), collapse = " | ")))
  }
  th <- lapply(fits, function(f) as.vector(mirt::fscores(f$model, method = "EAP")))
  Phat <- lapply(names(fits), function(m) mirt_item_probs(fits[[m]]$model, th[[m]], lev, K))
  names(Phat) <- names(fits)
  nrm_coef <- mirt::coef(fits$nrm$model, IRTpars = TRUE)
  ords <- orderings_up_to_reversal(K)

  rows <- lapply(seq_len(J), function(j) {
    x <- Xfr[, j]
    pg <- imv_triplet(x, Phat$grm[[j]], Phat$nrm[[j]], K)
    pp <- imv_triplet(x, Phat$gpcm[[j]], Phat$nrm[[j]], K)
    adj <- function(P) {
      cp <- polytomous_imv(x, ctt[[j]], P, K)$components
      a <- cp[cp$component_type == "pair" & cp$kp == cp$k + 1, ]
      a$imv[match(0:(K - 2), a$k)]
    }
    sep_nrm <- adj(Phat$nrm[[j]]); sep_grm <- adj(Phat$grm[[j]])
    Nk <- tabulate(x + 1L, K)
    balance <- Nk[1:(K - 1)] / (Nk[1:(K - 1)] + Nk[2:K])
    wt <- vapply(ords, function(o) {
      newlab <- integer(K); newlab[o + 1] <- 0:(K - 1)
      as.numeric(omega_t(newlab[x + 1], ctt[[j]][o + 1], Phat$nrm[[j]][, o + 1], K))
    }, 0)
    best <- which.max(wt)
    sl <- nrm_coef[[j]][1, grep("^a", colnames(nrm_coef[[j]]))]
    full_sl <- rep(NA_real_, K); full_sl[lev[[j]] + 1] <- sl
    data.frame(
      departure = cell$departure, N = N, item = j, target = j %in% tgt,
      premium_grm_c1 = pg[["c1"]], premium_grm_c2 = pg[["c2"]], premium_grm_t = pg[["t"]],
      premium_gpcm_c1 = pp[["c1"]], premium_gpcm_c2 = pp[["c2"]], premium_gpcm_t = pp[["t"]],
      sep_nrm_01 = sep_nrm[1], sep_nrm_12 = sep_nrm[2], sep_nrm_23 = sep_nrm[3], sep_nrm_34 = sep_nrm[4],
      sep_grm_01 = sep_grm[1], sep_grm_12 = sep_grm[2], sep_grm_23 = sep_grm[3], sep_grm_34 = sep_grm[4],
      bal_01 = balance[1], bal_12 = balance[2], bal_23 = balance[3], bal_34 = balance[4],
      recovered_order = paste(ords[[best]], collapse = ""),
      order_rank = rank(-wt, ties.method = "min")[1],
      order_gap = wt[best] - wt[1], omega_t_labeled = wt[1],
      nrm_slopes = paste(sprintf("%.3f", full_sl), collapse = ","),
      index5 = index5(sl), index6 = index6(Phat$nrm[[j]][, lev[[j]] + 1, drop = FALSE], th$nrm),
      n_categories_train = length(lev[[j]]))
  })
  fit_tab <- do.call(rbind, lapply(names(fits), function(m) data.frame(
    model = m, converged = fits[[m]]$converged, seconds = fits[[m]]$seconds,
    n_warnings = length(fits[[m]]$warnings))))
  out <- list(cell = cell, seed = seed, items = do.call(rbind, rows), fits = fit_tab,
              converged = all(fit_tab$converged), timing = c(total = proc.time()[["elapsed"]] - t_start))
  # optional: the fresh responses, CTT baselines and GRM / NRM predictions,
  # for bootstrap analyses of the same replication (Phase 4 Part 0); added
  # after everything else, so the replication itself is unchanged
  if (return_predictions) out$predictions <- list(Xfr = Xfr, ctt = ctt, grm = Phat$grm, nrm = Phat$nrm)
  out
}

#' Bootstrap the adjacent-boundary IMVs of one Part B replication (Phase 4
#' Part 0). For every item, B resamples of respondents with predictions held
#' fixed: the minimum over k of the GRM boundary IMVs omega_{k,k+1} (CTT
#' baseline) and each NRM boundary IMV. Output: one row per item (GRM minimum,
#' its 95% interval) and one row per item and NRM boundary (estimate and 95%
#' interval).
partB_boundary_bootstrap <- function(pr, K = 5, B = 200) {
  bnd <- function(x, P0, P1, s, k) {
    s <- s[x[s] %in% c(k, k + 1)]
    if (!length(s)) return(NA_real_)
    r <- as.numeric(x[s] == k)
    q0 <- P0[s, k + 1] / (P0[s, k + 1] + P0[s, k + 2]); q1 <- P1[s, k + 1] / (P1[s, k + 1] + P1[s, k + 2])
    q0[!is.finite(q0)] <- 0.5; q1[!is.finite(q1)] <- 0.5
    as.numeric(imv_bin(r, q0, q1))
  }
  J <- ncol(pr$Xfr); n <- nrow(pr$Xfr)
  rows_g <- list(); rows_n <- list()
  for (j in seq_len(J)) {
    x <- pr$Xfr[, j]
    P0 <- matrix(pr$ctt[[j]], n, K, byrow = TRUE)
    idx <- cbind(seq_len(n), replicate(B, sample.int(n, n, replace = TRUE)))   # column 1 = the sample itself
    g <- apply(idx, 2, function(s) min(vapply(0:(K - 2), function(k) bnd(x, P0, pr$grm[[j]], s, k), 0), na.rm = TRUE))
    rows_g[[j]] <- data.frame(item = j, min_adj_grm = g[1], lo = unname(stats::quantile(g[-1], 0.025)),
                              hi = unname(stats::quantile(g[-1], 0.975)))
    nb <- sapply(0:(K - 2), function(k) apply(idx, 2, function(s) bnd(x, P0, pr$nrm[[j]], s, k)))
    rows_n[[j]] <- data.frame(item = j, k = 0:(K - 2), imv = nb[1, ],
                              lo = apply(nb[-1, , drop = FALSE], 2, stats::quantile, 0.025, na.rm = TRUE),
                              hi = apply(nb[-1, , drop = FALSE], 2, stats::quantile, 0.975, na.rm = TRUE))
  }
  list(grm_min = do.call(rbind, rows_g), nrm_boundaries = do.call(rbind, rows_n))
}

#' Fixed target items for Part B departures D2 and D3.
#'
#' Both are NRM items with even category frequencies (0.2 each under
#' N(0, 1)) and expected information equal to target_info (the mean expected
#' information of the clean GRM items). D2: slopes s * (0, 1, 2, 2, 3), so
#' categories 2 and 3 share slope and (by the equal frequencies) intercept.
#' D3: slopes s * (0, 1.5, 0.5, 2.0, 1.0). The scale s is solved for the
#' information target.
partB_target_items <- function(target_info) {
  make <- function(pattern) {
    build <- function(s) {
      a_k <- s * pattern[-1]
      list(model = "nrm", K = 5, a_k = a_k, c_k = divide_by_total_intercepts(c(0, a_k), rep(0.2, 5)))
    }
    s <- stats::uniroot(function(s) item_moments("nrm", build(s))$info - target_info, c(0.05, 10), tol = 1e-12)$root
    it <- build(s)
    m <- item_moments("nrm", it)
    c(it, list(scale = s, freq = m$freq, info = m$info))
  }
  list(D2 = make(c(0, 1, 2, 2, 3)), D3 = make(c(0, 1.5, 0.5, 2.0, 1.0)))
}
