# reps.R -- one replication of study S2 (benchmarks and selection, Phase 3
# Part A) and of study S3 (ordering, Phase 3 Parts B and B0) for the final
# rerun. Sourced by s23/design.R.
#
# The data are drawn exactly as in partA_rep() and partB_rep() of
# R/multi_item.R (same seed, same draws, same order), so a replication has the
# same items, abilities and training responses as in the 30 October run. What
# changes is what happens to them:
#   - the sparse-category rule (D4, R/sparse_merge.R) is applied to the
#     training responses before any fit (decided 12 November for S2 and S3);
#     the fresh responses and the true probabilities are merged the same way;
#   - every IMV comes from the imv package at its defaults: test level from
#     cv_imv() (tier 1), item level from pooled out-of-fold predictions
#     (tier 2), and the parallel-draw reference, Oracle and Overfit from
#     imv_c() / imv_t() called directly (tier 3).
# Fold labels are drawn after set.seed(seed + 1e6), so they do not reuse the
# random numbers that generated the data.

S23_THRESHOLD <- 5      # D4
S23_FOLD_OFFSET <- 1e6  # fold seed = task seed + this
S23_BOOT <- 200         # S3 bootstrap resamples (as Part B0)
S2_COMPARISONS <- c(CV_COMPARISONS, list(grm_gpcm = c("grm", "gpcm")))   # both directions of M-bar -> M*
S3_COMPARISONS <- CV_COMPARISONS[c("ctt_grm", "ctt_gpcm", "ctt_nrm", "grm_nrm", "gpcm_nrm")]

#' Category probabilities of a fitted mirt model at theta for every item,
#' columns in category order (all categories are observed after D4).
fit_probs <- function(m, theta, Kj) {
  lapply(seq_along(Kj), function(j) {
    P <- mirt::probtrace(mirt::extract.item(m, j), matrix(theta))
    if (ncol(P) != Kj[j]) stop("item ", j, ": model has ", ncol(P), " categories, data ", Kj[j])
    P
  })
}

#' Merge the training data by D4 and carry the merge to the fresh responses
#' and the true probabilities. Output: list(Xtr, Xfr, Ptrue, Kj, keep (original
#' items kept), record (apply_sparse_rule's record plus the original item
#' index)).
s23_merge <- function(Xtr, Xfr, Ptrue, K) {
  sr <- apply_sparse_rule(Xtr, rep(K, ncol(Xtr)), S23_THRESHOLD)
  keep <- which(!sr$record$dropped)
  rec <- cbind(item_orig = seq_len(ncol(Xtr)), sr$record[, -1])
  Xm <- sr$X; colnames(Xm) <- paste0("i", keep)
  list(Xtr = Xm,
       Xfr = if (is.null(Xfr)) NULL else vapply(keep, function(j) merge_codes(Xfr[, j], sr$plans[[j]]), integer(nrow(Xtr))),
       Ptrue = lapply(keep, function(j) merge_probs(Ptrue[[j]], sr$plans[[j]])),
       Kj = rec$K_final[keep], keep = keep, record = rec, plans = sr$plans)
}

#' Response-weighted mean of item values (imv's item combination), over all
#' items or the polytomous ones.
item_mean <- function(v, n, K, scope) {
  sel <- if (scope == "poly") K > 2 else rep(TRUE, length(v))
  cv_combine(v[sel], n[sel])
}

# ---------------------------------------------------------------------------
# S2
# ---------------------------------------------------------------------------

#' One S2 replication.
#'
#' Inputs: cell (dgm, N, J, K, profile), seed, ncycles. Output: list with
#'   merge      D4 record per original item (realized K, categories merged)
#'   estimates  test level: comparison x index (c = omega_c(1), t) x scope (all,
#'              poly) x estimator (default = cv_imv mean over folds, pooled =
#'              pooled out-of-fold predictions, parallel = full-data fits
#'              scored on a fresh draw); default also has the SD over folds.
#'              Comparisons: the six of the paper, grm_gpcm, and (parallel
#'              only) oracle (fitted true model -> generating probabilities)
#'              and insample (CTT -> true model on the training data).
#'   item_imv   item level, pooled and parallel: c1, c2 (two-stage), t, t_pairs
#'   fold_items cv_imv's fold x item values
#'   cv_fits    fold x model: converged, iterations, refit (D7)
#'   fits, ic   full-data fits; dAIC, dBIC, Vuong, LRT (as Phase 3)
#'   timing
s2_rep <- function(cell, seed, ncycles = 2000) {
  set.seed(seed)
  t0 <- proc.time()[["elapsed"]]
  N <- cell$N; J <- cell$J; K <- cell$K
  mu <- if (cell$profile == "symmetric") 0 else 1.5
  grm_items <- draw_grm_test(J, K, mu)
  items <- if (cell$dgm == "grm") grm_items else to_gpcm_test(grm_items)
  theta <- stats::rnorm(N)
  Ptrue <- lapply(items, item_prob, theta = theta)
  Xtr <- vapply(Ptrue, sample_multinomial, integer(N))
  Xfr <- vapply(Ptrue, sample_multinomial, integer(N))
  mg <- s23_merge(Xtr, Xfr, Ptrue, K)
  Kj <- mg$Kj; Jm <- ncol(mg$Xtr)
  Xdf <- as.data.frame(mg$Xtr)
  true <- cell$dgm

  # full-data fits (information criteria, Vuong, LRT, parallel draw)
  t_full <- proc.time()[["elapsed"]]
  types <- c(grm = "graded", gpcm = "gpcm", nrm = "nominal")
  fits <- lapply(types, function(it) fit_mirt(Xdf, it, ncycles))
  ok <- vapply(fits, `[[`, TRUE, "ok")
  Phat <- lapply(names(fits), function(m) {
    if (!ok[[m]]) return(NULL)
    fit_probs(fits[[m]]$model, as.vector(mirt::fscores(fits[[m]]$model, method = "EAP")), Kj)
  })
  names(Phat) <- names(fits)
  ctt <- lapply(seq_len(Jm), function(j) tabulate(mg$Xtr[, j] + 1L, Kj[j]) / N)
  t_full <- proc.time()[["elapsed"]] - t_full

  # parallel draw (tier 3)
  getP <- function(m, j) switch(m, ctt = ctt[[j]], oracle = mg$Ptrue[[j]], Phat[[m]][[j]])
  par_cmp <- c(S2_COMPARISONS, list(oracle = c(true, "oracle")))
  rows <- list()
  for (j in seq_len(Jm)) {
    for (cn in names(par_cmp)) {
      cp <- par_cmp[[cn]]
      if (any(!ok[intersect(cp, names(ok))])) next
      v <- pkg_polytomous_imv(mg$Xfr[, j], getP(cp[1], j), getP(cp[2], j), Kj[j])
      rows[[length(rows) + 1]] <- data.frame(item = mg$keep[j], K = Kj[j], n = N, comparison = cn, estimator = "parallel",
                                             c1 = v$omega_c1, c2 = v$omega_c2, t = v$omega_t, t_pairs = v$omega_t_pairs)
    }
    if (ok[[true]]) {
      v <- pkg_polytomous_imv(mg$Xtr[, j], ctt[[j]], Phat[[true]][[j]], Kj[j])
      rows[[length(rows) + 1]] <- data.frame(item = mg$keep[j], K = Kj[j], n = N, comparison = "insample", estimator = "parallel",
                                             c1 = v$omega_c1, c2 = v$omega_c2, t = v$omega_t, t_pairs = v$omega_t_pairs)
    }
  }

  # cross-validated (tiers 1 and 2)
  t_cv <- proc.time()[["elapsed"]]
  cv <- cv_imv(mg$Xtr, seed + S23_FOLD_OFFSET, comparisons = S2_COMPARISONS,
               mirt_args = list(model = 1, verbose = FALSE, technical = list(NCYCLES = ncycles)))
  pooled <- cv_item_imv(cv, S2_COMPARISONS)$items
  t_cv <- proc.time()[["elapsed"]] - t_cv
  pooled$item <- mg$keep[match(pooled$item, colnames(mg$Xtr))]
  rows[[length(rows) + 1]] <- data.frame(item = pooled$item, K = pooled$K, n = pooled$n, comparison = pooled$comparison,
                                         estimator = "pooled", c1 = pooled$omega_c1, c2 = pooled$omega_c2,
                                         t = pooled$omega_t, t_pairs = pooled$omega_t_pairs)
  item_imv <- do.call(rbind, rows)

  # test-level estimates: default (cv_imv), pooled and parallel
  ix <- c(c = "c1", t = "t")
  est <- list(data.frame(comparison = cv$table$comparison, index = cv$table$type, scope = cv$table$scope,
                         estimator = "default", value = cv$table$mean, sd_folds = cv$table$sd, n_folds = cv$table$n_folds))
  for (e in c("pooled", "parallel")) {
    d <- item_imv[item_imv$estimator == e, ]
    for (cn in unique(d$comparison)) for (i in names(ix)) for (sc in c("all", "poly")) {
      x <- d[d$comparison == cn, ]
      est[[length(est) + 1]] <- data.frame(comparison = cn, index = i, scope = sc, estimator = e,
                                           value = item_mean(x[[ix[[i]]]], x$n, x$K, sc), sd_folds = NA_real_, n_folds = NA_integer_)
    }
  }
  estimates <- do.call(rbind, est)

  # information criteria (as partA_rep)
  fit_tab <- do.call(rbind, lapply(names(fits), function(m) {
    f <- fits[[m]]
    data.frame(model = m, ok = f$ok, converged = if (f$ok) f$converged else NA,
               iterations = if (f$ok) f$iterations else NA, seconds = f$seconds,
               logLik = if (f$ok) f$logLik else NA, AIC = if (f$ok) f$AIC else NA,
               BIC = if (f$ok) f$BIC else NA, npar = if (f$ok) f$npar else NA,
               n_warnings = length(f$warnings), warnings = paste(unique(f$warnings), collapse = " | "),
               error = if (f$ok) NA_character_ else f$error)
  }))
  ic <- list(dAIC = NA, dBIC = NA, vuong_stat = NA, vuong_p = NA, lrt_stat = NA, lrt_df = NA, lrt_p = NA)
  lev <- lapply(Kj, function(k) seq_len(k) - 1L)
  if (ok[["grm"]] && ok[["gpcm"]]) {
    ic$dAIC <- fits$grm$AIC - fits$gpcm$AIC
    ic$dBIC <- fits$grm$BIC - fits$gpcm$BIC
    vt <- vuong_test(person_loglik(fits$grm$model, Xdf, lev), person_loglik(fits$gpcm$model, Xdf, lev))
    ic$vuong_stat <- vt[["stat"]]; ic$vuong_p <- vt[["p"]]
  }
  if (ok[["gpcm"]] && ok[["nrm"]]) {
    ic$lrt_stat <- 2 * (fits$nrm$logLik - fits$gpcm$logLik)
    ic$lrt_df <- fits$nrm$npar - fits$gpcm$npar
    ic$lrt_p <- stats::pchisq(ic$lrt_stat, ic$lrt_df, lower.tail = FALSE)
  }

  list(cell = cell, seed = seed,
       items = lapply(items, function(it) it[c("model", "K", "a", "b")]),
       match_status = if (cell$dgm == "gpcm") vapply(items, `[[`, "", "match_status") else NULL,
       merge = mg$record, estimates = estimates, item_imv = item_imv,
       fold_items = cv$fold_items, cv_fits = cv$fits,
       cv_settings = cv$settings[c("seed", "nfold", "tries", "imv_version", "imv_sha", "sigma", "n_ood")],
       fits = fit_tab, ic = as.data.frame(ic),
       timing = c(full = t_full, cv = t_cv, total = proc.time()[["elapsed"]] - t0))
}

# ---------------------------------------------------------------------------
# S3
# ---------------------------------------------------------------------------

#' Did the planted departure of a target item survive D4? D1 (categories 2
#' and 3 swapped) and D2 (categories 2 and 3 indistinct): categories 2 and 3
#' are each still a category of their own. D3 (every slope out of order): no
#' category was merged. D0: NA.
planted_survived <- function(departure, plan) {
  if (departure == "D0") return(NA)
  own <- function(k) any(vapply(plan$groups, function(g) identical(as.integer(g), as.integer(k)), TRUE))
  if (departure %in% c("D1", "D2")) own(2) && own(3) else length(plan$groups) == length(plan$map)
}

#' Adjacent-boundary IMVs of one item, with a respondent bootstrap of the
#' pooled out-of-fold predictions (as partB_boundary_bootstrap, with each
#' response's own fold baseline). The boundary IMV is imv_c()'s pair component
#' (k, k + 1): imv.binary on the responses in k or k + 1, with probabilities
#' P_k / (P_k + P_k+1) (0.5 where undefined), at the package's defaults.
#' Output: one row per boundary k (estimate, 2.5 and 97.5 percentiles) and the
#' bootstrap distribution of the minimum over k (for the GRM rule).
boundary_boot <- function(x, P0, P1, K, idx) {
  one <- function(s, k) {
    s <- s[x[s] %in% c(k, k + 1)]
    if (!length(s)) return(NA_real_)
    q <- function(P) { v <- P[s, k + 1] / (P[s, k + 1] + P[s, k + 2]); v[!is.finite(v)] <- 0.5; v }
    pkg_imv_bin(as.numeric(x[s] == k), q(P0), q(P1))
  }
  b <- sapply(0:(K - 2), function(k) apply(idx, 2, one, k = k))   # (B + 1) x (K - 1); row 1 = the sample
  b <- matrix(b, ncol = K - 1)
  mn <- apply(b, 1, function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE))
  list(bounds = data.frame(k = 0:(K - 2), imv = b[1, ],
                           lo = apply(b[-1, , drop = FALSE], 2, stats::quantile, 0.025, na.rm = TRUE),
                           hi = apply(b[-1, , drop = FALSE], 2, stats::quantile, 0.975, na.rm = TRUE)),
       min = c(est = mn[1], lo = unname(stats::quantile(mn[-1], 0.025, na.rm = TRUE)),
               hi = unname(stats::quantile(mn[-1], 0.975, na.rm = TRUE))))
}

#' One S3 replication.
#'
#' Inputs: cell (departure, N), seed, targets (partB_targets()), ncycles.
#' J = 15, K = 5, items 1-3 carry the departure (as partB_rep). Evaluation:
#' cv_imv() with five folds on the training data; item-level premiums,
#' boundary profiles, order recovery and the bootstrap from pooled
#' out-of-fold predictions; Indices 5 and 6 from the full-data NRM. Output:
#' list(items = one row per item, nrm_boundaries = item x boundary with
#' bootstrap interval, merge = D4 record, cv_fits, timing).
s3_rep <- function(cell, seed, targets, ncycles = 2000) {
  set.seed(seed)
  t0 <- proc.time()[["elapsed"]]
  N <- cell$N; J <- 15; K <- 5; tgt <- 1:3
  items <- draw_grm_test(J, K, 0)
  if (cell$departure %in% c("D2", "D3")) items[tgt] <- rep(list(targets[[cell$departure]]), 3)
  theta <- stats::rnorm(N)
  Ptrue <- lapply(items, item_prob, theta = theta)
  Xtr <- vapply(Ptrue, sample_multinomial, integer(N))
  if (cell$departure == "D1") {
    p <- c(0, 1, 3, 2, 4)
    for (j in tgt) { Xtr[, j] <- p[Xtr[, j] + 1]; Ptrue[[j]] <- Ptrue[[j]][, c(1, 2, 4, 3, 5)] }
  }
  mg <- s23_merge(Xtr, NULL, Ptrue, K)
  mg$record$target <- mg$record$item_orig %in% tgt
  mg$record$planted_survived <- vapply(seq_len(J), function(j)
    if (j %in% tgt) planted_survived(cell$departure, mg$plans[[j]]) else NA, NA)
  Kj <- mg$Kj; Jm <- ncol(mg$Xtr)

  # Indices 5 and 6 from the full-data NRM
  t_full <- proc.time()[["elapsed"]]
  nrm <- fit_mirt(as.data.frame(mg$Xtr), "nominal", ncycles)
  t_full <- proc.time()[["elapsed"]] - t_full
  if (nrm$ok) {
    th <- as.vector(mirt::fscores(nrm$model, method = "EAP"))
    cf <- mirt::coef(nrm$model, IRTpars = TRUE)
  }

  t_cv <- proc.time()[["elapsed"]]
  cv <- cv_imv(mg$Xtr, seed + S23_FOLD_OFFSET, comparisons = S3_COMPARISONS,
               mirt_args = list(model = 1, verbose = FALSE, technical = list(NCYCLES = ncycles)))
  ci <- cv_item_imv(cv, S3_COMPARISONS)
  t_cv <- proc.time()[["elapsed"]] - t_cv

  set.seed(seed + 5e6)   # bootstrap seed of Part B0
  rows <- list(); bnd <- list()
  for (j in seq_len(Jm)) {
    it <- colnames(mg$Xtr)[j]; o <- cv$oof[[it]]; Kk <- o$K; x <- o$cells$x
    P <- function(m) as.matrix(o$cells[paste0(m, ".", seq_len(Kk) - 1L)])
    iv <- ci$items[ci$items$item == it, ]
    val <- function(cn, ixn) { v <- iv[[ixn]][iv$comparison == cn]; if (length(v)) v else NA_real_ }
    adj <- function(cn) {
      cp <- ci$components[ci$components$item == it & ci$components$comparison == cn &
                            ci$components$component_type == "pair" & ci$components$kp == ci$components$k + 1, ]
      out <- rep(NA_real_, K - 1); out[cp$k + 1] <- cp$imv; out
    }
    sep_nrm <- adj("ctt_nrm"); sep_grm <- adj("ctt_grm")
    Nk <- tabulate(x + 1L, Kk)
    bal <- rep(NA_real_, K - 1); bal[seq_len(Kk - 1)] <- Nk[-Kk] / (Nk[-Kk] + Nk[-1])
    # order recovery: omega_t of the NRM under every ordering up to reversal
    ords <- orderings_up_to_reversal(Kk)
    wt <- vapply(ords, function(od) {
      newlab <- integer(Kk); newlab[od + 1] <- 0:(Kk - 1)
      as.numeric(quiet_imv(imv::imv_t(newlab[x + 1], P("ctt")[, od + 1, drop = FALSE], P("nrm")[, od + 1, drop = FALSE], K = Kk))$value)
    }, 0)
    best <- which.max(wt)
    idx <- cbind(seq_along(x), replicate(S23_BOOT, sample.int(length(x), length(x), replace = TRUE)))
    bg <- boundary_boot(x, P("ctt"), P("grm"), Kk, idx)
    bn <- boundary_boot(x, P("ctt"), P("nrm"), Kk, idx)
    bnd[[j]] <- cbind(item = mg$keep[j], bn$bounds)
    i5 <- i6 <- NA_real_; slopes <- NA_character_
    if (nrm$ok) {
      sl <- cf[[j]][1, grep("^a", colnames(cf[[j]]))]
      i5 <- index5(sl); i6 <- index6(mirt::probtrace(mirt::extract.item(nrm$model, j), matrix(th)), th)
      slopes <- paste(sprintf("%.3f", sl), collapse = ",")
    }
    rows[[j]] <- data.frame(
      departure = cell$departure, N = N, item = mg$keep[j], target = mg$keep[j] %in% tgt, K_final = Kk,
      planted_survived = mg$record$planted_survived[mg$keep[j]], n = length(x),
      premium_grm_c1 = val("grm_nrm", "omega_c1"), premium_grm_c2 = val("grm_nrm", "omega_c2"), premium_grm_t = val("grm_nrm", "omega_t"),
      premium_gpcm_c1 = val("gpcm_nrm", "omega_c1"), premium_gpcm_c2 = val("gpcm_nrm", "omega_c2"), premium_gpcm_t = val("gpcm_nrm", "omega_t"),
      sep_nrm_01 = sep_nrm[1], sep_nrm_12 = sep_nrm[2], sep_nrm_23 = sep_nrm[3], sep_nrm_34 = sep_nrm[4],
      sep_grm_01 = sep_grm[1], sep_grm_12 = sep_grm[2], sep_grm_23 = sep_grm[3], sep_grm_34 = sep_grm[4],
      bal_01 = bal[1], bal_12 = bal[2], bal_23 = bal[3], bal_34 = bal[4],
      recovered_order = paste(ords[[best]], collapse = ""), order_rank = rank(-wt, ties.method = "min")[1],
      order_gap = wt[best] - wt[1], omega_t_labeled = wt[1],
      min_adj_grm = bg$min[["est"]], min_adj_grm_lo = bg$min[["lo"]], min_adj_grm_hi = bg$min[["hi"]],
      boot_matches_component = isTRUE(all.equal(bn$bounds$imv, sep_nrm[seq_len(Kk - 1)], tolerance = 1e-12)),
      nrm_slopes = slopes, index5 = i5, index6 = i6)
  }
  list(cell = cell, seed = seed, items = do.call(rbind, rows), nrm_boundaries = do.call(rbind, bnd),
       merge = mg$record, cv_fits = cv$fits, nrm_full = nrm[c("ok", "converged", "iterations", "seconds", "error")],
       cv_settings = cv$settings[c("seed", "nfold", "tries", "n_ood")],
       timing = c(full = t_full, cv = t_cv, total = proc.time()[["elapsed"]] - t0))
}
