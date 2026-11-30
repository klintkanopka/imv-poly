# parts.R -- the three parts of study S6 (plug-in against marginal
# predictions; s6/cv_imv_s6.R). Sourced by s6/common.R.
#
#   Part A  one S2 replication (s23/reps.R s2_rep): the same data seed, D4
#           merge, fold seed and fold fits; the full-data fits and the
#           parallel draw are not needed and not run.
#   Part B  the stress design: five fixed GRM items, no estimation.
#   Part C  one IRW table as S4 prepared it (s4/run_table.R steps 1 and 2).

# ---------------------------------------------------------------------------
# Part A
# ---------------------------------------------------------------------------

#' One Part A replication.
#'
#' Inputs: cell (dgm, N, J, K, profile), seed (the S2 seed), ncycles, keep
#' (folds to keep for the gates). Output: list(cell, seed, merge, estimates
#' (prediction x comparison x index x scope x estimator: default = mean over
#' folds, pooled = pooled out-of-fold values), item_imv (pooled item values),
#' fold_items, cv_fits, ability (per item: mean training responses and mean
#' posterior SD under each model, over held-out responses), cv_settings,
#' timing; plus theta and kept when keep is given).
s6_partA_rep <- function(cell, seed, ncycles = 2000, keep = integer()) {
  # data as s2_rep: same seed, same draws in the same order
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

  cv <- cv_imv_s6(mg$Xtr, seed + S23_FOLD_OFFSET, comparisons = S2_COMPARISONS,
                  mirt_args = list(model = 1, verbose = FALSE, technical = list(NCYCLES = ncycles)),
                  item_stats = TRUE, keep = keep)
  ix <- c(c = "omega_c1", t = "omega_t")
  est <- list(); iv <- list(); fi <- list()
  for (p in S6_PREDICTIONS) {
    tb <- cv[[p]]$table
    est[[length(est) + 1]] <- data.frame(prediction = p, comparison = tb$comparison, index = tb$type, scope = tb$scope,
                                         estimator = "default", value = tb$mean, sd_folds = tb$sd, n_folds = tb$n_folds)
    pooled <- cv_item_imv(cv[[p]], S2_COMPARISONS)$items
    pooled$item <- mg$keep[match(pooled$item, colnames(mg$Xtr))]
    for (cn in unique(pooled$comparison)) for (i in names(ix)) for (sc in c("all", "poly")) {
      d <- pooled[pooled$comparison == cn, ]
      est[[length(est) + 1]] <- data.frame(prediction = p, comparison = cn, index = i, scope = sc, estimator = "pooled",
                                           value = item_mean(d[[ix[[i]]]], d$n, d$K, sc), sd_folds = NA_real_, n_folds = NA_integer_)
    }
    iv[[p]] <- cbind(prediction = p, pooled)
    fi[[p]] <- cbind(prediction = p, cv[[p]]$fold_items)
  }
  ab <- do.call(rbind, lapply(cv$plugin$oof, function(o) {
    d <- o$cells
    data.frame(item = mg$keep[match(o$item, colnames(mg$Xtr))], K = o$K, n = nrow(d), ntr = mean(d$ntr, na.rm = TRUE),
               psd_grm = mean(d$psd.grm, na.rm = TRUE), psd_gpcm = mean(d$psd.gpcm, na.rm = TRUE), psd_nrm = mean(d$psd.nrm, na.rm = TRUE))
  }))
  res <- list(cell = cell, seed = seed, merge = mg$record, estimates = do.call(rbind, est),
              item_imv = do.call(rbind, iv), fold_items = do.call(rbind, fi), cv_fits = cv$fits, ability = ab,
              cv_settings = cv$settings[c("seed", "nfold", "tries", "imv_version", "imv_sha", "sigma", "quadpts", "theta_lim", "n_ood")],
              timing = c(total = proc.time()[["elapsed"]] - t0))
  if (length(keep)) { res$theta <- theta; res$kept <- cv$kept; res$Xtr <- mg$Xtr }
  res
}

# ---------------------------------------------------------------------------
# Part B
# ---------------------------------------------------------------------------

S6B_A <- c(1.0, 1.1, 1.2, 1.5, 8.0)   # slopes; the misspecified model sets the fifth to 1.2
S6B_A_MIS5 <- 1.2
S6B_B <- c(-1, 0, 1)                  # thresholds on the latent scale (K = 4)
S6B_N <- 10000
S6B_NFOLD <- 5L

#' GRM category probabilities: P(X >= k | theta) = logistic(a (theta - b_k)),
#' k = 1..K-1, and P(X = k) the difference of adjacent ones. Output: an
#' n x K matrix, columns in category order.
grm_cat_probs <- function(theta, a, b) {
  S <- cbind(1, stats::plogis(a * outer(theta, b, "-")), 0)
  S[, -ncol(S), drop = FALSE] - S[, -1, drop = FALSE]
}

#' One Part B replication.
#'
#' N = 10,000 respondents, theta ~ N(0, 1), five GRM items with K = 4. Both
#' models are fixed: "true" has the generating slopes, "mis" the same with the
#' fifth slope 1.2. Five response-level folds are drawn as cv_imv() draws
#' them (seed + 1e6). In each fold, each model's ability posterior for a
#' respondent comes from that respondent's training-fold responses under that
#' model (121 nodes on [-6, 6], N(0, 1) prior, as fscores); respondents with no training
#' response have no prediction (as cv_imv). Held-out responses are scored
#' with IMV(true, mis) under three predictions: plug-in (each model at its own
#' EAP), marginal (each model averaged over its own posterior), and known
#' (both at the generating theta, a reference). Output: list(fold_items
#' (fold x item x prediction: n, c, t), pooled (item x prediction, all folds
#' scored together), ability (fold x model: mean posterior SD), seed).
s6_partB_rep <- function(seed) {
  set.seed(seed)
  J <- length(S6B_A); K <- length(S6B_B) + 1L; N <- S6B_N
  theta <- stats::rnorm(N)
  X <- vapply(seq_len(J), function(j) sample_multinomial(grm_cat_probs(theta, S6B_A[j], S6B_B)), integer(N))
  x <- data.frame(id = rep(seq_len(N), J), item = rep(seq_len(J), each = N), resp = c(X))
  set.seed(seed + 1e6)
  ok <- FALSE; tries <- 0L
  while (!ok && tries < 100L) {
    group <- sample(seq_len(S6B_NFOLD), nrow(x), replace = TRUE)
    ok <- cv_folds_keep_categories(x, group, S6B_NFOLD)
    tries <- tries + 1L
  }
  if (!ok) stop("no valid fold assignment")
  pars <- list(true = S6B_A, mis = replace(S6B_A, 5, S6B_A_MIS5))
  nodes <- seq(S6_THETA_LIM[1], S6_THETA_LIM[2], length.out = S6_QUADPTS)
  lprior <- stats::dnorm(nodes, log = TRUE)
  Pg <- lapply(pars, function(a) lapply(seq_len(J), function(j) grm_cat_probs(nodes, a[j], S6B_B)))
  fold_rows <- list(); pool <- list(); ab <- list()
  for (f in seq_len(S6B_NFOLD)) {
    Xt <- X
    Xt[cbind(x$id, x$item)[group == f, , drop = FALSE]] <- NA
    has <- rowSums(!is.na(Xt)) > 0
    post <- lapply(names(pars), function(m) {
      LL <- matrix(lprior, N, length(nodes), byrow = TRUE)
      for (j in seq_len(J)) {
        obs <- which(!is.na(Xt[, j]))
        LL[obs, ] <- LL[obs, ] + t(log(Pg[[m]][[j]]))[Xt[obs, j] + 1L, , drop = FALSE]
      }
      W <- exp(LL - apply(LL, 1, max)); W <- W / rowSums(W)
      e <- drop(W %*% nodes)
      list(W = W, eap = e, sd = sqrt(pmax(drop(W %*% nodes^2) - e^2, 0)))
    })
    names(post) <- names(pars)
    ab[[f]] <- data.frame(fold = f, model = names(pars), mean_psd = vapply(post, function(p) mean(p$sd[has]), 0))
    for (j in seq_len(J)) {
      id <- x$id[group == f & x$item == j]
      id <- id[has[id]]
      xs <- X[id, j]
      pr <- list(
        plugin = lapply(names(pars), function(m) grm_cat_probs(post[[m]]$eap[id], pars[[m]][j], S6B_B)),
        marginal = lapply(names(pars), function(m) post[[m]]$W[id, , drop = FALSE] %*% Pg[[m]][[j]]),
        known = lapply(names(pars), function(m) grm_cat_probs(theta[id], pars[[m]][j], S6B_B)))
      for (p in names(pr)) {
        vc <- quiet_imv(imv::imv_c(xs, pr[[p]][[1]], pr[[p]][[2]], K = K))$value
        vt <- quiet_imv(imv::imv_t(xs, pr[[p]][[1]], pr[[p]][[2]], K = K))$value
        fold_rows[[length(fold_rows) + 1]] <- data.frame(fold = f, item = j, prediction = p, n = length(xs),
                                                         c = as.numeric(vc), t = as.numeric(vt))
        k <- paste(p, j)
        pool[[k]] <- list(x = c(pool[[k]]$x, xs), P0 = rbind(pool[[k]]$P0, pr[[p]][[1]]), P1 = rbind(pool[[k]]$P1, pr[[p]][[2]]))
      }
    }
  }
  pooled <- do.call(rbind, lapply(names(pool), function(k) {
    d <- pool[[k]]; s <- strsplit(k, " ")[[1]]
    data.frame(item = as.integer(s[2]), prediction = s[1], n = length(d$x),
               c = as.numeric(quiet_imv(imv::imv_c(d$x, d$P0, d$P1, K = K))$value),
               t = as.numeric(quiet_imv(imv::imv_t(d$x, d$P0, d$P1, K = K))$value))
  }))
  list(seed = seed, tries = tries, fold_items = do.call(rbind, fold_rows), pooled = pooled, ability = do.call(rbind, ab))
}

# ---------------------------------------------------------------------------
# Part C
# ---------------------------------------------------------------------------

#' One IRW table: S4's preprocessing (D4 at 5 responses, items named 1..J
#' renamed) and cv_imv_s6() with the table seed, the S4 mirt call and D7.
#' Output: list(table (one row: N, J, J_poly, merges, fits at the cap,
#' seconds), values (prediction x comparison x index x scope, as S4's
#' values), items (prediction x item x comparison: pooled values), item_stats
#' (per item: K, held-out responses, mean training responses per respondent,
#' mean posterior SD under each model, GRM and GPCM slopes averaged over the
#' fold fits), fold_items, cv_fits, slopes, settings; plus kept with keep).
s6_partC_table <- function(table, keep = integer()) {
  t0 <- proc.time()[["elapsed"]]
  st <- readRDS(file.path(P4_DATA, paste0(table, ".rds")))
  seed <- table_seed(table)
  sr <- apply_sparse_rule(st$X, st$items$K, S6_THRESHOLD)
  items <- st$items[!sr$record$dropped, ]
  items$K <- sr$record$K_final[!sr$record$dropped]
  X <- sr$X
  J <- ncol(X)
  renamed <- all(colnames(X) %in% seq_len(J))   # as s4/run_table.R
  if (renamed) colnames(X) <- paste0("item_", colnames(X))
  cv <- cv_imv_s6(X, seed, mirt_args = list(model = 1, verbose = FALSE, technical = list(NCYCLES = S6_NCYCLES)),
                  item_stats = TRUE, keep = keep)
  values <- do.call(rbind, lapply(S6_PREDICTIONS, function(p) cbind(prediction = p, cv[[p]]$table)))
  iv <- do.call(rbind, lapply(S6_PREDICTIONS, function(p) cbind(prediction = p, cv_item_imv(cv[[p]])$items)))
  fi <- do.call(rbind, lapply(S6_PREDICTIONS, function(p) cbind(prediction = p, cv[[p]]$fold_items)))
  sl <- if (is.null(cv$slopes)) NULL else stats::aggregate(a1 ~ model + item, cv$slopes, mean)
  slope <- function(m) { if (is.null(sl)) return(rep(NA_real_, J)); s <- sl[sl$model == m, ]; s$a1[match(colnames(X), s$item)] }
  ist <- do.call(rbind, lapply(cv$plugin$oof, function(o) {
    d <- o$cells
    data.frame(item = o$item, K = o$K, n_oof = nrow(d), ntr = mean(d$ntr, na.rm = TRUE),
               psd_grm = mean(d$psd.grm, na.rm = TRUE), psd_gpcm = mean(d$psd.gpcm, na.rm = TRUE), psd_nrm = mean(d$psd.nrm, na.rm = TRUE))
  }))
  ist <- ist[match(colnames(X), ist$item), ]
  ist$polytomous <- ist$K > 2
  ist$slope_grm <- slope("grm"); ist$slope_gpcm <- slope("gpcm")
  tab <- data.frame(table = table, N = nrow(X), J = J, J_poly = sum(items$K > 2), items_merged = sum(sr$record$merged != ""),
                    items_renamed = renamed, fold_tries = cv$settings$tries, n_fold_refit = sum(cv$fits$refit),
                    n_fold_failed = sum(!is.na(cv$fits$error)), n_fold_cap = sum(cv$fits$iterations >= S6_NCYCLES, na.rm = TRUE),
                    seconds = proc.time()[["elapsed"]] - t0, seed = seed)
  res <- list(table = tab, values = values, items = iv, item_stats = ist, fold_items = fi, cv_fits = cv$fits, slopes = cv$slopes,
              settings = cv$settings[c("seed", "nfold", "tries", "imv_version", "imv_sha", "sigma", "quadpts", "theta_lim", "n_ood")])
  if (length(keep)) res$kept <- cv$kept
  res
}
