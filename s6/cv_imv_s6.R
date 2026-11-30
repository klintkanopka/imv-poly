# cv_imv_s6.R -- study S6 (propagating ability uncertainty): cv_imv() of
# R/cv_imv.R with a second prediction scored from the same fold fits.
#
#   plug-in   P_j(c | EAP_i), the EAP from respondent i's training-fold
#             responses: cv_probs() of R/cv_imv.R, unchanged (what cv_imv()
#             and imv() do).
#   marginal  sum_q w_iq P_j(c | theta_q), w_iq the posterior weight of node
#             theta_q given the same responses under the fitted model and its
#             latent distribution, on the grid of mirt's EAP (fscores: 121
#             points on [-6, 6], normal prior with the fitted mean and
#             variance). Gate M1 (s6/gates.R) checks that the posterior mean
#             reproduces fscores().
# Both are scored with imv_c() and imv_t() at their defaults and aggregated as
# cv_imv() does (fold values, mean over folds, out-of-fold cells for the
# pooled values of cv_item_imv()). The D7 refit rule looks at the plug-in
# values only, as in cv_imv(), so both predictions come from the same fits and
# the plug-in values reproduce cv_imv() (gate M2).
#
# Requires R/imv_pkg.R and R/cv_imv.R (its helpers cv_long, cv_wide,
# cv_folds_keep_categories, cv_fit, cv_probs, cv_combine), imv and mirt.

S6_QUADPTS <- 121     # fscores() default for one factor; mirt estimates on 61 (gate M1 failed with 61)
S6_THETA_LIM <- c(-6, 6)
S6_PREDICTIONS <- c("plugin", "marginal")

#' Posterior of ability on the EAP grid for the respondents a model was fit to.
#'
#' Inputs: model, a unidimensional mirt fit; train, the response matrix it was
#' fit to (items as named columns, NA = missing), rows in fitting order.
#' Output: list(nodes, W = n x Q posterior weights (rows sum to 1), mean, sd).
s6_posterior <- function(model, train, quadpts = S6_QUADPTS, theta_lim = S6_THETA_LIM) {
  nodes <- seq(theta_lim[1], theta_lim[2], length.out = quadpts)
  gp <- mirt::coef(model, simplify = TRUE)
  LL <- matrix(stats::dnorm(nodes, gp$means[[1]], sqrt(gp$cov[1, 1]), log = TRUE), nrow(train), quadpts, byrow = TRUE)
  for (j in seq_len(ncol(train))) {
    x <- train[[j]]; obs <- which(!is.na(x))
    P <- mirt::probtrace(mirt::extract.item(model, colnames(train)[j]), matrix(nodes))
    cats <- sort(unique(x[obs]))   # mirt codes an item's categories in sorted order
    if (ncol(P) != length(cats)) stop("item '", colnames(train)[j], "': model has ", ncol(P), " categories, data ", length(cats))
    LL[obs, ] <- LL[obs, ] + t(log(P))[match(x[obs], cats), , drop = FALSE]
  }
  W <- exp(LL - apply(LL, 1, max))
  W <- W / rowSums(W)
  m <- drop(W %*% nodes)
  list(nodes = nodes, W = W, mean = m, sd = sqrt(pmax(drop(W %*% nodes^2) - m^2, 0)))
}

#' Marginal category probabilities of one item: W (n x Q weights over the
#' nodes) times the item's probabilities at the nodes. With W the identity and
#' nodes the respondents' abilities (a point mass), this is the plug-in
#' prediction at those abilities (gate M3).
s6_marginal <- function(W, nodes, item) W %*% mirt::probtrace(item, matrix(nodes))

#' cv_imv() with both predictions.
#'
#' Inputs: as cv_imv(), plus item_stats (keep, per held-out response, the
#' respondent's number of training responses and posterior SD under each
#' model) and keep (folds whose training matrix, held-out responses and fitted
#' models are returned, for the gates).
#' Output (class "cv_imv_s6"):
#'   plugin, marginal  each list(table, folds, fold_items, oof) as in cv_imv();
#'                     cv_item_imv() takes either
#'   fits      fold x model, as cv_imv()
#'   slopes    fold x model (grm, gpcm) x item: the slope a1 of the fold fit
#'   kept      for each fold in keep: train, train_id, test, models
#'   settings  as cv_imv(), plus quadpts and theta_lim
cv_imv_s6 <- function(X, seed, models = CV_MODELS, comparisons = CV_COMPARISONS, nfold = 5L,
                      mirt_args = list(model = 1, verbose = FALSE, technical = list(NCYCLES = 2000)),
                      fscores.options = list(method = "EAP"), refit = TRUE, item_stats = FALSE, keep = integer()) {
  sigma <- eval(formals(imv::imv_c)$sigma)
  x <- cv_long(X)
  cats <- lapply(split(x$resp, x$item), function(r) sort(unique(r)))
  counts <- table(x$item, x$resp)
  rare <- rownames(counts)[rowSums(counts == 1L) > 0L]
  if (length(rare)) {
    stop("A category with a single response cannot appear in every training fold; ",
         "collapse rare categories in item(s): ", paste(rare, collapse = ", "))
  }
  if (!is.null(seed)) set.seed(seed)
  ok <- FALSE; tries <- 0L
  while (!ok && tries < 100L) {
    group <- sample(seq_len(nfold), nrow(x), replace = TRUE)
    ok <- cv_folds_keep_categories(x, group, nfold)
    tries <- tries + 1L
  }
  if (!ok) stop("Could not find folds whose training data contain every category of every item")
  x$fold <- group
  need <- unique(unlist(comparisons))
  fit_models <- intersect(names(models), need)

  # fold-item values of one prediction ("P" plug-in, "M" marginal), as cv_imv()
  score <- function(i, cells, slot) {
    n_ood <- 0L
    vals <- do.call(rbind, lapply(names(comparisons), function(cn) {
      a <- comparisons[[cn]][1]; b <- comparisons[[cn]][2]
      do.call(rbind, lapply(cells, function(cl) {
        keep <- stats::complete.cases(cl[[slot]][[a]], cl[[slot]][[b]])
        v <- c(c = NA_real_, t = NA_real_)
        if (any(keep)) {
          xs <- cl$x[keep]; P0 <- cl[[slot]][[a]][keep, , drop = FALSE]; P1 <- cl[[slot]][[b]][keep, , drop = FALSE]
          qc <- quiet_imv(imv::imv_c(xs, P0, P1, K = cl$K))
          qt <- quiet_imv(imv::imv_t(xs, P0, P1, K = cl$K))
          v <- c(c = as.numeric(qc$value), t = as.numeric(qt$value))
          n_ood <<- n_ood + qc$n_ood + qt$n_ood
        }
        data.frame(fold = i, item = cl$item, K = cl$K, n = sum(keep), comparison = cn,
                   type = c("c", "t"), value = unname(v))
      }))
    }))
    list(vals = vals, n_ood = n_ood)
  }

  # one fold: fits, both predictions of the held-out cells, fold-item values
  run_fold <- function(i, extra = list(), only = fit_models, prev = NULL) {
    train_obs <- cv_wide(x[x$fold != i, c("id", "item", "resp")])
    train_id <- train_obs$id
    train_obs$id <- NULL
    test <- x[x$fold == i, ]
    train <- x[x$fold != i, ]
    items <- unique(test$item)
    fits <- if (is.null(prev)) list() else prev$fits
    P <- if (is.null(prev)) list() else prev$P
    M <- if (is.null(prev)) list() else prev$M
    post <- if (is.null(prev)) list() else prev$post
    for (m in only) {
      fits[[m]] <- cv_fit(train_obs, models[[m]], mirt_args, extra)
      P[[m]] <- tryCatch(cv_probs(fits[[m]], items, fscores.options), error = function(e) {
        fits[[m]]$model <<- NULL
        fits[[m]]$error <<- paste("EAP scoring failed:", conditionMessage(e))
        NULL
      })
      M[m] <- list(NULL); post[m] <- list(NULL)
      if (!is.null(P[[m]])) {
        post[[m]] <- s6_posterior(fits[[m]]$model, train_obs)
        M[[m]] <- lapply(stats::setNames(items, items), function(it)
          s6_marginal(post[[m]]$W, post[[m]]$nodes, mirt::extract.item(fits[[m]]$model, it)))
      }
    }
    ntr <- rowSums(!is.na(train_obs))
    cells <- lapply(items, function(it) {
      K <- length(cats[[it]])
      te <- test[test$item == it, ]
      row <- match(te$id, train_id)
      tr <- train$resp[train$item == it]
      ctt <- matrix(tabulate(match(tr, cats[[it]]), K) / length(tr), nrow(te), K, byrow = TRUE)
      pr <- list(ctt = ctt); pm <- list(ctt = ctt)
      for (m in fit_models) {
        pp <- P[[m]][[it]]; mm <- M[[m]][[it]]
        if (!is.null(pp) && ncol(pp) != K) {
          stop("Model ", m, " for item '", it, "' has a different number of categories than the data (", K, ")")
        }
        pr[[m]] <- if (is.null(pp)) matrix(NA_real_, nrow(te), K) else pp[row, , drop = FALSE]
        pm[[m]] <- if (is.null(mm)) matrix(NA_real_, nrow(te), K) else mm[row, , drop = FALSE]
      }
      cl <- list(item = it, K = K, id = te$id, x = match(te$resp, cats[[it]]) - 1L, P = pr, M = pm)
      if (item_stats) {
        cl$ntr <- unname(ntr[row])
        cl$psd <- matrix(vapply(fit_models, function(m) if (is.null(post[[m]])) rep(NA_real_, nrow(te)) else post[[m]]$sd[row],
                                numeric(nrow(te))), nrow(te), dimnames = list(NULL, fit_models))
      }
      cl
    })
    names(cells) <- items
    sp <- score(i, cells, "P"); sm <- score(i, cells, "M")
    list(fits = fits, P = P, M = M, post = post, cells = cells, train_obs = train_obs, train_id = train_id, test = test,
         vals = list(plugin = sp$vals, marginal = sm$vals), n_ood = sp$n_ood + sm$n_ood)
  }
  fold_values <- function(vals) {
    do.call(rbind, lapply(split(vals, list(vals$comparison, vals$type), drop = TRUE), function(d) {
      poly <- d$K > 2
      data.frame(fold = d$fold[1], comparison = d$comparison[1], type = d$type[1],
                 scope = c("all", "poly"),
                 value = c(cv_combine(d$value, d$n), cv_combine(d$value[poly], d$n[poly])))
    }))
  }

  out <- lapply(seq_len(nfold), function(i) {
    r <- run_fold(i)
    refitted <- character()
    if (refit) {
      # as cv_imv(), from the plug-in values
      fv <- fold_values(r$vals$plugin)
      bad_cmp <- unique(fv$comparison[fv$scope == "all" & !is.finite(fv$value)])
      bad <- names(r$fits)[vapply(r$fits, function(f) is.null(f$model), TRUE)]
      for (cn in bad_cmp) if (comparisons[[cn]][1] == "ctt") bad <- union(bad, comparisons[[cn]][2])
      for (cn in bad_cmp) {
        ms <- intersect(comparisons[[cn]], fit_models)
        if (!length(intersect(ms, bad))) bad <- union(bad, ms)
      }
      if (length(bad)) {
        r <- run_fold(i, extra = list(optimizer = "nlminb"), only = bad, prev = r)
        refitted <- bad
      }
    }
    r$fit_tab <- do.call(rbind, lapply(names(r$fits), function(m) {
      f <- r$fits[[m]]
      data.frame(fold = i, model = m, converged = f$converged, iterations = f$iterations,
                 n_warnings = length(f$warnings), error = f$error, refit = m %in% refitted)
    }))
    r$slopes <- do.call(rbind, lapply(intersect(c("grm", "gpcm"), names(r$fits)), function(m) {
      md <- r$fits[[m]]$model
      if (is.null(md)) return(NULL)
      a <- mirt::coef(md, simplify = TRUE)$items[, "a1"]
      data.frame(fold = i, model = m, item = names(a), a1 = unname(a))
    }))
    if (i %in% keep) {
      r$kept <- list(train = r$train_obs, train_id = r$train_id, test = r$test,
                     models = lapply(r$fits, `[[`, "model"))
    }
    r$P <- NULL; r$M <- NULL; r$post <- NULL; r$fits <- NULL; r$train_obs <- NULL; r$test <- NULL
    r
  })

  # the outputs of cv_imv() for one prediction
  summarise <- function(pred) {
    slot <- c(plugin = "P", marginal = "M")[[pred]]
    vals <- do.call(rbind, lapply(out, function(r) r$vals[[pred]]))
    folds <- do.call(rbind, lapply(out, function(r) fold_values(r$vals[[pred]])))
    folds <- folds[order(match(folds$comparison, names(comparisons)), folds$type, folds$scope, folds$fold), ]
    rownames(folds) <- NULL
    table <- do.call(rbind, lapply(split(folds, list(folds$comparison, folds$type, folds$scope), drop = TRUE), function(d) {
      v <- d$value
      m <- mean(v); s <- stats::sd(v); se <- s / sqrt(length(v)); tq <- stats::qt(0.975, df = length(v) - 1)
      data.frame(comparison = d$comparison[1], type = d$type[1], scope = d$scope[1],
                 mean = m, sd = s, lower = m - tq * se, upper = m + tq * se, n_folds = sum(is.finite(v)))
    }))
    table <- table[order(match(table$comparison, names(comparisons)), table$type, table$scope), ]
    rownames(table) <- NULL
    oof <- lapply(names(cats), function(it) {
      parts <- lapply(seq_len(nfold), function(i) {
        cl <- out[[i]]$cells[[it]]
        if (is.null(cl)) return(NULL)
        d <- data.frame(id = cl$id, fold = i, x = cl$x)
        for (m in names(cl[[slot]])) d[paste0(m, ".", seq_len(cl$K) - 1L)] <- as.data.frame(cl[[slot]][[m]])
        if (item_stats) {
          d$ntr <- cl$ntr
          for (m in colnames(cl$psd)) d[[paste0("psd.", m)]] <- cl$psd[, m]
        }
        d
      })
      list(item = it, K = length(cats[[it]]), cats = cats[[it]], cells = do.call(rbind, parts))
    })
    names(oof) <- names(cats)
    list(table = table, folds = folds, fold_items = vals[, c("fold", "item", "K", "n", "comparison", "type", "value")], oof = oof)
  }

  kept <- lapply(out[keep], `[[`, "kept"); names(kept) <- keep
  structure(list(
    plugin = summarise("plugin"), marginal = summarise("marginal"),
    fits = do.call(rbind, lapply(out, `[[`, "fit_tab")), slopes = do.call(rbind, lapply(out, `[[`, "slopes")),
    kept = kept,
    settings = list(seed = seed, nfold = nfold, tries = tries, models = models, mirt_args = mirt_args,
                    fscores.options = fscores.options, imv_version = as.character(utils::packageVersion("imv")),
                    imv_sha = utils::packageDescription("imv")$RemoteSha, sigma = sigma,
                    quadpts = S6_QUADPTS, theta_lim = S6_THETA_LIM,
                    n_ood = sum(vapply(out, `[[`, 0L, "n_ood")))),
    class = "cv_imv_s6")
}
