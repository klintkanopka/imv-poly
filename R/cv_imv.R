# cv_imv.R -- cross-validated IMVs for mirt models that reproduce imv::imv()
# while fitting each model once per fold (decisions D1 to D3, D5, D7).
#
# imv(m0, m1, type, seed, whole.matrix = FALSE) of imv 0.4.0 (commit ff9cb67,
# R/imv_mirt.R, .imv_mirt_poly) draws one fold label per observed response,
# refits m0 and m1 in every fold, scores each item's held-out responses with
# imv_c() or imv_t(), averages items weighted by held-out responses, and
# reports the mean, SD and t interval over folds. With whole.matrix = FALSE the
# folds depend only on the data and the seed, so they are the same for every
# comparison; cv_imv() draws them once, fits every model once per fold, and
# scores all comparisons and both indices from those fits. Gate G1
# (gates/g1_cv_imv.R) checks it against imv(). It also keeps every item's
# out-of-fold probabilities for the item-level values of tier 2 (cv_item_imv).
#
# Requires R/imv_pkg.R and the imv and mirt packages.

#' The six comparisons of the paper, baseline -> enhanced. "ctt" is each
#' item's category prevalence in the training fold (imv(m1) with m0 = NULL).
CV_COMPARISONS <- list(ctt_grm = c("ctt", "grm"), ctt_gpcm = c("ctt", "gpcm"),
                       ctt_nrm = c("ctt", "nrm"), gpcm_grm = c("gpcm", "grm"),
                       grm_nrm = c("grm", "nrm"), gpcm_nrm = c("gpcm", "nrm"))
CV_MODELS <- c(grm = "graded", gpcm = "gpcm", nrm = "nominal")

#' Long format of a response matrix: imv's .mirt_long_format() (items in
#' column order, respondents within item, missing responses dropped).
cv_long <- function(X) {
  X <- as.matrix(X)
  id <- seq_len(nrow(X))
  L <- lapply(seq_len(ncol(X)), function(i) data.frame(id = id, item = colnames(X)[i], resp = X[, i]))
  x <- do.call("rbind", L)
  x[!is.na(x$resp), ]
}

#' Training matrix of a fold: imv's makeresponse() at its defaults (items in
#' sorted name order, respondents in order of first appearance, non-varying
#' items and respondents without responses dropped), so that the fold fits
#' see the same matrix as imv() and agree with it to rounding.
cv_wide <- function(x) {
  nms <- unique(x$item)
  if (all(nms %in% seq_along(nms))) x$item <- paste0("item_", x$item)
  id <- unique(x$id)
  L <- split(x, x$item)
  out <- vector("list", length(L))
  for (i in seq_along(L)) {
    resp <- rep(NA, length(id))
    resp[match(L[[i]]$id, id)] <- L[[i]]$resp
    out[[i]] <- resp
  }
  resp <- data.frame(do.call("cbind", out))
  names(resp) <- names(L)
  resp$id <- id
  nr <- apply(resp, 2, function(v) length(table(v)))
  resp <- resp[, nr > 1, drop = FALSE]
  resp[rowSums(!is.na(resp)) > 1, ]
}

#' Does every training fold hold every category of every item? (imv's
#' .mirt_folds_keep_categories)
cv_folds_keep_categories <- function(x, group, nfold) {
  key <- paste(x$item, x$resp, sep = "\r")
  total <- table(key)
  for (i in seq_len(nfold)) {
    held <- table(key[group == i])
    if (any(held >= total[names(held)])) return(FALSE)
  }
  TRUE
}

#' Fit one model to a training matrix, keeping warnings and errors.
#' Output: list(model or NULL, converged, iterations, warnings, error).
cv_fit <- function(train, itemtype, mirt_args, extra = list()) {
  warns <- character()
  m <- withCallingHandlers(
    tryCatch(do.call(mirt::mirt, c(list(data = train, itemtype = itemtype), mirt_args, extra)),
             error = function(e) e),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (inherits(m, "error")) {
    return(list(model = NULL, converged = NA, iterations = NA_integer_, warnings = warns,
                error = conditionMessage(m)))
  }
  list(model = m, converged = isTRUE(m@OptimInfo$converged), iterations = m@OptimInfo$iter,
       warnings = warns, error = NA_character_)
}

#' Category probabilities of the training respondents for the given items
#' (rows in training order), or NULL when the fit failed.
cv_probs <- function(fit, items, fscores.options) {
  if (is.null(fit$model)) return(NULL)
  th <- do.call(mirt::fscores, c(list(object = fit$model), fscores.options))
  P <- lapply(items, function(it) mirt::probtrace(mirt::extract.item(fit$model, it), th))
  names(P) <- items
  P
}

#' Weighted mean of item IMVs (imv's .combine_items, item.weights =
#' "responses"): items with an NA value or no scored responses drop out.
cv_combine <- function(v, n) {
  ok <- !is.na(v) & n > 0
  if (!any(ok)) return(NA_real_)
  sum(n[ok] * v[ok]) / sum(n[ok])
}

#' Cross-validated IMVs of several mirt models, as imv() computes them.
#'
#' Inputs:
#'   X               N x J response matrix or data frame (any integer codes;
#'                   NA = missing); the matrix the full-data models are fit to.
#'   seed            the seed passed to imv(); folds are drawn after set.seed(seed).
#'   models          named itemtypes; the names are used in comparisons.
#'   comparisons     named list of c(baseline, enhanced); "ctt" = training-fold
#'                   prevalence of the item.
#'   nfold           folds (imv default 5).
#'   mirt_args       the rest of the mirt() call a user would make; the same
#'                   call is used in every fold, as imv() does. Default: the
#'                   call of Phases 3 and 4 (R/multi_item.R, fit_mirt), with
#'                   up to 2,000 EM cycles. imv() reproduces cv_imv() for
#'                   models fit with the same call.
#'   fscores.options as in imv() (default EAP).
#'   refit           decision D7: when a fit fails (or cannot be scored) or a
#'                   fold value is not finite, refit the models involved with optimizer =
#'                   "nlminb" and flag them (imv() does not do this, so a
#'                   refitted fold departs from imv()).
#' Output (class "cv_imv"):
#'   table       comparison x type x scope: mean, sd, lower, upper over folds
#'               and n_folds (folds with a finite value); scope "all" is what
#'               imv() reports, "poly" averages the items with K > 2 only (D5).
#'   folds       the fold values (fold, comparison, type, scope, value).
#'   fold_items  fold x item x comparison x type: value and n (held-out
#'               responses scored), from imv_c() / imv_t() at their defaults.
#'   oof         per item: list(item, K, cats, cells), cells a data frame of
#'               every held-out response (id, fold, x coded 0..K-1) with the
#'               training-fold prevalence (ctt.0..) and each model's
#'               category probabilities (grm.0.. etc.; NA when the
#'               respondent had no training responses or the fit failed).
#'   fits        fold x model: converged, iterations, number of warnings,
#'               error, refit (TRUE when D7 refitted it).
#'   settings    seed, nfold, tries (fold draws needed), imv version and
#'               commit, sigma, n_ood (muted below-coin notices).
cv_imv <- function(X, seed, models = CV_MODELS, comparisons = CV_COMPARISONS, nfold = 5L,
                   mirt_args = list(model = 1, verbose = FALSE, technical = list(NCYCLES = 2000)),
                   fscores.options = list(method = "EAP"), refit = TRUE) {
  sigma <- eval(formals(imv::imv_c)$sigma)   # the default: every fold value is a default call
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

  # one fold: fits, held-out cells, and the fold-item values
  run_fold <- function(i, extra = list(), only = fit_models, prev = NULL) {
    train_obs <- cv_wide(x[x$fold != i, c("id", "item", "resp")])
    train_id <- train_obs$id
    train_obs$id <- NULL
    test <- x[x$fold == i, ]
    train <- x[x$fold != i, ]
    items <- unique(test$item)
    fits <- if (is.null(prev)) list() else prev$fits
    P <- if (is.null(prev)) list() else prev$P
    for (m in only) {
      fits[[m]] <- cv_fit(train_obs, models[[m]], mirt_args, extra)
      # a fit that cannot be scored (mirt's EM can stop with a NaN
      # log-likelihood and report convergence; EAP then fails) counts as a
      # failed fit, which D7 refits; imv() stops here instead
      P[[m]] <- tryCatch(cv_probs(fits[[m]], items, fscores.options), error = function(e) {
        fits[[m]]$model <<- NULL
        fits[[m]]$error <<- paste("EAP scoring failed:", conditionMessage(e))
        NULL
      })
    }
    cells <- lapply(items, function(it) {
      K <- length(cats[[it]])
      te <- test[test$item == it, ]
      row <- match(te$id, train_id)
      tr <- train$resp[train$item == it]
      pr <- list(ctt = matrix(tabulate(match(tr, cats[[it]]), K) / length(tr), nrow(te), K, byrow = TRUE))
      for (m in fit_models) {
        pm <- P[[m]][[it]]
        if (!is.null(pm) && ncol(pm) != K) {
          stop("Model ", m, " for item '", it, "' has a different number of categories than the data (", K, ")")
        }
        pr[[m]] <- if (is.null(pm)) matrix(NA_real_, nrow(te), K) else pm[row, , drop = FALSE]
      }
      list(item = it, K = K, id = te$id, x = match(te$resp, cats[[it]]) - 1L, P = pr)
    })
    names(cells) <- items
    n_ood <- 0L
    vals <- do.call(rbind, lapply(names(comparisons), function(cn) {
      a <- comparisons[[cn]][1]; b <- comparisons[[cn]][2]
      do.call(rbind, lapply(cells, function(cl) {
        keep <- stats::complete.cases(cl$P[[a]], cl$P[[b]])
        v <- c(c = NA_real_, t = NA_real_)
        if (any(keep)) {
          xs <- cl$x[keep]; P0 <- cl$P[[a]][keep, , drop = FALSE]; P1 <- cl$P[[b]][keep, , drop = FALSE]
          qc <- quiet_imv(imv::imv_c(xs, P0, P1, K = cl$K))
          qt <- quiet_imv(imv::imv_t(xs, P0, P1, K = cl$K))
          v <- c(c = as.numeric(qc$value), t = as.numeric(qt$value))
          n_ood <<- n_ood + qc$n_ood + qt$n_ood
        }
        data.frame(fold = i, item = cl$item, K = cl$K, n = sum(keep), comparison = cn,
                   type = c("c", "t"), value = unname(v))
      }))
    }))
    list(fits = fits, P = P, cells = cells, vals = vals, n_ood = n_ood)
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
      # a model is refitted when its fit failed or its comparison with CTT is not
      # finite; a non-finite comparison of two models neither of which is at fault
      # refits both
      fv <- fold_values(r$vals)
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
    r$P <- NULL; r$fits <- NULL
    r
  })

  vals <- do.call(rbind, lapply(out, `[[`, "vals"))
  folds <- do.call(rbind, lapply(out, function(r) fold_values(r$vals)))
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

  # out-of-fold cells per item, pooled over folds (tier 2)
  items <- names(cats)
  oof <- lapply(items, function(it) {
    parts <- lapply(seq_len(nfold), function(i) {
      cl <- out[[i]]$cells[[it]]
      if (is.null(cl)) return(NULL)
      d <- data.frame(id = cl$id, fold = i, x = cl$x)
      for (m in names(cl$P)) d[paste0(m, ".", seq_len(cl$K) - 1L)] <- as.data.frame(cl$P[[m]])
      d
    })
    list(item = it, K = length(cats[[it]]), cats = cats[[it]], cells = do.call(rbind, parts))
  })
  names(oof) <- items

  structure(list(
    table = table, folds = folds, fold_items = vals[, c("fold", "item", "K", "n", "comparison", "type", "value")],
    oof = oof, fits = do.call(rbind, lapply(out, `[[`, "fit_tab")),
    settings = list(seed = seed, nfold = nfold, tries = tries, models = models, mirt_args = mirt_args,
                    fscores.options = fscores.options, imv_version = as.character(utils::packageVersion("imv")),
                    imv_sha = utils::packageDescription("imv")$RemoteSha, sigma = sigma,
                    n_ood = sum(vapply(out, `[[`, 0L, "n_ood")))),
    class = "cv_imv")
}

#' Item-level IMVs from pooled out-of-fold predictions (tier 2, decision D2).
#'
#' Inputs: cv, a cv_imv() result; comparisons; sigma (default: the package's).
#' For each item and comparison, the held-out responses of all folds are scored
#' together with imv_c() and imv_t() at their defaults (pkg_polytomous_imv),
#' each response against the prevalence or model of its own fold. Output:
#' list(items = item x comparison: K, n, omega_c1, omega_c2, omega_t,
#' omega_t_pairs; components = their pair and cut components). A table-level
#' value is the mean over folds, not the weighted mean of these (D2).
cv_item_imv <- function(cv, comparisons = CV_COMPARISONS, sigma = imv_sigma()) {
  rows <- list(); comps <- list()
  for (o in cv$oof) {
    if (is.null(o$cells)) next
    for (cn in names(comparisons)) {
      a <- comparisons[[cn]][1]; b <- comparisons[[cn]][2]
      P0 <- as.matrix(o$cells[paste0(a, ".", seq_len(o$K) - 1L)])
      P1 <- as.matrix(o$cells[paste0(b, ".", seq_len(o$K) - 1L)])
      keep <- stats::complete.cases(P0, P1)
      if (!any(keep)) next
      v <- pkg_polytomous_imv(o$cells$x[keep], P0[keep, , drop = FALSE], P1[keep, , drop = FALSE], o$K, sigma)
      rows[[length(rows) + 1]] <- data.frame(item = o$item, K = o$K, n = sum(keep), comparison = cn,
                                             omega_c1 = v$omega_c1, omega_c2 = v$omega_c2,
                                             omega_t = v$omega_t, omega_t_pairs = v$omega_t_pairs)
      comps[[length(comps) + 1]] <- cbind(item = o$item, comparison = cn, v$components)
    }
  }
  list(items = do.call(rbind, rows), components = do.call(rbind, comps))
}
