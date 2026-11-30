# irw_pipeline.R -- corrected version of poly.anal() from poly-anal.R
#
# Requires imv_core.R and imv_poly.R, plus the mirt and irw packages. Changes
# relative to poly-anal.R (brief Section 4), and no others in logic:
#   1. no loop-variable collision (probability columns are built by label);
#   2. responses are recoded to 0..K-1 by rank within item first, with a lookup
#      table, and K is passed per item to omega_c / omega_t / omega_m;
#   3. the CTT baseline is computed per fold from that fold's training data and
#      test-set probability columns are matched by category label;
#   4. warnings are logged (withCallingHandlers) and execution continues; only
#      errors produce NA, with the message stored in the output row;
#   5. the IMV functions no longer print;
#   6. output is one row per item and model.
# The index5 / index6 nominal-model diagnostics of the old function are not
# computed here because they are not part of the specified output.

#' Wide person x item matrix of 0..K-1 codes from long data.
long_to_wide <- function(d, items) {
  ids <- sort(unique(d$id))
  m <- matrix(NA_integer_, length(ids), length(items),
              dimnames = list(NULL, paste0("i", seq_along(items))))
  m[cbind(match(d$id, ids), match(d$item, items))] <- d$x
  list(mat = m, ids = ids)
}

#' Item-level out-of-sample IMVs for one IRW table.
#'
#' Inputs: tab, an IRW table name; n_folds; N_sample, the cap on respondents;
#' seed; models, any of "grm", "gpcm", "nrm"; fetch, a function returning the
#' long data (id, item, resp), irw::irw_fetch by default; log_file, optional
#' path for the per-dataset warning log. Responses are split into folds at
#' the response level (as in poly-anal.R); for each fold the models are fit
#' with mirt on the training responses, abilities are EAP scores from the
#' training responses, and the held-out responses are predicted. The baseline
#' is the per-fold training-set category prevalence of each item. Output: data
#' frame with one row per item and model and columns tab, item, K, n_resp,
#' model, omega_c, omega_t, omega_m, n_folds_ok, n_warnings, error, all IMVs
#' using the default ("pairs") weights, plus omega_c2 (the two-stage
#' aggregate of omega_c). Attributes: lookup (original codes by item), log
#' (character vector of logged warnings and notes) and, with components = TRUE,
#' components (one row per item, model, pair and threshold, as returned by
#' polytomous_imv, with the item's tab, item and model).
poly.anal <- function(tab, n_folds = 4, N_sample = 1e4, seed = 1,
                      models = c("grm", "gpcm", "nrm"),
                      fetch = function(t) irw::irw_fetch(t), log_file = NULL,
                      ncycles = 10000, components = FALSE) {
  log <- character()
  note <- function(...) log <<- c(log, paste0(...))
  na_row <- function(msg, items = NA_character_, K = NA_integer_) {
    expand <- expand.grid(model = models, item = items, stringsAsFactors = FALSE)
    data.frame(tab = tab, item = expand$item, K = K[match(expand$item, items)],
               n_resp = NA_integer_, model = expand$model, omega_c = NA_real_,
               omega_c2 = NA_real_,
               omega_t = NA_real_, omega_m = NA_real_, n_folds_ok = 0L,
               n_warnings = NA_integer_, error = msg, stringsAsFactors = FALSE)
  }
  mirt_type <- c(grm = "graded", gpcm = "gpcm", nrm = "nominal")
  set.seed(seed)

  out <- tryCatch(withCallingHandlers({
    df <- as.data.frame(fetch(tab))
    df <- df[!is.na(df$resp), c("id", "item", "resp")]
    df$item <- as.character(df$item)
    df <- df[sample(nrow(df)), ]                       # one response per id-item
    df <- df[!duplicated(df[, c("id", "item")]), ]
    if (length(unique(df$id)) > N_sample) {
      df <- df[df$id %in% sample(unique(df$id), N_sample), ]
    }
    cnt <- table(df$item, df$resp)                      # items with any n > 2
    df <- df[df$item %in% rownames(cnt)[apply(cnt > 2, 1, any)], ]

    # recode within item to 0..K-1 by rank, keep the lookup
    items <- sort(unique(df$item))
    rec <- lapply(items, function(it) recode_categories(df$resp[df$item == it]))
    names(rec) <- items
    K_item <- vapply(rec, `[[`, 0L, "K")
    if (any(K_item < 2)) {
      note("dropped items with one category: ", paste(items[K_item < 2], collapse = ", "))
      df <- df[df$item %in% items[K_item >= 2], ]
      rec <- rec[K_item >= 2]; items <- items[K_item >= 2]; K_item <- K_item[K_item >= 2]
    }
    df$x <- NA_integer_
    for (it in items) df$x[df$item == it] <- rec[[it]]$x
    lookup <- do.call(rbind, lapply(items, function(it) cbind(item = it, rec[[it]]$lookup)))

    df$fold <- sample(1:n_folds, nrow(df), replace = TRUE)
    pieces <- list()     # pieces[[model]][[item]] = list of per-fold blocks
    folds_ok <- setNames(integer(length(models)), models)

    for (f in 1:n_folds) {
      tr <- df[df$fold != f, ]
      te <- df[df$fold == f, ]
      w <- long_to_wide(tr, items)
      for (m in models) {
        fit <- tryCatch(
          mirt::mirt(as.data.frame(w$mat), 1, itemtype = mirt_type[[m]],
                     method = "EM", technical = list(NCYCLES = ncycles),
                     verbose = FALSE),
          error = function(e) {
            note(sprintf("fold %d %s: error: %s", f, m, conditionMessage(e)))
            NULL
          })
        if (is.null(fit)) next
        th <- mirt::fscores(fit, method = "EAP")
        folds_ok[[m]] <- folds_ok[[m]] + 1L
        ti <- match(te$id, w$ids)
        if (any(is.na(ti))) {
          note(sprintf("fold %d %s: %d test responses from respondents with no training responses dropped",
                       f, m, sum(is.na(ti))))
        }
        for (j in seq_along(items)) {
          it <- items[j]
          K <- K_item[[it]]
          sel <- which(te$item == it & !is.na(ti))
          if (!length(sel)) next
          trx <- tr$x[tr$item == it]
          lev_tr <- sort(unique(trx))                  # mirt's category set
          p_ctt <- tabulate(trx + 1L, nbins = K) / length(trx)
          pt <- mirt::probtrace(mirt::extract.item(fit, j), th[ti[sel], , drop = FALSE])
          P1 <- matrix(0, length(sel), K)
          P1[, lev_tr + 1L] <- pt                      # columns by category label
          pieces[[m]][[it]][[length(pieces[[m]][[it]]) + 1]] <-
            list(x = te$x[sel], P0 = matrix(p_ctt, length(sel), K, byrow = TRUE), P1 = P1)
        }
      }
    }

    rows <- list()
    comps <- list()
    for (m in models) for (it in items) {
      bl <- pieces[[m]][[it]]
      K <- K_item[[it]]
      if (is.null(bl)) {
        rows[[length(rows) + 1]] <- na_row("no out-of-sample predictions", it, K)[1, ]
        rows[[length(rows)]]$model <- m
        next
      }
      x <- unlist(lapply(bl, `[[`, "x"))
      P0 <- do.call(rbind, lapply(bl, `[[`, "P0"))
      P1 <- do.call(rbind, lapply(bl, `[[`, "P1"))
      oc <- omega_c(x, P0, P1, K)
      if (components) {
        cp <- polytomous_imv(x, P0, P1, K)$components
        comps[[length(comps) + 1]] <- cbind(tab = tab, item = it, model = m, cp)
      }
      rows[[length(rows) + 1]] <- data.frame(
        tab = tab, item = it, K = K, n_resp = length(x), model = m,
        omega_c = as.numeric(oc), omega_c2 = attr(oc, "two_stage"),
        omega_t = as.numeric(omega_t(x, P0, P1, K)),
        omega_m = as.numeric(omega_m(x, P0, P1, K)),
        n_folds_ok = folds_ok[[m]], n_warnings = NA_integer_, error = NA_character_,
        stringsAsFactors = FALSE)
    }
    res <- do.call(rbind, rows)
    attr(res, "lookup") <- lookup
    if (components) attr(res, "components") <- do.call(rbind, comps)
    res
  }, warning = function(w) {
    note("warning: ", conditionMessage(w))
    invokeRestart("muffleWarning")
  }, message = function(msg) {
    invokeRestart("muffleMessage")
  }), error = function(e) {
    note("error: ", conditionMessage(e))
    na_row(conditionMessage(e))
  })

  out$n_warnings <- sum(grepl("^warning: ", log))
  if (!is.null(log_file)) writeLines(c(paste("table:", tab), log), log_file)
  attr(out, "log") <- log
  rownames(out) <- NULL
  out
}
