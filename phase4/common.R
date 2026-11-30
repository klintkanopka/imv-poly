# common.R -- shared definitions for Phase 4: paths,
# the table-name seed, and the preprocessing rules. Sourced by stage.R,
# manifest.R, run_table.R and aggregate.R. P4_ROOT must be set first.

if (!exists("P4_ROOT")) stop("P4_ROOT must be set before sourcing phase4/common.R")
for (f in c("imv_core.R", "imv_poly.R", "simulators.R", "information.R", "multi_item.R")) {
  source(file.path(P4_ROOT, "R", f))
}

P4_DATA <- Sys.getenv("P4_DATA"); if (!nzchar(P4_DATA)) P4_DATA <- file.path(P4_ROOT, "data", "irw")
P4_RESULTS <- Sys.getenv("P4_RESULTS"); if (!nzchar(P4_RESULTS)) P4_RESULTS <- file.path(P4_ROOT, "results")
P4_MANIFEST <- file.path(P4_ROOT, "phase4", "manifest.csv")
P4_NCYCLES <- 2000
P4_NFOLDS <- 4
P4_BOOT <- 200
P4_MAX_N <- 10000      # respondents kept per table (seeded subsample above this)
P4_MAX_K <- 10         # items with more categories are dropped (ratings, scores)
P4_MIN_POLY <- 5       # eligibility: polytomous items
P4_MIN_RESP <- 500     # eligibility: respondents with >= P4_MIN_RESP_ITEMS responses
P4_MIN_RESP_ITEMS <- 5
P4_SPARSE <- 10        # categories with fewer responses are recorded as sparse

#' Table-level seed: a polynomial string hash of the table name (base R
#' only, so reruns are bit-identical on any machine).
table_seed <- function(name) {
  h <- 0
  for (code in utf8ToInt(name)) h <- (h * 131 + code) %% 2147483629
  as.integer(h)
}

#' Atomic save: write to a temporary file in the same directory, then rename.
save_atomic <- function(x, file) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(file, ".tmp", Sys.getpid())
  saveRDS(x, tmp)
  invisible(file.rename(tmp, file))
}

#' Preprocess one IRW table (brief, "Preprocessing, per table").
#'
#' Input: long data with id, item, resp. Steps: drop missing resp; one
#' response per (id, item) chosen at random; seeded subsample of P4_MAX_N
#' respondents if larger (done before recoding, so that every recoded category
#' is observed in the analysed data); per item, drop items with non-integer
#' codes, more than P4_MAX_K categories, or a single category; recode the rest
#' to 0..K-1 by rank, keeping the lookup; K = 2 items are kept for theta
#' estimation but marked polytomous = FALSE; categories with fewer than
#' P4_SPARSE responses are recorded. Output: list(X = N x J integer matrix
#' with NA, items = item table, record = one-row summary with the
#' eligibility decision and the funnel reason).
preprocess_table <- function(d, name) {
  set.seed(table_seed(name))
  rec <- list(table = name, n_rows_raw = nrow(d))
  d <- d[!is.na(d$resp), c("id", "item", "resp")]
  d$item <- as.character(d$item)
  rec$n_rows_nonmissing <- nrow(d)
  if (!nrow(d)) {
    rec$reason <- "no non-missing responses"; rec$eligible <- FALSE
    return(list(X = NULL, items = NULL, record = as.data.frame(rec, stringsAsFactors = FALSE)))
  }
  d <- d[sample.int(nrow(d)), ]
  dup <- duplicated(d[, c("id", "item")])
  rec$n_duplicates_dropped <- sum(dup)
  d <- d[!dup, ]
  ids <- unique(d$id)
  rec$n_raw <- length(ids)
  rec$n_subsampled <- NA_integer_
  if (length(ids) > P4_MAX_N) {
    keep <- sample(ids, P4_MAX_N)
    d <- d[d$id %in% keep, ]
    rec$n_subsampled <- P4_MAX_N
  }
  items <- sort(unique(d$item))
  rec$J_raw <- length(items)
  it <- do.call(rbind, lapply(split(d$resp, d$item)[items], function(r) {
    lev <- sort(unique(r))
    nonint <- !is.numeric(r) || any(abs(lev - round(lev)) > 1e-8)
    data.frame(K = length(lev), nonint = nonint,
               K_orig_codes = paste(lev, collapse = ","),
               n_resp_item = length(r))
  }))
  it$item <- items
  it$drop_reason <- ifelse(it$nonint, "non-integer codes",
                    ifelse(it$K > P4_MAX_K, sprintf("K > %d", P4_MAX_K),
                    ifelse(it$K < 2, "single category", NA_character_)))
  rec$J_dropped_nonint <- sum(it$drop_reason %in% "non-integer codes")
  rec$J_dropped_bigK <- sum(it$drop_reason %in% sprintf("K > %d", P4_MAX_K))
  rec$J_dropped_constant <- sum(it$drop_reason %in% "single category")
  rec$J_poly_before_drop <- sum(it$K > 2)
  if (!any(is.na(it$drop_reason))) {          # every item dropped
    rec$N <- 0L; rec$J <- 0L; rec$J_poly <- 0L
    rec$reason <- if (rec$J_dropped_nonint + rec$J_dropped_bigK > 0) "non-integer or too many categories" else "too few polytomous items"
    rec$eligible <- FALSE
    return(list(X = NULL, items = NULL, record = as.data.frame(rec, stringsAsFactors = FALSE)))
  }
  keep_items <- it$item[is.na(it$drop_reason)]
  it <- it[is.na(it$drop_reason), ]
  d <- d[d$item %in% keep_items, ]
  it$polytomous <- it$K > 2
  # recode within item by rank
  d$x <- NA_integer_
  sparse <- character(nrow(it))
  for (i in seq_len(nrow(it))) {
    sel <- d$item == it$item[i]
    lev <- sort(unique(d$resp[sel]))
    d$x[sel] <- match(d$resp[sel], lev) - 1L
    cnt <- tabulate(d$x[sel] + 1L, length(lev))
    sparse[i] <- paste(which(cnt < P4_SPARSE) - 1L, collapse = ",")
  }
  it$sparse_categories <- sparse
  ids <- sort(unique(d$id))
  X <- matrix(NA_integer_, length(ids), nrow(it), dimnames = list(NULL, it$item))
  X[cbind(match(d$id, ids), match(d$item, it$item))] <- d$x
  rec$N <- nrow(X); rec$J <- ncol(X); rec$J_poly <- sum(it$polytomous)
  rec$mean_K_poly <- if (rec$J_poly) mean(it$K[it$polytomous]) else NA_real_
  rec$max_K <- if (nrow(it)) max(it$K) else NA_integer_
  rec$response_rate <- if (length(X)) mean(!is.na(X)) else NA_real_
  rec$n_resp_ge5 <- sum(rowSums(!is.na(X)) >= P4_MIN_RESP_ITEMS)
  rec$n_sparse_items <- sum(nzchar(sparse))
  rec$reason <- if (rec$J_poly_before_drop == 0) "dichotomous"
    else if (rec$J_poly < P4_MIN_POLY && rec$J_poly_before_drop >= P4_MIN_POLY) "non-integer or too many categories"
    else if (rec$J_poly < P4_MIN_POLY) "too few polytomous items"
    else if (rec$n_resp_ge5 < P4_MIN_RESP) "too few respondents"
    else "eligible"
  rec$eligible <- rec$reason == "eligible"
  list(X = X, items = it, record = as.data.frame(rec, stringsAsFactors = FALSE))
}

#' Tables whose Phase 4 results are usable: at least 3 of 4 GRM fold fits
#' succeeded and the table has a finite mean IMV(CTT, GRM). Tables whose fits
#' all failed (goldberg_2018_sbo, goldberg_2018_pda360: every log-likelihood
#' non-finite) are reported, not analysed.
p4_usable <- function(tb) tb$table[tb$n_folds_ok_grm >= 3 & is.finite(tb$mean_ctt_grm_c1)]
