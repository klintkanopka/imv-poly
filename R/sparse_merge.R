# sparse_merge.R -- the sparse-category rule of the final rerun (decision D4),
# shared by S2, S3 (on
# the simulated training data) and S4 (on each staged IRW table).
#
#   1. Counts are taken per item on the data the rule is applied to.
#   2. A bottom category with fewer than `threshold` responses merges into the
#      category above it, a top category into the one below it.
#   3. An interior category merges into whichever neighbour has fewer
#      responses, ties going to the lower neighbour.
#   4. The step repeats until every category has at least `threshold`
#      responses; the item is recoded to consecutive integers.
#   5. Two categories left: dichotomous; one left: the item is dropped.
# The scope does not say which sparse category moves first when there are
# several; here the one with the fewest responses moves first (ties: the
# lowest). An empty category (0 responses, possible in simulated data) is
# sparse like any other, so merging it simply removes it.

#' Merge plan for one item from its category counts.
#'
#' Inputs: counts, responses per category 0..K-1 (zeros allowed); threshold.
#' Output: list(map = new code of each original category (0-based), groups =
#' list of the original categories in each new category, counts = counts of
#' the new categories).
merge_plan <- function(counts, threshold = 5) {
  g <- as.list(seq_along(counts) - 1L)
  n <- as.numeric(counts)
  while (length(n) > 1 && any(n < threshold)) {
    i <- which(n == min(n))[1]
    k <- length(n)
    to <- if (i == 1) 2L else if (i == k) k - 1L else if (n[i - 1] <= n[i + 1]) i - 1L else i + 1L
    g[[to]] <- sort(c(g[[to]], g[[i]]))
    n[to] <- n[to] + n[i]
    g[[i]] <- NULL
    n <- n[-i]
  }
  map <- integer(length(counts))
  for (m in seq_along(g)) map[g[[m]] + 1L] <- m - 1L
  list(map = map, groups = g, counts = n)
}

#' Apply a merge plan to responses (0-based codes, NA kept) or to a
#' probability matrix (N x K, columns in category order; merged columns add).
merge_codes <- function(x, plan) plan$map[x + 1L]
merge_probs <- function(P, plan) {
  P <- as.matrix(P)
  vapply(plan$groups, function(gr) rowSums(P[, gr + 1L, drop = FALSE]), numeric(nrow(P)))
}

#' The rule on a response matrix.
#'
#' Inputs: X, N x J matrix of codes 0..K_j-1 (NA = missing); K, categories per
#' item before merging (default: the largest code + 1); threshold. Output:
#' list(X = merged matrix, items with one category removed; plans = one
#' merge_plan per original item; record = one row per original item: item,
#' K_orig, K_final, merged (groups of more than one original category, e.g.
#' "0+1;6+7"; "" if none), counts_before, counts_after (slash-separated),
#' dropped (one category left), dichotomized (K_orig > 2, K_final = 2), n
#' (responses), n_recoded (responses whose category was merged into another)).
apply_sparse_rule <- function(X, K = NULL, threshold = 5) {
  X <- as.matrix(X)
  if (is.null(K)) K <- apply(X, 2, function(v) max(v, na.rm = TRUE) + 1L)
  plans <- lapply(seq_len(ncol(X)), function(j) merge_plan(tabulate(X[, j] + 1L, K[j]), threshold))
  rec <- do.call(rbind, lapply(seq_len(ncol(X)), function(j) {
    p <- plans[[j]]; cb <- tabulate(X[, j] + 1L, K[j])
    big <- Filter(function(gr) length(gr) > 1, p$groups)
    # a response counts as recoded when its category was merged into another
    # (every category of a merged group except the one with the most responses)
    moved <- sum(vapply(big, function(gr) sum(cb[gr + 1L]) - max(cb[gr + 1L]), 0))
    data.frame(item = if (is.null(colnames(X))) j else colnames(X)[j], K_orig = K[j], K_final = length(p$counts),
               merged = paste(vapply(big, paste, "", collapse = "+"), collapse = ";"),
               counts_before = paste(cb, collapse = "/"), counts_after = paste(p$counts, collapse = "/"),
               dropped = length(p$counts) < 2, dichotomized = K[j] > 2 & length(p$counts) == 2,
               n = sum(cb), n_recoded = moved, stringsAsFactors = FALSE)
  }))
  Xm <- X
  for (j in seq_len(ncol(X))) Xm[, j] <- merge_codes(X[, j], plans[[j]])
  list(X = Xm[, !rec$dropped, drop = FALSE], plans = plans, record = rec)
}
