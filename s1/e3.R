# e3.R -- S1, E3: number of categories by merging, on the package engine
# (experiments/e3.R with pkg_polytomous_imv(); design and seeds unchanged).
# Feeds Table 1.
#
# Base items: K = 7 GRM at c = 0 and c = 1.5 and their matched GPCMs. Merged
# items are built by single adjacent merges 7 -> 6 -> 5 -> 4 -> 3 under three
# schemes. Oracle probabilities of merged categories are summed, responses
# recoded, and the expected information of each merged item computed from the
# merged probabilities and their theta-derivatives (61-point Gauss-Hermite).
# The prevalence baseline comes from a first draw of 200,000 (the earlier
# single draw, same seed), merged in the same way, and a second, independent
# draw of 200,000 is scored (scope, S1).

TEST <- "E3 categories"

merge_at <- function(g, j) { g[g > j] <- g[g > j] - 1L; g }    # merge groups j and j + 1
scheme_maps <- function(scheme, freq7) {
  g <- 0:6; out <- list(`7` = g)
  mid <- 3L
  for (s in 1:4) {
    K <- max(g) + 1L
    j <- switch(scheme,
                extremes_inward = if (s %% 2 == 1) 0L else K - 2L,
                middle_outward = if (s %% 2 == 1) mid else { mid <- mid - 1L; mid },
                most_frequent = {
                  f <- tapply(freq7, g, sum)
                  which.max(f[-K] + f[-1]) - 1L
                })
    g <- merge_at(g, j)
    out[[as.character(K - 1L)]] <- g
  }
  out
}

bases <- list(grm_item(7, 0), grm_item(7, 1.5), gpcm_item(7, 0), gpcm_item(7, 1.5))
schemes <- c("extremes_inward", "middle_outward", "most_frequent")
pd_gh <- lapply(bases, function(it) prob_deriv(GH61$x, it$model, it))

rows <- list(); thr_rows <- list()
for (bi in seq_along(bases)) {
  it <- bases[[bi]]
  set.seed(73000 + bi)
  x_base <- sample_multinomial(oracle_prob(it, stats::rnorm(N_ORACLE)))
  th <- stats::rnorm(N_ORACLE)
  P <- oracle_prob(it, th)
  x <- sample_multinomial(P)
  base_thr <- pkg_polytomous_imv(x, ctt(x_base, 7), P, 7)$components
  base_thr <- base_thr[base_thr$component_type == "threshold", ]
  freq7 <- colSums(GH61$w * pd_gh[[bi]]$P)
  for (sc in schemes) {
    maps <- scheme_maps(sc, freq7)
    for (Kc in names(maps)) {
      g <- maps[[Kc]]; K <- as.integer(Kc)
      xm <- collapse_categories(x, g); Pm <- collapse_prob(P, g)
      v <- pkg_polytomous_imv(xm, ctt(collapse_categories(x_base, g), K), Pm, K)
      info <- sum(GH61$w * item_info_from(collapse_prob(pd_gh[[bi]]$P, g), collapse_prob(pd_gh[[bi]]$dP, g)))
      # merged threshold j separates groups <= j from > j: original threshold max{k: g[k] == j}
      tm <- v$components[v$components$component_type == "threshold", ]
      tm$orig_threshold <- vapply(tm$k, function(j) max(which(g == j)) - 1L, 0L)
      tm$imv_orig <- base_thr$imv[match(tm$orig_threshold, base_thr$k)]
      thr_rows[[length(thr_rows) + 1]] <- data.frame(dgm = it$model, c = it$c, scheme = sc, K = K,
                                                     tm[, c("k", "orig_threshold", "indicator_prev", "weight", "imv", "imv_orig")])
      rows[[length(rows) + 1]] <- data.frame(
        dgm = it$model, c = it$c, scheme = sc, K = K, brief_item = K %in% c(7, 5, 3),
        groups = paste(vapply(0:(K - 1), function(j) paste(which(g == j) - 1L, collapse = ""), ""), collapse = "|"),
        surviving_thresholds = paste(tm$orig_threshold, collapse = ","),
        expected_info = info, omega_c1 = v$omega_c1, omega_c2 = v$omega_c2, omega_t = v$omega_t)
    }
  }
}
res <- do.call(rbind, rows)
thr <- do.call(rbind, thr_rows)
saveRDS(list(items = res, thresholds = thr), file.path(DATA_DIR, "e3_merged.rds"))
save_table(res, "e3_merged_items")
save_table(thr, "e3_surviving_thresholds")
thr_diff <- max(abs(thr$imv - thr$imv_orig))
check(TEST, "surviving threshold IMVs equal the corresponding thresholds of the K = 7 item (Proposition 4)",
      thr_diff < 1e-12, sprintf("max |diff| %.1e", thr_diff))
info_mono <- all(unlist(lapply(split(res, list(res$dgm, res$c, res$scheme), drop = TRUE),
                               function(d) diff(d$expected_info[order(-d$K)]) < 0)))
check(TEST, "every merge loses expected information", info_mono, "")

idx <- c("omega_c1", "omega_c2", "omega_t")
mono <- do.call(rbind, lapply(split(res, list(res$dgm, res$c, res$scheme), drop = TRUE), function(d) {
  d <- d[order(-d$K), ]
  data.frame(dgm = d$dgm[1], c = d$c[1], scheme = d$scheme[1],
             t(vapply(idx, function(v) sum(diff(d[[v]]) > 0), 0)))
}))
names(mono)[4:6] <- paste0("increases_", idx)
save_table(mono, "e3_monotonicity")
