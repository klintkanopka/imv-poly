# e2.R -- S1, E2: prevalence shift, on the package engine (experiments/e2.R
# with pkg_polytomous_imv(); designs and seeds unchanged). Feeds Figure 3 and
# Table S1.
#
# GRM items K in {3, 5, 7}, a = 1, span 2, centre c in C_GRID, and their
# matched GPCM items (E0). Oracle grid: the prevalence baseline comes from a
# first draw of N = 200,000 per item (the earlier single draw, same seed) and a
# second, independent draw of 200,000 is scored (scope, S1). Fitted check
# unchanged (separate training and test draws). The empirical overlay on two
# IRW tables is left out until S4 output exists (scope).

TEST <- "E2 prevalence"

item_pairs <- function(Ks, cs) {
  out <- list()
  for (K in Ks) for (cc in cs) out <- c(out, list(grm_item(K, cc), gpcm_item(K, cc)))
  out
}
items <- item_pairs(c(3, 5, 7), C_GRID)

oracle_rows <- parallel::mclapply(seq_along(items), function(i) {
  it <- items[[i]]
  set.seed(72000 + i)
  x_base <- sample_multinomial(oracle_prob(it, stats::rnorm(N_ORACLE)))
  th <- stats::rnorm(N_ORACLE)
  P <- oracle_prob(it, th)
  x <- sample_multinomial(P)
  base <- ctt(x_base, it$K)
  v <- pkg_polytomous_imv(x, base, P, it$K)
  # reference: dichotomous IMV of the correctly specified dichotomous model on
  # each threshold split I(x >= k + 1), which is the oracle threshold component
  ref <- vapply(0:(it$K - 2), function(k) {
    pkg_imv_bin(dichotomize(x, k + 1), sum(base[(k + 2):it$K]), rowSums(P[, (k + 2):it$K, drop = FALSE]))
  }, 0)
  list(item = data.frame(dgm = it$model, K = it$K, c = it$c,
                         freq = paste(sprintf("%.3f", ctt(x, it$K)), collapse = " / "),
                         omega_c1 = v$omega_c1, omega_c2 = v$omega_c2, omega_t = v$omega_t),
       comp = cbind(dgm = it$model, c = it$c, v$components),
       ref_diff = max(abs(ref - v$components$imv[v$components$component_type == "threshold"])))
}, mc.cores = N_CORES)
item_tab <- do.call(rbind, lapply(oracle_rows, `[[`, "item"))
comp <- do.call(rbind, lapply(oracle_rows, `[[`, "comp"))
comp$minority_prev <- pmin(comp$indicator_prev, 1 - comp$indicator_prev)
comp$adjacent <- ifelse(comp$component_type == "pair", comp$kp - comp$k == 1, NA)
ref_diff <- max(vapply(oracle_rows, `[[`, 0, "ref_diff"))
saveRDS(list(items = item_tab, components = comp), file.path(DATA_DIR, "e2_oracle.rds"))
save_table(comp, "e2_components")
check(TEST, "oracle threshold components equal the dichotomous IMV of the threshold split (reference)",
      ref_diff < 1e-12, sprintf("max |diff| %.1e", ref_diff))

item_tab$c1_minus_t <- item_tab$omega_c1 - item_tab$omega_t
item_tab$c2_minus_t <- item_tab$omega_c2 - item_tab$omega_t
save_table(item_tab, "e2_items")

# --- analysis 1: sign of omega_c - omega_t against c ----------------------------
sign_tab <- do.call(rbind, lapply(split(item_tab, list(item_tab$K, item_tab$c)), function(d) {
  g <- d[d$dgm == "grm", ]; p <- d[d$dgm == "gpcm", ]
  data.frame(K = g$K, c = g$c,
             grm_c1_minus_t = g$c1_minus_t, gpcm_c1_minus_t = p$c1_minus_t,
             grm_c2_minus_t = g$c2_minus_t, gpcm_c2_minus_t = p$c2_minus_t,
             region_c1 = if (sign(g$c1_minus_t) != sign(p$c1_minus_t)) "DGM-determined" else
               sprintf("same sign (%s)", if (g$c1_minus_t > 0) "c > t" else "t > c"),
             region_c2 = if (sign(g$c2_minus_t) != sign(p$c2_minus_t)) "DGM-determined" else
               sprintf("same sign (%s)", if (g$c2_minus_t > 0) "c > t" else "t > c"))
}))
sign_tab <- sign_tab[order(sign_tab$K, sign_tab$c), ]
rownames(sign_tab) <- NULL
save_table(sign_tab, "e2_sign_regions")

# fitted true model at c in {0, 1, 2}
R <- R_DEFAULT; N <- N_DEFAULT
fit_items <- item_pairs(c(3, 5, 7), c(0, 1, 2))
fitted <- do.call(rbind, parallel::mclapply(seq_along(fit_items), function(i) {
  it <- fit_items[[i]]
  set.seed(72500 + i)
  do.call(rbind, lapply(1:R, function(r) {
    th_tr <- stats::rnorm(N); th_te <- stats::rnorm(N)
    x_tr <- sample_multinomial(oracle_prob(it, th_tr)); x_te <- sample_multinomial(oracle_prob(it, th_te))
    f <- fit_true(it, x_tr, th_tr)
    v <- pkg_polytomous_imv(x_te, ctt(x_tr, it$K), predict(f, th_te), it$K)
    data.frame(dgm = it$model, K = it$K, c = it$c, rep = r, omega_c1 = v$omega_c1, omega_c2 = v$omega_c2,
               omega_t = v$omega_t)
  }))
}, mc.cores = N_CORES))
fitted$c1_minus_t <- fitted$omega_c1 - fitted$omega_t
fitted$c2_minus_t <- fitted$omega_c2 - fitted$omega_t
saveRDS(fitted, file.path(DATA_DIR, "e2_fitted_replicates.rds"))
fsum <- Reduce(function(a, b) merge(a, b, by = c("dgm", "K", "c")), lapply(
  c("omega_c1", "omega_c2", "omega_t", "c1_minus_t", "c2_minus_t"), function(v) {
    s <- mc_by(fitted, v, c("dgm", "K", "c"))[, c("dgm", "K", "c", "mean", "lo", "hi")]
    names(s)[4:6] <- paste0(v, c("", "_lo", "_hi")); s }))
fsum <- merge(fsum, item_tab[, c("dgm", "K", "c", "c1_minus_t", "c2_minus_t")], by = c("dgm", "K", "c"),
              suffixes = c("", "_oracle"))
fsum$sign_agrees_c1 <- sign(fsum$c1_minus_t) == sign(fsum$c1_minus_t_oracle)
fsum$sign_agrees_c2 <- sign(fsum$c2_minus_t) == sign(fsum$c2_minus_t_oracle)
fsum$c1_sign_resolved <- fsum$c1_minus_t_lo > 0 | fsum$c1_minus_t_hi < 0
fsum <- fsum[order(fsum$K, fsum$c, fsum$dgm), ]
save_table(fsum, "e2_fitted")
reps_done <- table(fitted$dgm, fitted$K, fitted$c)
check(TEST, "fitted check: every item has all replications", all(reps_done == R), sprintf("%d items x %d", length(fit_items), R))
check(TEST, "fitted true model reproduces the oracle sign of omega_c - omega_t",
      all(fsum$sign_agrees_c1 | !fsum$c1_sign_resolved),
      sprintf("c1 - t sign agrees in %d/%d cells (%d resolved by the MC interval); c2 - t agrees in %d/%d",
              sum(fsum$sign_agrees_c1), nrow(fsum), sum(fsum$c1_sign_resolved), sum(fsum$sign_agrees_c2), nrow(fsum)))

# --- analysis 2: components against prevalence --------------------------------
smooth_fit <- function(d) stats::loess(imv ~ minority_prev, data = d, span = 0.6, degree = 2)
grid_p <- function(d1, d2, n = 25) {
  lo <- max(min(d1$minority_prev), min(d2$minority_prev)); hi <- min(max(d1$minority_prev), max(d2$minority_prev))
  seq(lo, hi, length.out = n)
}
cw <- comp[comp$weight > 0, ]
gap_rows <- list()
for (ty in c("all", "pair", "threshold")) {
  sub <- if (ty == "all") cw else cw[cw$component_type == ty, ]
  dg <- sub[sub$dgm == "grm", ]; dp <- sub[sub$dgm == "gpcm", ]
  pg <- grid_p(dg, dp)
  fg <- stats::predict(smooth_fit(dg), data.frame(minority_prev = pg))
  fp <- stats::predict(smooth_fit(dp), data.frame(minority_prev = pg))
  gap_rows[[ty]] <- data.frame(components = ty, minority_prev = pg, grm_smooth = fg, gpcm_smooth = fp, gap = fg - fp)
}
save_table(do.call(rbind, gap_rows), "e2_component_gap")

# --- analysis 3: prevalence of the indicators entering each index (Proposition 5) ---
pooled <- smooth_fit(cw)
comp$imv_prev_only <- stats::predict(pooled, data.frame(minority_prev = comp$minority_prev))
dec <- do.call(rbind, lapply(split(comp, list(comp$dgm, comp$K, comp$c), drop = TRUE), function(d) {
  pr <- d[d$component_type == "pair" & d$weight > 0, ]; th <- d[d$component_type == "threshold" & d$weight > 0, ]
  wm <- function(z, v) sum(z$weight * z[[v]]) / sum(z$weight)
  data.frame(dgm = d$dgm[1], K = d$K[1], c = d$c[1],
             wmean_prev_pairs = wm(pr, "minority_prev"), wmean_prev_thresholds = wm(th, "minority_prev"),
             omega_c1 = wm(pr, "imv"), omega_t = wm(th, "imv"),
             omega_c1_prev_only = wm(pr, "imv_prev_only"), omega_t_prev_only = wm(th, "imv_prev_only"))
}))
dec$c1_minus_t <- dec$omega_c1 - dec$omega_t
dec$c1_minus_t_prev_only <- dec$omega_c1_prev_only - dec$omega_t_prev_only
dec$structural_part <- dec$c1_minus_t - dec$c1_minus_t_prev_only
dec$sign_explained_by_prev <- sign(dec$c1_minus_t) == sign(dec$c1_minus_t_prev_only)
dec$sign_rule <- sign(dec$wmean_prev_pairs - dec$wmean_prev_thresholds)
dec$sign_rule_agrees <- dec$sign_rule == sign(dec$c1_minus_t)
dec <- merge(dec, item_tab[, c("dgm", "K", "c", "omega_c2")], by = c("dgm", "K", "c"))
dec <- dec[order(dec$K, dec$c, dec$dgm), ]
rownames(dec) <- NULL
save_table(dec, "e2_decomposition")
check(TEST, "Proposition 5 rule (weighted minority prevalence, pairs vs thresholds) gives the sign of omega_c - omega_t",
      all(dec$sign_rule_agrees), sprintf("%d of %d items", sum(dec$sign_rule_agrees), nrow(dec)))
