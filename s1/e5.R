# e5.R -- S1, E5: information-matched GRM versus GPCM scan, on the package
# engine (experiments/e5.R with pkg_polytomous_imv() and pkg_imv_bin(); design
# and seeds unchanged). Feeds both panels of Figure 2 (the Phase 0 scan with
# fixed slopes is retired from the figure) and the sign-rule table.
#
# K = 3. GRM DGM: a = 1, thresholds sort(0, b2). GPCM DGM: steps (-0.25, b2)
# with the slope chosen so that its expected information equals that of the
# GRM item at the same b2. Fits with theta known: GRM and GPCM (slope
# estimated), 2PLs on I(x >= 1) and I(x >= 2). N = 2,000 train and test, 500
# replications.
#
# Sign rule (Proposition 5), at each of the 42 (DGM, b2) grid points: the
# weighted mean minority prevalence min(p, 1 - p) of the pair indicators
# (weights N_k N_k') against that of the threshold indicators (weights
# N_<=k (N - N_<=k)(N_k + N_k+1) / N); the rule predicts omega_c > omega_t when
# the pairs' is the larger. It is evaluated on the population category
# probabilities of the item and, per replication, on the test draw's counts,
# and compared with the sign of mean(omega_c - omega_t) for CTT -> true model.

TEST <- "E5 matched scan"
R <- R_DEFAULT; N <- N_DEFAULT
b2_grid <- seq(-0.5, 0.5, length.out = 21)
B1 <- -0.25

design <- do.call(rbind, lapply(b2_grid, function(b2) {
  ig <- item_moments("grm", list(a = 1, b = sort(c(0, b2))))
  a <- match_info_slope("gpcm", c(B1, b2), ig$info)
  ip <- item_moments("gpcm", list(a = a, b = c(B1, b2)))
  data.frame(b2 = b2, info = ig$info, a_gpcm = a, info_gpcm = ip$info,
             freq_grm = paste(sprintf("%.3f", ig$freq), collapse = " / "),
             freq_gpcm = paste(sprintf("%.3f", ip$freq), collapse = " / "),
             gpcm_steps_disordered = b2 < B1)
}))
save_table(design, "e5_design")
check(TEST, "GPCM slope matches GRM expected information at every b2",
      max(abs(design$info_gpcm / design$info - 1)) < 1e-8,
      sprintf("max relative diff %.1e; a* from %.3f to %.3f", max(abs(design$info_gpcm / design$info - 1)),
              min(design$a_gpcm), max(design$a_gpcm)))

one_rep <- function(it) {
  K <- 3
  th_tr <- stats::rnorm(N); th_te <- stats::rnorm(N)
  x_tr <- sample_multinomial(oracle_prob(it, th_tr)); x_te <- sample_multinomial(oracle_prob(it, th_te))
  base <- ctt(x_tr, K)
  P <- list(grm = predict(fit_known_theta(x_tr, th_tr, "grm", FALSE, K), th_te),
            gpcm = predict(fit_known_theta(x_tr, th_tr, "gpcm", FALSE, K), th_te))
  true <- it$model; wrong <- setdiff(names(P), true)
  vt <- pkg_polytomous_imv(x_te, base, P[[true]], K)
  vw <- pkg_polytomous_imv(x_te, base, P[[wrong]], K)
  vx <- pkg_polytomous_imv(x_te, P[[wrong]], P[[true]], K)
  om <- vapply(1:2, function(cut) {
    f <- fit_known_theta(dichotomize(x_tr, cut), th_tr, "1pl", fix_a = FALSE)
    pkg_imv_bin(dichotomize(x_te, cut), mean(dichotomize(x_tr, cut)), predict(f, th_te)[, 2])
  }, 0)
  wp <- weighted_prevalence(vt$components)
  c(true_c1 = vt$omega_c1, true_c2 = vt$omega_c2, true_t = vt$omega_t,
    wrong_c1 = vw$omega_c1, wrong_c2 = vw$omega_c2, wrong_t = vw$omega_t,
    cross_c1 = vx$omega_c1, cross_c2 = vx$omega_c2, cross_t = vx$omega_t,
    omega_01 = om[1], omega_02 = om[2], wprev_pairs = wp[["pairs"]], wprev_thresholds = wp[["thresholds"]])
}
raw <- do.call(rbind, parallel::mclapply(seq_len(nrow(design) * 2), function(j) {
  gi <- (j - 1) %% nrow(design) + 1; dg <- c("grm", "gpcm")[(j - 1) %/% nrow(design) + 1]
  b2 <- design$b2[gi]
  it <- if (dg == "grm") list(model = "grm", K = 3, a = 1, b = sort(c(0, b2)))
        else list(model = "gpcm", K = 3, a = design$a_gpcm[gi], b = c(B1, b2))
  set.seed(75000 + j)
  out <- t(vapply(1:R, function(r) one_rep(it), numeric(13)))
  data.frame(dgm = dg, b2 = b2, rep = 1:R, out)
}, mc.cores = N_CORES))
raw$true_c1_minus_t <- raw$true_c1 - raw$true_t
raw$true_c2_minus_t <- raw$true_c2 - raw$true_t
saveRDS(raw, file.path(DATA_DIR, "e5_replicates.rds"))

vars <- c("true_c1", "true_c2", "true_t", "cross_c1", "cross_c2", "cross_t", "omega_01", "omega_02",
          "wrong_c1", "wrong_t", "true_c1_minus_t", "true_c2_minus_t")
summ <- do.call(rbind, lapply(vars, function(v) {
  s <- mc_by(raw, v, c("dgm", "b2"))
  data.frame(s[, c("dgm", "b2")], quantity = v, mean = s$mean, lo = s$lo, hi = s$hi)
}))
rownames(summ) <- NULL
save_table(summ, "e5_summary")
cells <- table(raw$dgm, raw$b2)
check(TEST, "all 42 (DGM, b2) cells have all replications", length(cells) == 42 && all(cells == R),
      sprintf("%d cells, %d to %d replications", length(cells), min(cells), max(cells)))

cr <- do.call(rbind, lapply(c("grm", "gpcm"), function(dg) do.call(rbind, lapply(c("true_c1_minus_t", "true_c2_minus_t"), function(v) {
  s <- summ[summ$dgm == dg & summ$quantity == v, ]
  z <- zero_crossings(s$b2, s$mean)
  data.frame(scan = "E5 (information matched, N = 2,000)", dgm = dg, quantity = v,
             crossings = if (length(z)) paste(sprintf("%.3f", z), collapse = ", ") else "none")
}))))
save_table(cr, "e5_crossings")

# --- sign rule (Proposition 5) at the 42 grid points ------------------------------------
pop_prev <- function(p) {
  K <- length(p); pr <- utils::combn(K, 2) - 1L
  n_lo <- cumsum(p)[seq_len(K - 1)]
  comp <- rbind(
    data.frame(component_type = "pair", indicator_prev = p[pr[1, ] + 1] / (p[pr[1, ] + 1] + p[pr[2, ] + 1]),
               weight = p[pr[1, ] + 1] * p[pr[2, ] + 1]),
    data.frame(component_type = "threshold", indicator_prev = n_lo,
               weight = n_lo * (1 - n_lo) * (p[-K] + p[-1])))
  comp$indicator_prev[!is.finite(comp$indicator_prev)] <- 0.5
  weighted_prevalence(comp)
}
sr <- do.call(rbind, lapply(seq_len(nrow(design) * 2), function(j) {
  gi <- (j - 1) %% nrow(design) + 1; dg <- c("grm", "gpcm")[(j - 1) %/% nrow(design) + 1]
  b2 <- design$b2[gi]
  p <- if (dg == "grm") item_moments("grm", list(a = 1, b = sort(c(0, b2))))$freq
       else item_moments("gpcm", list(a = design$a_gpcm[gi], b = c(B1, b2)))$freq
  wp <- pop_prev(p)
  d <- raw[raw$dgm == dg & raw$b2 == b2, ]
  s <- mc_summary(d$true_c1_minus_t)
  pred <- sign(round(wp[["pairs"]] - wp[["thresholds"]], 12))
  obs <- if (s[["lo"]] > 0) 1 else if (s[["hi"]] < 0) -1 else 0
  data.frame(dgm = dg, b2 = b2, freq = paste(sprintf("%.4f", p), collapse = " / "),
             wprev_pairs = wp[["pairs"]], wprev_thresholds = wp[["thresholds"]],
             predicted = c("t > c", "tie", "c > t")[pred + 2],
             mean_c1_minus_t = s[["mean"]], lo = s[["lo"]], hi = s[["hi"]],
             observed = c("t > c", "not resolved", "c > t")[obs + 2],
             agrees = pred != 0 && obs != 0 && pred == obs,
             reps_rule_agrees = mean(sign(d$wprev_pairs - d$wprev_thresholds) == sign(d$true_c1_minus_t)))
}))
save_table(sr, "e5_sign_rule")
decided <- sr$predicted != "tie" & sr$observed != "not resolved"
check(TEST, "Proposition 5 rule gives the sign of omega_c - omega_t at the E5 grid points",
      all(sr$agrees[decided]),
      sprintf("agrees at %d of 42 points; %d ties of the rule, %d unresolved signs; per-replication agreement %.3f to %.3f",
              sum(sr$agrees), sum(sr$predicted == "tie"), sum(sr$observed == "not resolved"),
              min(sr$reps_rule_agrees), max(sr$reps_rule_agrees)))
