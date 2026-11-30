# common.R -- shared definitions of study S8 (ability estimates under the GRM
# and GPCM). Sourced by s8/irw_tables.R (Stage 1) and
# s8/sim_worker.R (Stage 2) after s6/common.R and R/multi_item.R, which give
# fit_mirt (Section 2.3) and s6_posterior (the EAP grid).

S8_NCYCLES <- 2000
S8_TOL <- 1e-6

#' EAP estimates and posterior SDs from mirt::fscores at its defaults.
s8_score <- function(m) {
  f <- mirt::fscores(m, method = "EAP", full.scores.SE = TRUE)
  if (any(!is.finite(f))) stop("non-finite EAP")
  f
}

#' Fit one model to all of the data as in Section 2.3 and score every
#' respondent. fit_mirt refits with nlminb on a non-finite likelihood; a fit
#' that cannot be scored is also refit with nlminb. Gate: the fitted prior is
#' N(0, 1) and the EAP and SD equal the posterior mean and SD on 121 points
#' over [-6, 6] (s6_posterior), within S8_TOL.
#' Output: list(eap, sd, gate (one row), fit (one row)).
s8_fit_score <- function(X, type) {
  f <- fit_mirt(X, type, S8_NCYCLES)
  sc <- if (f$ok) tryCatch(s8_score(f$model), error = function(e) e) else simpleError(f$error)
  f$refit_unscored <- FALSE
  if (inherits(sc, "error") && f$ok) {
    m <- tryCatch(mirt::mirt(X, 1, itemtype = type, verbose = FALSE, optimizer = "nlminb",
                             technical = list(NCYCLES = S8_NCYCLES)), error = function(e) e)
    if (!inherits(m, "error")) {
      f$model <- m; f$refit_unscored <- TRUE
      f$converged <- isTRUE(mirt::extract.mirt(m, "converged")); f$iterations <- mirt::extract.mirt(m, "iterations")
      sc <- tryCatch(s8_score(m), error = function(e) e)
    }
  }
  if (inherits(sc, "error")) stop(type, ": ", conditionMessage(sc))
  post <- s6_posterior(f$model, X)
  gp <- mirt::coef(f$model, simplify = TRUE)
  gate <- data.frame(model = type, prior_mean = gp$means[[1]], prior_var = gp$cov[1, 1],
                     max_eap_diff = max(abs(sc[, 1] - post$mean)), max_sd_diff = max(abs(sc[, 2] - post$sd)))
  gate$pass <- abs(gate$prior_mean) < S8_TOL & abs(gate$prior_var - 1) < S8_TOL & gate$max_eap_diff < S8_TOL & gate$max_sd_diff < S8_TOL
  list(eap = sc[, 1], sd = sc[, 2], gate = gate,
       fit = data.frame(model = type, converged = f$converged, iterations = f$iterations, refit_nlminb = any(grepl("nlminb", f$warnings)),
                        refit_unscored = f$refit_unscored, logLik = mirt::extract.mirt(f$model, "logLik"), seconds = f$seconds))
}

#' Decile of each value, cut at the sample deciles (ties fall in the same decile).
s8_decile <- function(x) findInterval(x, stats::quantile(x, (1:9) / 10), left.open = TRUE)

#' Agreement of two sets of estimates: e has columns
#' eap_grm, sd_grm, eap_gpcm, sd_gpcm. std_diff divides by the posterior SD
#' averaged over both models and all respondents.
s8_agree <- function(e) {
  d <- abs(e$eap_grm - e$eap_gpcm)
  c(pearson = stats::cor(e$eap_grm, e$eap_gpcm), spearman = stats::cor(e$eap_grm, e$eap_gpcm, method = "spearman"),
    std_diff = mean(d) / mean(c(e$sd_grm, e$sd_gpcm)), decile_move = mean(s8_decile(e$eap_grm) != s8_decile(e$eap_gpcm)),
    precision_ratio = mean(e$sd_gpcm) / mean(e$sd_grm))
}
