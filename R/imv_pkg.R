# imv_pkg.R -- the imv package as the IMV engine of the final rerun.
# Every IMV is computed by imv 0.4.0 at commit
# ff9cb67 (imv_c(), imv_t(), imv.binary()) at its defaults; the helpers here
# only call it and reshape its output into the layout of R/imv_poly.R's
# polytomous_imv(), so that the Phase 1-5 scripts need few changes.
#
# Categories are integers 0..K-1, K is always passed, probability matrices are
# N x K with columns in category order (as in R/imv_poly.R).

IMV_VERSION <- "0.4.0"
IMV_SHA <- "ff9cb6779f74314fda54d385c085eabfa2ff36a5"

#' Load the pinned imv package and stop if another version is found.
#'
#' Inputs: root, the repository root. Locally the package is installed in
#' root/env/Rlib-local (prepended to the library path when it exists); on Torch
#' R_LIBS_USER points to the project library (hpc/rscript.sh). Output: the
#' package's version and commit, invisibly.
load_imv_pkg <- function(root) {
  lib <- file.path(root, "env", "Rlib-local")
  if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
  suppressPackageStartupMessages(library(imv))
  d <- utils::packageDescription("imv")
  if (!identical(d$Version, IMV_VERSION) || !identical(d$RemoteSha, IMV_SHA)) {
    stop(sprintf("imv %s at commit %s is required; found %s at %s (%s)", IMV_VERSION, IMV_SHA,
                 d$Version, if (is.null(d$RemoteSha)) "unknown commit" else d$RemoteSha,
                 dirname(dirname(attr(d, "file")))))
  }
  invisible(c(version = d$Version, sha = d$RemoteSha))
}

#' Clipping bound for every IMV: the package default (1e-4) unless IMV_SIGMA
#' is set, which only the clip-sensitivity gate G4 does (IMV_SIGMA=1e-6).
imv_sigma <- function() {
  s <- Sys.getenv("IMV_SIGMA")
  if (nzchar(s)) as.numeric(s) else eval(formals(imv::imv_c)$sigma)
}

#' Evaluate expr, muting the package's notices that a model scores below a
#' fair coin on some binary task (the package floors that task at w = 0.5, as
#' R/imv_core.R does) and its one-time deprecation warning for weights =
#' "legacy". Output: list(value, n_ood), n_ood counting the muted notices.
quiet_imv <- function(expr) {
  n_ood <- 0L
  value <- withCallingHandlers(expr, warning = function(w) {
    if (inherits(w, "imv_deprecated")) invokeRestart("muffleWarning")
    if (inherits(w, "imv_out_of_domain") || grepl("below -log\\(2\\)", conditionMessage(w))) {
      n_ood <<- n_ood + 1L
      invokeRestart("muffleWarning")
    }
  })
  list(value = value, n_ood = n_ood)
}

#' Dichotomous IMV with imv.binary(): NA when y is empty or constant, as
#' imv_bin() in R/imv_core.R (the package returns 0 there instead).
pkg_imv_bin <- function(y, p0, p1, sigma = imv_sigma()) {
  if (length(y) == 0 || all(y == y[1])) return(NA_real_)
  quiet_imv(imv::imv.binary(y, p0, p1, sigma = sigma))$value
}

#' Weighted mean over components with a defined IMV and positive weight.
wmean_defined <- function(v, w) {
  ok <- !is.na(v) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(w[ok] * v[ok]) / sum(w[ok])
}

#' Two-stage omega_c from imv_c()'s components (Appendix B, decision D8): pair
#' IMVs averaged within each category with the pair weights N_k N_k', then
#' categories averaged with weights N_k. Equals attr(omega_c(...), "two_stage")
#' of R/imv_poly.R.
two_stage_c <- function(comp, Nk) {
  om_k <- vapply(seq_along(Nk) - 1L, function(k) {
    sel <- comp$k == k | comp$kp == k
    wmean_defined(comp$omega[sel], comp$weight[sel])
  }, 0)
  wmean_defined(om_k, ifelse(is.na(om_k), 0, Nk))
}

#' All polytomous IMVs of one item with the package (tier 3 of the scope).
#'
#' Inputs: x coded 0..K-1; P0, P1 baseline and enhanced probabilities (N x K
#' matrices or length-K vectors); K; sigma. Output: the list of
#' polytomous_imv() in R/imv_poly.R, from imv_c() and imv_t() at their
#' defaults: omega_c1 (imv_c), omega_c2 (two-stage, from its components),
#' omega_t (imv_t), omega_t_pairs (the cut IMVs under weights N_<=k (N -
#' N_<=k), from imv_t's components), components (one row per pair and cut:
#' component_type, k, kp, indicator_prev, weight, imv, K; a task with no
#' defined IMV gets weight 0) and n_ood (muted below-coin notices).
pkg_polytomous_imv <- function(x, P0, P1, K, sigma = imv_sigma()) {
  oc <- quiet_imv(imv::imv_c(x, P0, P1, K = K, sigma = sigma))
  ot <- quiet_imv(imv::imv_t(x, P0, P1, K = K, sigma = sigma))
  cc <- attr(oc$value, "components"); tc <- attr(ot$value, "components")
  cc$weight[is.na(cc$omega)] <- 0
  tc$weight[is.na(tc$omega)] <- 0
  Nk <- as.numeric(tabulate(as.integer(x) + 1L, nbins = K)); N <- sum(Nk)
  n_lo <- cumsum(Nk)[tc$k + 1]
  comp <- rbind(
    data.frame(component_type = "pair", k = cc$k, kp = cc$kp,
               indicator_prev = Nk[cc$k + 1] / (Nk[cc$k + 1] + Nk[cc$kp + 1]),
               weight = cc$weight, imv = cc$omega),
    data.frame(component_type = "threshold", k = tc$k, kp = NA_integer_,
               indicator_prev = n_lo / N, weight = tc$weight, imv = tc$omega))
  comp$K <- K
  list(omega_c1 = as.numeric(oc$value), omega_c2 = two_stage_c(cc, Nk),
       omega_t = as.numeric(ot$value), omega_t_pairs = wmean_defined(tc$omega, n_lo * (N - n_lo)),
       components = comp, n_ood = oc$n_ood + ot$n_ood)
}

#' The count-based (draft) indices with weights = "legacy": omega_c two-stage
#' with pair weights N_k + N_k' then category weights N_k, omega_t with cut
#' weights N_k. Output: c(omega_c_legacy, omega_t_legacy).
pkg_legacy_imv <- function(x, P0, P1, K, sigma = imv_sigma()) {
  c(omega_c_legacy = as.numeric(quiet_imv(imv::imv_c(x, P0, P1, K = K, sigma = sigma, weights = "legacy"))$value),
    omega_t_legacy = as.numeric(quiet_imv(imv::imv_t(x, P0, P1, K = K, sigma = sigma, weights = "legacy"))$value))
}
