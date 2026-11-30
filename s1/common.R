# common.R -- shared setup for study S1 of the final rerun (single-item
# properties): the Phase 1-2
# experiments and the Phase 0 collapse study on the imv package engine.
#
# Sourced by s1/run_s1.R. Adapted from experiments/common.R: the designs,
# items and seeds are unchanged; every IMV comes from imv_c(), imv_t() and
# imv.binary() of imv 0.4.0 (R/imv_pkg.R). Output goes to report_v3/
# (IMV_REPORT_DIR overrides; gate G4 writes report_v3/clip_1e-6/).

suppressPackageStartupMessages({
  library(ggplot2)
})
for (f in c("imv_core.R", "imv_poly.R", "simulators.R", "information.R", "imv_pkg.R")) {
  source(file.path(ROOT, "R", f))
}
source(file.path(ROOT, "tests", "helpers.R"))
source(file.path(ROOT, "s1", "collapse_lib.R"))
IMV_PKG <- load_imv_pkg(ROOT)
SIGMA <- imv_sigma()

REPORT_DIR <- Sys.getenv("IMV_REPORT_DIR", file.path(ROOT, "report_v3"))
TAB_DIR <- file.path(REPORT_DIR, "tables")
DATA_DIR <- file.path(REPORT_DIR, "data")
for (d in c(TAB_DIR, DATA_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
N_CORES <- max(1L, parallel::detectCores() - 1L)

# defaults (unchanged from Phases 1 and 2)
N_DEFAULT <- 2000
R_DEFAULT <- as.integer(Sys.getenv("R_REPS", "500"))   # override only for dry runs
N_ORACLE <- 200000
SPAN <- 2
C_GRID <- c(0, 0.5, 1.0, 1.5, 2.0, 2.5)

#' GRM item of the E0/E2 family: a = 1, K - 1 thresholds evenly spaced with
#' span s centred at c.
grm_item <- function(K, c = 0, s = SPAN) {
  list(model = "grm", K = K, c = c, a = 1, b = c + seq(-s / 2, s / 2, length.out = K - 1))
}

#' Matched GPCM items of E0, read from its cache, copied unchanged from
#' report/data/e0_matches.rds to report_v3/inputs/ (E0 stands).
E0_MATCHES <- readRDS(file.path(ROOT, "report_v3", "inputs", "e0_matches.rds"))
gpcm_item <- function(K, c = 0) {
  m <- E0_MATCHES[[sprintf("K%d_c%.2f", K, c)]]
  if (is.null(m)) stop(sprintf("no E0 match for K = %d, c = %.2f", K, c))
  m
}

#' Oracle category probabilities of an item.
oracle_prob <- function(it, theta) {
  switch(it$model,
         grm = prob_grm(theta, it$a, it$b),
         gpcm = prob_gpcm(theta, it$a, it$b))
}

#' Fit the item's own model family by ML with theta known, slope estimated.
fit_true <- function(it, x, theta, slope = "positive") {
  fit_known_theta(x, theta, it$model, fix_a = FALSE, K = it$K, slope = slope)
}

#' Prevalence vector (CTT baseline) of x over 0..K-1.
ctt <- function(x, K) tabulate(x + 1L, K) / length(x)

#' MC summary by group: data frame d, value column v, grouping columns g.
mc_by <- function(d, v, g) {
  sp <- split(d, d[g], drop = TRUE)
  do.call(rbind, lapply(sp, function(s) {
    m <- mc_summary(s[[v]])
    cbind(s[1, g, drop = FALSE], t(m), sd = stats::sd(s[[v]], na.rm = TRUE))
  }))
}

#' Linear-interpolated zero crossings of y along x.
zero_crossings <- function(x, y) {
  o <- order(x); x <- x[o]; y <- y[o]
  j <- which(diff(sign(y)) != 0)
  x[j] - y[j] * (x[j + 1] - x[j]) / (y[j + 1] - y[j])
}

#' Weighted mean minority prevalence of the pair and the threshold indicators
#' of one item (Proposition 5), from a component table (component_type,
#' indicator_prev, weight). Output: c(pairs, thresholds).
weighted_prevalence <- function(comp) {
  mp <- pmin(comp$indicator_prev, 1 - comp$indicator_prev)
  w <- function(type) {
    s <- comp$component_type == type & comp$weight > 0
    sum(comp$weight[s] * mp[s]) / sum(comp$weight[s])
  }
  c(pairs = w("pair"), thresholds = w("threshold"))
}
