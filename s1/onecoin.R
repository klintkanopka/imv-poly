# onecoin.R -- S1, Appendix C: how often a single coin for the multinomial
# likelihood has no solution. Replays E5 (s1/e5.R: same
# design, seeds and calls, so every draw and fit is the same) and records, for
# the test draw of each replication, the mean multinomial log-likelihood
# mean(log p_i,x_i) (probabilities clipped below at 1e-6, as omega_m in
# R/imv_poly.R) of the prevalence baseline, the fitted GRM and GPCM, and the
# generating model. A model is below the floor when that mean is at most
# -log 2: the coin equation has no solution and omega_m maps it to w = 0.5.
# The replayed IMVs are checked against report_v3/data/e5_replicates.rds.
#
# Usage: Rscript s1/onecoin.R [--cores 2]   (R_REPS=3 for a timing run)
# Writes report_v3/data/onecoin_replicates.rds and report_v3/tables/onecoin_floor.csv
# (share below the floor by DGM and b2, and over all b2).

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
setwd(ROOT)
source(file.path(ROOT, "s1", "common.R"))
args <- commandArgs(trailingOnly = TRUE)
cores <- if ("--cores" %in% args) as.integer(args[match("--cores", args) + 1]) else 2L
R <- R_DEFAULT; N <- N_DEFAULT
full_run <- !nzchar(Sys.getenv("R_REPS"))   # a timing run (R_REPS set) writes nothing
b2_grid <- seq(-0.5, 0.5, length.out = 21)
B1 <- -0.25
a_gpcm <- vapply(b2_grid, function(b2) {
  ig <- item_moments("grm", list(a = 1, b = sort(c(0, b2))))
  match_info_slope("gpcm", c(B1, b2), ig$info)
}, 0)

mean_ll <- function(x, P) mean(log(pmax(P[cbind(seq_along(x), x + 1L)], 1e-6)))
# as e5.R's one_rep, call for call, plus the log-likelihoods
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
  c(true_c1 = vt$omega_c1, true_t = vt$omega_t, cross_t = vx$omega_t,
    ll_baseline = mean_ll(x_te, matrix(base, N, K, byrow = TRUE)),
    ll_grm = mean_ll(x_te, P$grm), ll_gpcm = mean_ll(x_te, P$gpcm),
    ll_generating = mean_ll(x_te, oracle_prob(it, th_te)))
}
raw <- do.call(rbind, parallel::mclapply(seq_len(length(b2_grid) * 2), function(j) {
  gi <- (j - 1) %% length(b2_grid) + 1; dg <- c("grm", "gpcm")[(j - 1) %/% length(b2_grid) + 1]
  b2 <- b2_grid[gi]
  it <- if (dg == "grm") list(model = "grm", K = 3, a = 1, b = sort(c(0, b2)))
        else list(model = "gpcm", K = 3, a = a_gpcm[gi], b = c(B1, b2))
  set.seed(75000 + j)
  out <- t(vapply(1:R, function(r) one_rep(it), numeric(7)))
  data.frame(dgm = dg, b2 = b2, rep = 1:R, out)
}, mc.cores = cores))

# the replay must reproduce E5
e5 <- readRDS(file.path(DATA_DIR, "e5_replicates.rds"))
m <- merge(raw, e5[, c("dgm", "b2", "rep", "true_c1", "true_t", "cross_t")], by = c("dgm", "b2", "rep"), suffixes = c("", ".e5"))
dev <- max(abs(c(m$true_c1 - m$true_c1.e5, m$true_t - m$true_t.e5, m$cross_t - m$cross_t.e5)))
message(sprintf("replay against E5: %d of %d replications matched, max |difference| %.1e", nrow(m), nrow(raw), dev))
stopifnot(nrow(m) == nrow(raw), dev < 1e-10)

floor_ll <- -log(2)
raw$fitted_true_below <- ifelse(raw$dgm == "grm", raw$ll_grm, raw$ll_gpcm) <= floor_ll
for (v in c("baseline", "grm", "gpcm", "generating")) raw[[paste0(v, "_below")]] <- raw[[paste0("ll_", v)]] <= floor_ll
if (full_run) saveRDS(raw, file.path(DATA_DIR, "onecoin_replicates.rds"))
shares <- function(d) data.frame(reps = nrow(d), baseline_below = mean(d$baseline_below),
                                 fitted_true_below = mean(d$fitted_true_below), fitted_grm_below = mean(d$grm_below),
                                 fitted_gpcm_below = mean(d$gpcm_below), generating_below = mean(d$generating_below))
out <- rbind(do.call(rbind, lapply(split(raw, list(raw$dgm, raw$b2)), function(d) cbind(dgm = d$dgm[1], b2 = as.character(d$b2[1]), shares(d)))),
             do.call(rbind, lapply(split(raw, raw$dgm), function(d) cbind(dgm = d$dgm[1], b2 = "all", shares(d)))))
rownames(out) <- NULL
if (full_run) save_table(out, "onecoin_floor")
print(out[out$b2 == "all", ])
