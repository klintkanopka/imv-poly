# e4.R -- S1, E4: sample size, on the package engine (experiments/e4.R with
# pkg_polytomous_imv() and pkg_imv_bin(); design and seeds unchanged). Feeds
# Figure S1.
#
# GRM K = 5 (a = 1, span 2) at c = 0 and c = 1.5, matched GPCM at c = 0.
# N in {100, ..., 20,000} for both training and test draws, 1,000
# replications. Conditions: (a) oracle enhanced model (only the CTT baseline
# is estimated), (b) fitted true model (slope estimated). Dichotomous
# reference: the split I(x >= 2), scored with the oracle cumulative
# probability in (a) and with a fitted 2PL (slope estimated) in (b).

TEST <- "E4 sample size"
R <- 2L * R_DEFAULT                     # 1,000 at the default
N_GRID <- c(100, 250, 500, 1000, 2500, 5000, 20000)
CUT <- 2

items <- list(grm_c0 = grm_item(5, 0), grm_c1.5 = grm_item(5, 1.5), gpcm_c0 = gpcm_item(5, 0))
one_rep <- function(it, N) {
  K <- it$K
  th_tr <- stats::rnorm(N); th_te <- stats::rnorm(N)
  x_tr <- sample_multinomial(oracle_prob(it, th_tr))
  P_te <- oracle_prob(it, th_te); x_te <- sample_multinomial(P_te)
  base <- ctt(x_tr, K)
  y_tr <- dichotomize(x_tr, CUT); y_te <- dichotomize(x_te, CUT)
  vo <- pkg_polytomous_imv(x_te, base, P_te, K)
  ro <- pkg_imv_bin(y_te, mean(y_tr), rowSums(P_te[, (CUT + 1):K, drop = FALSE]))
  f <- fit_true(it, x_tr, th_tr)
  vf <- pkg_polytomous_imv(x_te, base, predict(f, th_te), K)
  f2 <- fit_known_theta(y_tr, th_tr, "1pl", fix_a = FALSE)
  rf <- pkg_imv_bin(y_te, mean(y_tr), predict(f2, th_te)[, 2])
  c(o_c1 = vo$omega_c1, o_c2 = vo$omega_c2, o_t = vo$omega_t, o_ref = ro,
    f_c1 = vf$omega_c1, f_c2 = vf$omega_c2, f_t = vf$omega_t, f_ref = rf,
    empty_train = sum(base == 0), empty_test = sum(tabulate(x_te + 1, K) == 0), conv = f$convergence + f2$convergence)
}

raw <- do.call(rbind, lapply(names(items), function(nm) {
  do.call(rbind, lapply(seq_along(N_GRID), function(ni) {
    N <- N_GRID[ni]
    reps <- parallel::mclapply(1:R, function(r) {
      set.seed(740000 + 100000 * match(nm, names(items)) + 10000 * ni + r)
      one_rep(items[[nm]], N)
    }, mc.cores = N_CORES)
    data.frame(item = nm, N = N, rep = 1:R, do.call(rbind, reps))
  }))
}))
saveRDS(raw, file.path(DATA_DIR, "e4_replicates.rds"))

long <- do.call(rbind, lapply(c("c1", "c2", "t", "ref"), function(v) rbind(
  data.frame(raw[, c("item", "N", "rep")], condition = "oracle", index = v, value = raw[[paste0("o_", v)]]),
  data.frame(raw[, c("item", "N", "rep")], condition = "fitted", index = v, value = raw[[paste0("f_", v)]]))))
long$index <- factor(long$index, c("c1", "c2", "t", "ref"),
                     c("omega_c(1)", "omega_c(2)", "omega_t", "dichotomous ref (x >= 2)"))
summ <- do.call(rbind, lapply(split(long, list(long$item, long$N, long$condition, long$index), drop = TRUE), function(d) {
  data.frame(item = d$item[1], N = d$N[1], condition = d$condition[1], index = d$index[1],
             mean = mean(d$value), sd = stats::sd(d$value), q025 = unname(stats::quantile(d$value, 0.025)),
             q975 = unname(stats::quantile(d$value, 0.975)), mc_se = stats::sd(d$value) / sqrt(nrow(d)),
             frac_negative = mean(d$value < 0))
}))
ref <- summ[summ$N == max(N_GRID) & summ$condition == "oracle", c("item", "index", "mean")]
names(ref)[3] <- "ref_value"
summ <- merge(summ, ref, by = c("item", "index"))
summ$bias <- summ$mean - summ$ref_value
summ$rel_bias <- summ$bias / summ$ref_value
summ$rel_sd <- summ$sd / summ$ref_value
summ <- summ[order(summ$item, summ$condition, summ$index, summ$N), ]
rownames(summ) <- NULL
save_table(summ, "e4_summary")

sd_slope <- do.call(rbind, lapply(split(summ, list(summ$item, summ$condition, summ$index), drop = TRUE), function(d) {
  data.frame(item = d$item[1], condition = d$condition[1], index = d$index[1],
             log_sd_slope = unname(stats::coef(stats::lm(log(d$sd) ~ log(d$N)))[2]),
             rel_bias_N100 = d$rel_bias[d$N == 100], rel_bias_N500 = d$rel_bias[d$N == 500],
             rel_sd_N100 = d$rel_sd[d$N == 100], rel_sd_N2500 = d$rel_sd[d$N == 2500])
}))
rownames(sd_slope) <- NULL
save_table(sd_slope, "e4_scaling")
emp <- aggregate(cbind(empty_train > 0, empty_test > 0, conv != 0) ~ item + N, raw, mean)
names(emp)[3:5] <- c("frac_reps_empty_train_cat", "frac_reps_empty_test_cat", "frac_nonconverged")
save_table(emp, "e4_empty_categories")
reps_done <- table(raw$item, raw$N)
check(TEST, "every (item, N) cell has all replications", all(reps_done == R), sprintf("%d cells x %d", length(reps_done), R))
check(TEST, "no missing index values", !anyNA(long$value), sprintf("%d NA of %d", sum(is.na(long$value)), nrow(long)))
