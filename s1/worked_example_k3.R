# worked_example_k3.R -- the K = 3 worked example of Section 2.1: one GRM item
# (a = 1, thresholds -1 and 1, theta ~ N(0, 1)) taken from its five binary
# tasks to omega_t and omega_c by hand, under the oracle protocol of Section 3.
#
# Usage: Rscript s1/worked_example_k3.R
# The item is E2's first item and the draws use E2's seed (72001), so the
# indices equal the GRM, K = 3, c = 0 row of Table A1. Every task IMV is the
# dichotomous IMV, imv.binary(), of that task's indicator; the weighted
# averages of Eqs. (10) and (11) are then checked against imv_t() and imv_c().
# A further 20 two-draw samples (seeds 91001-91020) give the Monte Carlo SD.
# Writes report_v3/tables/worked_example_k3.csv (one row per category, task
# and index) and worked_example_k3.tex (a draft table for the box).

ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(ROOT, "R", "simulators.R"))
source(file.path(ROOT, "R", "imv_pkg.R"))
load_imv_pkg(ROOT)
N <- 200000
K <- 3
b <- c(-1, 1)

# Two independent draws: the first gives the prevalence baseline, the second is scored.
two_draws <- function(seed) {
  set.seed(seed)
  x_base <- sample_multinomial(prob_grm(stats::rnorm(N), 1, b))
  th <- stats::rnorm(N)
  P <- prob_grm(th, 1, b)
  list(base = tabulate(x_base + 1L, K) / N, P = P, x = sample_multinomial(P))
}

worked <- function(d) {
  x <- d$x; P <- d$P; base <- d$base
  Nk <- as.numeric(tabulate(x + 1L, K)); n_lo <- cumsum(Nk)   # numeric: products of counts overflow integers
  # threshold tasks, Eq. (8): predict I(x <= k) from the cumulative probability
  thr <- do.call(rbind, lapply(0:(K - 2), function(k) {
    y <- as.integer(x <= k)
    data.frame(task = sprintf("threshold %d", k), type = "threshold", k = k, kp = NA, n = N, prevalence = mean(y),
               imv = pkg_imv_bin(y, sum(base[1:(k + 1)]), rowSums(P[, 1:(k + 1), drop = FALSE])),
               weight = n_lo[k + 1] * (N - n_lo[k + 1]) * (Nk[k + 1] + Nk[k + 2]) / N)
  }))
  # pair tasks, Eq. (9): among responses in {k, k'}, predict I(x = k) from p_k / (p_k + p_k')
  pr <- do.call(rbind, lapply(utils::combn(0:(K - 1), 2, simplify = FALSE), function(kk) {
    s <- x %in% kk; y <- as.integer(x[s] == kk[1])
    data.frame(task = sprintf("pair {%d,%d}", kk[1], kk[2]), type = "pair", k = kk[1], kp = kk[2], n = sum(s),
               prevalence = mean(y),
               imv = pkg_imv_bin(y, base[kk[1] + 1] / sum(base[kk + 1]), P[s, kk[1] + 1] / rowSums(P[s, kk + 1])),
               weight = Nk[kk[1] + 1] * Nk[kk[2] + 1])
  }))
  tasks <- rbind(thr, pr)
  tasks$weight_share <- stats::ave(tasks$weight, tasks$type, FUN = function(w) w / sum(w))
  hand <- c(omega_t = sum(thr$weight * thr$imv) / sum(thr$weight), omega_c = sum(pr$weight * pr$imv) / sum(pr$weight))
  pkg <- c(omega_t = as.numeric(quiet_imv(imv::imv_t(x, base, P, K = K))$value),
           omega_c = as.numeric(quiet_imv(imv::imv_c(x, base, P, K = K))$value))
  list(Nk = Nk, tasks = tasks, hand = hand, pkg = pkg)
}

w <- worked(two_draws(72001))
reps <- t(vapply(91000 + 1:20, function(s) worked(two_draws(s))$hand, c(omega_t = 0, omega_c = 0)))
mc_sd <- apply(reps, 2, stats::sd)

na <- NA_real_
out <- rbind(
  data.frame(task = sprintf("category %d", 0:(K - 1)), type = "category", k = 0:(K - 1), kp = NA, n = w$Nk,
             prevalence = w$Nk / N, imv = na, weight = na, weight_share = na, package = na, mc_mean = na, mc_sd = na),
  cbind(w$tasks, package = na, mc_mean = na, mc_sd = na),
  data.frame(task = c("omega_t", "omega_c"), type = "index", k = NA, kp = NA, n = N, prevalence = na,
             imv = w$hand, weight = na, weight_share = na, package = w$pkg, mc_mean = colMeans(reps), mc_sd = mc_sd))
out$seed <- 72001; out$mc_reps <- 20; out$imv_version <- IMV_VERSION; out$imv_sha <- IMV_SHA
utils::write.csv(out, file.path(ROOT, "report_v3", "tables", "worked_example_k3.csv"), row.names = FALSE)

# gates: hand aggregation equals the package; the indices match Table A1 (E2's printed values)
gap <- max(abs(w$hand - w$pkg))
a1 <- utils::read.csv(file.path(ROOT, "report_v3", "tables", "e2_items.csv"), stringsAsFactors = FALSE)
a1 <- a1[a1$dgm == "grm" & a1$K == 3 & a1$c == 0, ]
cat(sprintf("hand vs package: max |diff| = %.2e (gate < 1e-10: %s)\n", gap, if (gap < 1e-10) "PASS" else "FAIL"))
cat(sprintf("omega_t %.6f (Table A1 %.6f), omega_c %.6f (Table A1 %.6f)\n", w$hand[["omega_t"]], a1$omega_t, w$hand[["omega_c"]], a1$omega_c1))
cat(sprintf("20 further samples: omega_t %.4f (MC SD %.4f), omega_c %.4f (MC SD %.4f)\n",
            mean(reps[, 1]), mc_sd[1], mean(reps[, 2]), mc_sd[2]))

# draft table for the box: proportions to three decimals, weights as shares
f3 <- function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = 3))
tk <- w$tasks
rows <- c(sprintf("Categories & \\multicolumn{4}{l}{$N_0, N_1, N_2 = %s$ (proportions %s)} \\\\",
                  paste(formatC(w$Nk, format = "d", big.mark = "{,}"), collapse = ", "), paste(f3(w$Nk / N), collapse = ", ")),
          "\\midrule",
          sprintf("%s & %s & %s & %s & %s \\\\", sub("threshold (\\d)", "Threshold $k = \\1$", sub("pair \\{(\\d),(\\d)\\}", "Pair $\\\\{\\1, \\2\\\\}$", tk$task)),
                  formatC(tk$n, format = "d", big.mark = "{,}"), f3(tk$prevalence), f3(tk$imv), f3(tk$weight_share)),
          "\\midrule",
          sprintf("$\\ot$ & & & %s & \\\\", f3(w$hand[["omega_t"]])),
          sprintf("$\\oc$ & & & %s & \\\\", f3(w$hand[["omega_c"]])))
writeLines(c("\\begin{tabular}{lrrrr}", "\\toprule",
             "Task & Responses & Prevalence & IMV & Weight share \\\\", "\\midrule",
             rows[1:2], rows[3:4], "\\midrule", rows[5:7], rows[8:10], "\\bottomrule", "\\end{tabular}"),
           file.path(ROOT, "report_v3", "tables", "worked_example_k3.tex"))
