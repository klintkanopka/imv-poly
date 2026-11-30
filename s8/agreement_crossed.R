# agreement_crossed.R -- S8 (local, no refits): from the fully
# crossed Stage 2b run on all 96 S2 cells,
#   1. agreement between the GRM and GPCM ability estimates (Pearson and
#      Spearman correlation of the two EAPs): by generating model x K x profile,
#      margins and regression, as collect_truth.R does for the difference
#   2. the generating model's advantage in correlation with true theta on a
#      ratio scale: skewed / symmetric at each K, K = 7 / K = 3 at each profile,
#      and the 96-cell regression on log(advantage) with and without K x profile
#   4. rank correlations of the S2 predictive difference IMV(M-bar, M*) on
#      omega_t and omega_c with (a) the advantage and (b) 1 - between-model r:
#      all 96 cells, within each K x profile group, and after removing the
#      means of each generating model x K x profile group
# Only correlations are used (no RMSE, standardized difference or SD ratio).
#
# Usage: Rscript s8/agreement_crossed.R
# Inputs: report_v3/tables/s8_ability_truth_crossed_cells.csv (s8/collect_truth.R
#   --design all), report_v3/tables/s2_cell_means.csv (S2; t.wrong_true and
#   c1.wrong_true are IMV(M-bar, M*) on omega_t and omega_c).
# Outputs (new files; nothing existing is overwritten):
#   report_v3/tables/s8_agreement_crossed_byKprofile.csv  12 rows, mean of 8 cell means and SE
#   report_v3/tables/s8_agreement_crossed_margins.csv     generating model x one factor
#   report_v3/tables/s8_agreement_crossed_lm.csv          regressions of the between-model correlations
#   report_v3/tables/s8_advantage_ratios_crossed.csv      ratios with delta-method SEs
#   report_v3/tables/s8_advantage_loglm_crossed.csv       regressions of log(advantage), with the F test of K x profile
#   report_v3/tables/s8_link_crossed.csv                  rank correlations with the predictive difference
# Monte Carlo SEs: a mean of m cell means has SE sqrt(sum of squared cell SEs) / m
# (cells are independent); a ratio A / B of two such means has SE
# (A / B) sqrt((se_A / A)^2 + (se_B / B)^2).

ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
TAB <- file.path(ROOT, "report_v3", "tables")
out <- function(x, f) {
  p <- file.path(TAB, f); if (file.exists(p)) stop(p, " exists: not overwritten")
  utils::write.csv(x, p, row.names = FALSE); cat("wrote", file.path("report_v3/tables", f), "\n")
}
cm <- utils::read.csv(file.path(TAB, "s8_ability_truth_crossed_cells.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(cm) == 96, all(cm$reps == 200))
cm$profile <- factor(cm$profile, c("symmetric", "skewed")); cm$dgm <- factor(cm$dgm, c("grm", "gpcm"))
avg <- function(x, keys, Q) {
  o <- x[1, keys, drop = FALSE]; o$cells <- nrow(x)
  for (q in Q) { o[[q]] <- mean(x[[q]]); o[[paste0(q, "_se")]] <- sqrt(sum(x[[paste0(q, "_se")]]^2)) / nrow(x) }
  o
}
grp <- function(x, keys, Q) {
  r <- do.call(rbind, lapply(split(x, x[keys], drop = TRUE), avg, keys = keys, Q = Q))
  rownames(r) <- NULL; r[do.call(order, unname(as.list(r[keys]))), ]
}

# ---- 1. between-model agreement ----
QB <- c("between_pearson", "between_spearman")
bkp <- grp(cm, c("dgm", "K", "profile"), QB)
cat("\n1. Between-model correlation by generating model, K and profile (mean of 8 cell means over N x J):\n")
print(bkp, digits = 5, row.names = FALSE)
mg <- do.call(rbind, lapply(c("N", "J", "K", "profile"), function(f) {
  x <- grp(cm, c("dgm", f), QB); names(x)[2] <- "level"; x$level <- as.character(x$level)
  cbind(x[1], factor = f, x[-1])
}))
cat("\nMargins:\n"); print(mg, digits = 5, row.names = FALSE)
cm$logN <- log(cm$N); cm$logJ <- log(cm$J)
fit_tab <- function(y, rhs, label, data = cm) {
  f <- stats::lm(stats::as.formula(paste(y, "~", rhs)), data = data); co <- summary(f)$coefficients
  data.frame(outcome = y, model = label, term = rownames(co), estimate = co[, 1], se = co[, 2], t = co[, 3],
             r_squared = summary(f)$r.squared, row.names = NULL)
}
MAIN <- "dgm + logN + logJ + factor(K) + profile"; INTER <- "dgm + logN + logJ + factor(K) * profile"
blm <- do.call(rbind, lapply(QB, function(y) rbind(fit_tab(y, MAIN, "main"), fit_tab(y, INTER, "with K x profile"))))
cat("\nRegression of the between-model correlations (96 cell means):\n"); print(blm, digits = 3, row.names = FALSE)

# ---- 2. advantage on a ratio scale ----
QD <- c("diff_pearson", "diff_spearman")
g <- grp(cm, c("dgm", "K", "profile"), QD)
ratio <- function(a, sa, b, sb) { r <- a / b; c(ratio = r, se = r * sqrt((sa / a)^2 + (sb / b)^2)) }
rat <- do.call(rbind, lapply(c("pearson", "spearman"), function(m) {
  q <- paste0("diff_", m); s <- paste0(q, "_se")
  do.call(rbind, c(
    lapply(split(g, list(g$dgm, g$K), drop = TRUE), function(x) {
      a <- x[x$profile == "skewed", ]; b <- x[x$profile == "symmetric", ]
      r <- ratio(a[[q]], a[[s]], b[[q]], b[[s]])
      data.frame(correlation = m, dgm = x$dgm[1], ratio_of = "skewed / symmetric", at = paste("K =", x$K[1]),
                 numerator = a[[q]], denominator = b[[q]], ratio = r[["ratio"]], se = r[["se"]])
    }),
    lapply(split(g, list(g$dgm, g$profile), drop = TRUE), function(x) {
      a <- x[x$K == 7, ]; b <- x[x$K == 3, ]
      r <- ratio(a[[q]], a[[s]], b[[q]], b[[s]])
      data.frame(correlation = m, dgm = x$dgm[1], ratio_of = "K = 7 / K = 3", at = as.character(x$profile[1]),
                 numerator = a[[q]], denominator = b[[q]], ratio = r[["ratio"]], se = r[["se"]])
    })))
}))
rat <- rat[order(rat$correlation, rat$ratio_of != "skewed / symmetric", rat$dgm, rat$at), ]; rownames(rat) <- NULL
cat("\n2. Ratios of the generating model's advantage (SE by the delta method from the replication-based cell SEs):\n")
print(rat, digits = 4, row.names = FALSE)
stopifnot(all(cm$diff_pearson > 0), all(cm$diff_spearman > 0))
cm$log_diff_pearson <- log(cm$diff_pearson); cm$log_diff_spearman <- log(cm$diff_spearman)
llm <- do.call(rbind, lapply(c("log_diff_pearson", "log_diff_spearman"), function(y) {
  f0 <- stats::lm(stats::as.formula(paste(y, "~", MAIN)), data = cm); f1 <- stats::lm(stats::as.formula(paste(y, "~", INTER)), data = cm)
  a <- stats::anova(f0, f1)
  tab <- rbind(fit_tab(y, MAIN, "main"), fit_tab(y, INTER, "with K x profile"))
  tab$F_interaction <- a$F[2]; tab$df_interaction <- a$Df[2]; tab$df_resid <- a$Res.Df[2]; tab$p_interaction <- a$`Pr(>F)`[2]
  tab
}))
cat("\nRegression of log(advantage) on the 96 cell means, with the F test of K x profile:\n")
print(llm, digits = 3, row.names = FALSE)

# ---- 4. link to the predictive difference ----
s2 <- utils::read.csv(file.path(TAB, "s2_cell_means.csv"), stringsAsFactors = FALSE)
L <- merge(cm, s2[, c("cell", "t.wrong_true", "c1.wrong_true")], by = "cell"); stopifnot(nrow(L) == 96)
L$adv <- L$diff_pearson; L$one_minus_r <- 1 - L$between_pearson
L$kp <- paste0("K = ", L$K, ", ", L$profile); L$g12 <- paste(L$dgm, L$kp)
rho <- function(x, y) stats::cor(x, y, method = "spearman")
dm <- function(x, g) x - stats::ave(x, g)
link <- do.call(rbind, lapply(c(t = "t.wrong_true", c = "c1.wrong_true"), function(iv) {
  ix <- if (iv == "t.wrong_true") "omega_t" else "omega_c"
  do.call(rbind, lapply(c(advantage = "adv", one_minus_between_r = "one_minus_r"), function(v) {
    vn <- if (v == "adv") "advantage (generating minus other, Pearson r with true theta)" else "1 - between-model Pearson r"
    rows <- list(data.frame(index = ix, quantity = vn, scope = "all 96 cells", group = "all", cells = 96, rho = rho(L[[iv]], L[[v]])))
    for (k in sort(unique(L$kp))) { x <- L[L$kp == k, ]
      rows[[length(rows) + 1]] <- data.frame(index = ix, quantity = vn, scope = "within K x profile", group = k, cells = nrow(x), rho = rho(x[[iv]], x[[v]])) }
    rows[[length(rows) + 1]] <- data.frame(index = ix, quantity = vn, scope = "after removing generating model x K x profile means",
                                           group = "all", cells = 96, rho = rho(dm(L[[iv]], L$g12), dm(L[[v]], L$g12)))
    do.call(rbind, rows)
  }))
}))
rownames(link) <- NULL
cat("\n4. Spearman rank correlation with IMV(M-bar, M*) from S2:\n"); print(link, digits = 3, row.names = FALSE)

out(bkp, "s8_agreement_crossed_byKprofile.csv")
out(mg, "s8_agreement_crossed_margins.csv")
out(blm, "s8_agreement_crossed_lm.csv")
out(rat, "s8_advantage_ratios_crossed.csv")
out(llm, "s8_advantage_loglm_crossed.csv")
out(link, "s8_link_crossed.csv")
