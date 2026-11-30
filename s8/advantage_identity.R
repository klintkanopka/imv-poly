# advantage_identity.R -- S8: across the 96
# cell means of the fully crossed Stage 2b run, compare the generating model's
# advantage in correlation with true theta (generating minus other) with its own
# correlation with true theta times (1 - the between-model correlation):
#   ratio = advantage / (r_generating x (1 - r_between))
# for Pearson and, separately, Spearman. Descriptive only.
# Usage: Rscript s8/advantage_identity.R
# Input: report_v3/tables/s8_ability_truth_crossed_cells.csv.
# Outputs (new): report_v3/tables/s8_advantage_identity_cells.csv (one row per cell),
#   s8_advantage_identity_summary.csv (range, median, means by factor level),
#   s8_advantage_identity_lm.csv (regression of the ratio on generating model, N, J, K, profile).
ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
TAB <- file.path(ROOT, "report_v3", "tables")
outs <- c("s8_advantage_identity_cells.csv", "s8_advantage_identity_summary.csv", "s8_advantage_identity_lm.csv")
for (f in outs) if (file.exists(file.path(TAB, f))) stop(f, " exists: not overwritten")
cm <- utils::read.csv(file.path(TAB, "s8_ability_truth_crossed_cells.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(cm) == 96)
for (m in c("pearson", "spearman")) {
  gen <- ifelse(cm$dgm == "grm", cm[[paste0(m, "_grm")]], cm[[paste0(m, "_gpcm")]])
  cm[[paste0(m, "_gen")]] <- gen
  cm[[paste0(m, "_product")]] <- gen * (1 - cm[[paste0("between_", m)]])
  cm[[paste0(m, "_ratio")]] <- cm[[paste0("diff_", m)]] / cm[[paste0(m, "_product")]]
}
cells <- cm[, c("cell", "dgm", "N", "J", "K", "profile",
                "diff_pearson", "pearson_gen", "between_pearson", "pearson_product", "pearson_ratio",
                "diff_spearman", "spearman_gen", "between_spearman", "spearman_product", "spearman_ratio")]
sm <- do.call(rbind, lapply(c("pearson", "spearman"), function(m) {
  x <- cm[[paste0(m, "_ratio")]]
  rbind(data.frame(correlation = m, factor = "all", level = "all", cells = 96, mean = mean(x), median = stats::median(x), min = min(x), max = max(x), sd = stats::sd(x)),
        do.call(rbind, lapply(c("dgm", "N", "J", "K", "profile"), function(f)
          do.call(rbind, lapply(sort(unique(cm[[f]])), function(l) {
            y <- x[cm[[f]] == l]
            data.frame(correlation = m, factor = f, level = as.character(l), cells = length(y), mean = mean(y), median = stats::median(y), min = min(y), max = max(y), sd = stats::sd(y))
          })))))
}))
lmt <- do.call(rbind, lapply(c("pearson", "spearman"), function(m) {
  f <- stats::lm(stats::as.formula(paste0(m, "_ratio ~ dgm + log(N) + log(J) + factor(K) + profile")), data = cm)
  co <- summary(f)$coefficients
  data.frame(correlation = m, term = rownames(co), estimate = co[, 1], se = co[, 2], t = co[, 3], r_squared = summary(f)$r.squared, row.names = NULL)
}))
print(sm, digits = 4, row.names = FALSE)
print(lmt, digits = 3, row.names = FALSE)
utils::write.csv(cells, file.path(TAB, outs[1]), row.names = FALSE)
utils::write.csv(sm, file.path(TAB, outs[2]), row.names = FALSE)
utils::write.csv(lmt, file.path(TAB, outs[3]), row.names = FALSE)
cat("wrote", paste0("report_v3/tables/", outs), "\n")
