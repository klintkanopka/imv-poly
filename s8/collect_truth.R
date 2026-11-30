# collect_truth.R -- S8 Stage 2b collector: gates and the correlations of each model's ability estimates
# with true theta.
#
# Usage: Rscript s8/collect_truth.R [--design s6a|all] [--in DIR] [--reps 1:200] [--cells 24,48 --test]
# Designs (as s8/truth_worker.R; default $S8B_DESIGN, else s6a): s6a, the 24 S6
# Part A cells; all, the fully crossed 96 S2 cells, written under _crossed names
# (below) so the 24-cell outputs are kept.
# Inputs: DIR/sim/c<cell>_r<rep>.rds and DIR/persons/c<cell>.rds from
# s8/truth_worker.R (default $S8B_TASKS, else report_v3/data/tasks_s8b);
# report_v3/data/s2_merge.rds and s2_fits.rds (S2) and s8_sim.rds (Stage 2).
# Gates:
#   data          merged counts equal S2's; both full-data log-likelihoods equal
#                 S2's within 1e-6 (as Stage 2)
#   quadrature    as Stage 2 (s8/common.R)
#   reproduction  the between-model Pearson correlation (before any reflection)
#                 equals Stage 2's (s8_sim.rds, column pearson) within 1e-12;
#                 only the 24 S6 Part A cells have a Stage 2 value, so in the
#                 crossed design the other 72 cells are not applicable (NA)
# Outputs (--test writes nothing):
#   report_v3/data/s8_truth.rds                   one row per replication
#   report_v3/tables/s8_ability_truth_cells.csv   one row per cell: mean and
#       Monte Carlo SE of each correlation with true theta, the differences
#       (generating model minus the other) and the between-model correlations;
#       reflection counts
#   report_v3/tables/s8_ability_truth_byK.csv     by generating model and K: the
#       mean of the four cell means (N x J) and its SE (root sum of squared
#       cell SEs / 4)
#   report_v3/tables/s8_truth_gates.csv           the three gates, per replication
# Crossed design (--design all): report_v3/data/s8_truth_crossed.rds and
#   report_v3/tables/s8_ability_truth_crossed_cells.csv  as the cells file, 96 cells
#   report_v3/tables/s8_ability_truth_crossed_byKprofile.csv  by generating model,
#       K and profile: mean of the 8 cell means (N x J) and its SE
#   report_v3/tables/s8_ability_truth_crossed_margins.csv  by generating model and
#       one factor (N, J, K or profile): mean of the cell means and its SE
#   report_v3/tables/s8_ability_truth_crossed_lm.csv  regression of the cell-mean
#       differences on generating model, log N, log J, K and profile
#   report_v3/tables/s8_truth_crossed_gates.csv

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
S8B_TASKS <- Sys.getenv("S8B_TASKS")
base <- opt("in", if (nzchar(S8B_TASKS)) S8B_TASKS else file.path(ROOT, "report_v3", "data", "tasks_s8b"))
reps <- eval(parse(text = opt("reps", "1:200")))
test <- "--test" %in% args
D <- file.path(ROOT, "report_v3", "data"); TAB <- file.path(ROOT, "report_v3", "tables")
design <- opt("design", if (nzchar(Sys.getenv("S8B_DESIGN"))) Sys.getenv("S8B_DESIGN") else "s6a")
stopifnot(design %in% c("s6a", "all"))
crossed <- design == "all"
CELLS <- c(13, 15, 18, 19, 21, 24, 37, 39, 42, 43, 45, 48, 61, 63, 66, 67, 69, 72, 85, 87, 90, 91, 93, 96)   # s6_cells_A()$cell
if (crossed) CELLS <- 1:96   # cells_A()$cell
if (!is.na(opt("cells", NA))) { CELLS <- as.integer(strsplit(opt("cells", NA), ",")[[1]]); stopifnot(test) }

want <- expand.grid(rep = reps, cell = CELLS)
files <- file.path(base, "sim", sprintf("c%03d_r%04d.rds", want$cell, want$rep))
have <- file.exists(files)
pcells <- sum(file.exists(file.path(base, "persons", sprintf("c%03d.rds", CELLS))))
cat(sprintf("Cells done: %d of %d (respondent-level files); %d of %d replication files in %s\n",
            pcells, length(CELLS), sum(have), length(files), file.path(base, "sim")))
if (!all(have)) stop("missing replications: resubmit (hpc/s8b_submit.sh) before collecting")
res <- lapply(files, function(f) { x <- readRDS(f); x$persons <- NULL; x })
d <- do.call(rbind, lapply(res, `[[`, "row"))
qg <- do.call(rbind, lapply(res, `[[`, "gate"))
k <- function(x) paste(x$cell, x$rep)

# ---- gates ----
mg <- readRDS(file.path(D, "s2_merge.rds")); mg <- mg[mg$cell %in% CELLS & mg$rep %in% reps, ]
mg <- mg[order(mg$cell, mg$rep, mg$item_orig), ]
s2c <- tapply(mg$counts_after, k(mg), paste, collapse = "|")
ft <- readRDS(file.path(D, "s2_fits.rds")); ft <- ft[ft$cell %in% CELLS & ft$rep %in% reps, ]
ll <- function(m) { x <- ft[ft$model == m, ]; setNames(x$logLik, k(x)) }
d$counts_match <- d$counts_after == s2c[k(d)]
d$ll_diff_grm <- d$loglik_grm - ll("grm")[k(d)]
d$ll_diff_gpcm <- d$loglik_gpcm - ll("gpcm")[k(d)]
d$data_gate <- d$counts_match %in% TRUE & abs(d$ll_diff_grm) < 1e-6 & abs(d$ll_diff_gpcm) < 1e-6
d$quad_gate <- tapply(qg$pass, k(qg), all)[k(d)]
s2b <- readRDS(file.path(D, "s8_sim.rds"))
d$repro_diff <- d$between_pearson_raw - setNames(s2b$pearson, k(s2b))[k(d)]
d$repro_gate <- !is.na(d$repro_diff) & abs(d$repro_diff) < 1e-12
if (crossed) d$repro_gate[!(d$cell %in% s2b$cell)] <- NA   # no Stage 2 value: not applicable
gates <- d[, c("cell", "rep", "counts_match", "ll_diff_grm", "ll_diff_gpcm", "data_gate", "quad_gate", "repro_diff", "repro_gate")]
cat(sprintf("Data gate (counts and log-likelihoods equal S2's): %d of %d replications pass; max |logLik diff| %.1e\n",
            sum(d$data_gate), nrow(d), max(abs(c(d$ll_diff_grm, d$ll_diff_gpcm)), na.rm = TRUE)))
cat(sprintf("Quadrature gate: %d of %d fits pass; max |EAP diff| %.1e, max |SD diff| %.1e\n",
            sum(qg$pass), nrow(qg), max(qg$max_eap_diff), max(qg$max_sd_diff)))
cat(sprintf("Reproduction gate (between-model r equals Stage 2's within 1e-12): %d of %d replications pass; max |diff| %.1e%s\n",
            sum(d$repro_gate, na.rm = TRUE), sum(!is.na(d$repro_gate)), max(abs(d$repro_diff), na.rm = TRUE),
            if (crossed) sprintf(" (%d replications in cells without a Stage 2 value: not applicable)", sum(is.na(d$repro_gate))) else ""))
cat(sprintf("Reflected scales (negative correlation with true theta): GRM %d, GPCM %d of %d replications\n",
            sum(d$reflected_grm), sum(d$reflected_gpcm), nrow(d)))

# ---- summaries ----
Q <- c("pearson_grm", "pearson_gpcm", "spearman_grm", "spearman_gpcm", "diff_pearson", "diff_spearman", "between_pearson", "between_spearman")
cm <- do.call(rbind, lapply(split(d, d$cell), function(x) {
  out <- x[1, c("cell", "dgm", "N", "J", "K", "profile")]
  out$reps <- nrow(x)
  for (q in Q) { out[[q]] <- mean(x[[q]]); out[[paste0(q, "_se")]] <- stats::sd(x[[q]]) / sqrt(nrow(x)) }
  for (q in c("diff_pearson", "diff_spearman")) out[[paste0(q, "_gt2se")]] <- abs(out[[q]]) > 2 * out[[paste0(q, "_se")]]
  out$reflected_grm <- sum(x$reflected_grm); out$reflected_gpcm <- sum(x$reflected_gpcm)
  out
}))
cm <- if (crossed) cm[order(cm$dgm != "grm", cm$K, cm$profile, cm$N, cm$J), ] else cm[order(cm$dgm != "grm", cm$K, cm$N, cm$J), ]
bk <- do.call(rbind, lapply(split(cm, interaction(cm$dgm, cm$K, drop = TRUE)), function(x) {
  out <- x[1, c("dgm", "K", "profile")]; out$profile <- paste(sort(unique(x$profile)), collapse = "+"); out$cells <- nrow(x)
  for (q in Q) { out[[q]] <- mean(x[[q]]); out[[paste0(q, "_se")]] <- sqrt(sum(x[[paste0(q, "_se")]]^2)) / nrow(x) }
  out
}))
bk <- bk[order(bk$dgm != "grm", bk$K), ]
print(bk[, c("dgm", "K", "pearson_grm", "pearson_gpcm", "diff_pearson", "diff_pearson_se", "spearman_grm", "spearman_gpcm", "diff_spearman", "diff_spearman_se")],
      digits = 4, row.names = FALSE)
cat(sprintf("Difference across cells: Pearson %.5f to %.5f (positive in %d of %d, beyond 2 SE in %d); Spearman %.5f to %.5f (positive in %d, beyond 2 SE in %d)\n",
            min(cm$diff_pearson), max(cm$diff_pearson), sum(cm$diff_pearson > 0), nrow(cm), sum(cm$diff_pearson_gt2se),
            min(cm$diff_spearman), max(cm$diff_spearman), sum(cm$diff_spearman > 0), sum(cm$diff_spearman_gt2se)))
if (crossed) {
  # by generating model, K and profile (mean over N x J), and by one factor at a time
  avg <- function(x, keys) {
    out <- x[1, keys, drop = FALSE]; out$cells <- nrow(x)
    for (q in Q) { out[[q]] <- mean(x[[q]]); out[[paste0(q, "_se")]] <- sqrt(sum(x[[paste0(q, "_se")]]^2)) / nrow(x) }
    out
  }
  bkp <- do.call(rbind, lapply(split(cm, interaction(cm$dgm, cm$K, cm$profile, drop = TRUE)), avg, keys = c("dgm", "K", "profile")))
  bkp <- bkp[order(bkp$dgm != "grm", bkp$K, bkp$profile), ]
  cat("By generating model, K and profile (mean over N x J):\n")
  print(bkp[, c("dgm", "K", "profile", "pearson_grm", "pearson_gpcm", "diff_pearson", "diff_pearson_se", "diff_spearman", "diff_spearman_se")],
        digits = 4, row.names = FALSE)
  mg2 <- do.call(rbind, lapply(c("N", "J", "K", "profile"), function(f) {
    x <- do.call(rbind, lapply(split(cm, interaction(cm$dgm, cm[[f]], drop = TRUE)), function(y) {
      o <- avg(y, "dgm"); o$factor <- f; o$level <- as.character(y[[f]][1]); o }))
    x[order(x$dgm != "grm", suppressWarnings(as.numeric(x$level)), x$level), ]   # N, J and K in numeric order
  }))
  mg2 <- mg2[, c("dgm", "factor", "level", setdiff(names(mg2), c("dgm", "factor", "level")))]
  cat("Margins (mean difference, generating minus other):\n")
  print(mg2[, c("dgm", "factor", "level", "cells", "diff_pearson", "diff_pearson_se", "diff_spearman", "diff_spearman_se")], digits = 4, row.names = FALSE)
  cm$logN <- log(cm$N); cm$logJ <- log(cm$J)
  lm_tab <- do.call(rbind, lapply(c("diff_pearson", "diff_spearman"), function(y) {
    f <- stats::lm(stats::as.formula(paste(y, "~ dgm + logN + logJ + factor(K) + profile")), data = cm)
    co <- summary(f)$coefficients
    data.frame(outcome = y, term = rownames(co), estimate = co[, 1], se = co[, 2], t = co[, 3], r_squared = summary(f)$r.squared, row.names = NULL)
  }))
  cat("Regression of the cell-mean differences on generating model, log N, log J, K and profile:\n")
  print(lm_tab, digits = 3, row.names = FALSE)
  cm$logN <- NULL; cm$logJ <- NULL
}
if (test) { cat("--test: nothing written\n"); quit(save = "no") }
if (crossed) {
  saveRDS(d, file.path(D, "s8_truth_crossed.rds"))
  utils::write.csv(cm, file.path(TAB, "s8_ability_truth_crossed_cells.csv"), row.names = FALSE)
  utils::write.csv(bkp, file.path(TAB, "s8_ability_truth_crossed_byKprofile.csv"), row.names = FALSE)
  utils::write.csv(mg2, file.path(TAB, "s8_ability_truth_crossed_margins.csv"), row.names = FALSE)
  utils::write.csv(lm_tab, file.path(TAB, "s8_ability_truth_crossed_lm.csv"), row.names = FALSE)
  utils::write.csv(gates, file.path(TAB, "s8_truth_crossed_gates.csv"), row.names = FALSE)
  cat("wrote report_v3/data/s8_truth_crossed.rds, report_v3/tables/s8_ability_truth_crossed_cells.csv, s8_ability_truth_crossed_byKprofile.csv, s8_ability_truth_crossed_margins.csv, s8_ability_truth_crossed_lm.csv, s8_truth_crossed_gates.csv\n")
  quit(save = "no")
}
saveRDS(d, file.path(D, "s8_truth.rds"))
utils::write.csv(cm, file.path(TAB, "s8_ability_truth_cells.csv"), row.names = FALSE)
utils::write.csv(bk, file.path(TAB, "s8_ability_truth_byK.csv"), row.names = FALSE)
utils::write.csv(gates, file.path(TAB, "s8_truth_gates.csv"), row.names = FALSE)
cat("wrote report_v3/data/s8_truth.rds, report_v3/tables/s8_ability_truth_cells.csv, s8_ability_truth_byK.csv, s8_truth_gates.csv\n")
