# collect_sim.R -- S8 Stage 2 collector (simulation arm): gates, cell means, and the link to the predictive difference.
#
# Usage: Rscript s8/collect_sim.R [--in DIR] [--reps 1:200] [--cells 24,48] [--test]
# (--cells and --test for the pilot: a subset of cells, nothing written)
# Inputs: DIR/c<cell>_r<rep>.rds from s8/sim_worker.R (default $S8_TASKS/sim,
# else report_v3/data/tasks_s8sim); report_v3/data/s2_merge.rds, s2_fits.rds
# and s2_estimates.rds (S2's saved merge record, full-data fits and estimates).
# Gates:
#   data      the spec asks that IMV(CTT, M*) per cell match S2's cell mean
#             within Monte Carlo error, to confirm the data are the same. That
#             needs cross-validated refits; this checks the same thing per
#             replication and exactly instead: the merged category counts of
#             every item equal S2's, and both full-data log-likelihoods equal
#             S2's within 1e-6
#   quadrature  every fit's prior is N(0, 1) and its EAP and SD equal the
#             posterior on 121 points over [-6, 6] (s8/common.R)
# Predictive difference: IMV(M-bar, M*) of the same replication from S2, the
# default estimator over polytomous items (as S5): comparison gpcm_grm in GRM
# cells, grm_gpcm in GPCM cells, on omega_t and omega_c.
# Outputs (--test writes nothing to report_v3 and only prints):
#   report_v3/data/s8_sim.rds               one row per replication
#   report_v3/tables/s8_ability_cells.csv   one row per cell: mean and Monte
#       Carlo SE of each quantity, counts of reflected scales and fits at the
#       cycle limit, and the correlation across replications of the
#       predictive difference with the standardized difference (aligned), with
#       a Fisher-z 95 percent interval, on omega_t and omega_c
#   report_v3/tables/s8_sim_gates.csv       both gates, one row per replication

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
S8_TASKS <- Sys.getenv("S8_TASKS")
in_dir <- opt("in", if (nzchar(S8_TASKS)) file.path(S8_TASKS, "sim") else file.path(ROOT, "report_v3", "data", "tasks_s8sim"))
reps <- eval(parse(text = opt("reps", "1:200")))
test <- "--test" %in% args
D <- file.path(ROOT, "report_v3", "data"); TAB <- file.path(ROOT, "report_v3", "tables")
CELLS <- c(13, 15, 18, 19, 21, 24, 37, 39, 42, 43, 45, 48, 61, 63, 66, 67, 69, 72, 85, 87, 90, 91, 93, 96)   # s6_cells_A()$cell
if (!is.na(opt("cells", NA))) { CELLS <- as.integer(strsplit(opt("cells", NA), ",")[[1]]); stopifnot(test) }

want <- expand.grid(rep = reps, cell = CELLS)
files <- file.path(in_dir, sprintf("c%03d_r%04d.rds", want$cell, want$rep))
have <- file.exists(files)
cat(sprintf("%d of %d replication files in %s\n", sum(have), length(files), in_dir))
if (!all(have)) stop("missing replications: resubmit (hpc/s8_submit.sh) before collecting")
res <- lapply(files, readRDS)
d <- do.call(rbind, lapply(res, `[[`, "row"))
qg <- do.call(rbind, lapply(res, `[[`, "gate"))

# ---- data gate against S2 ----
k <- function(x) paste(x$cell, x$rep)
mg <- readRDS(file.path(D, "s2_merge.rds")); mg <- mg[mg$cell %in% CELLS & mg$rep %in% reps, ]
mg <- mg[order(mg$cell, mg$rep, mg$item_orig), ]
s2c <- tapply(mg$counts_after, k(mg), paste, collapse = "|")
ft <- readRDS(file.path(D, "s2_fits.rds")); ft <- ft[ft$cell %in% CELLS & ft$rep %in% reps, ]
ll <- function(m) { x <- ft[ft$model == m, ]; setNames(x$logLik, k(x)) }
d$counts_match <- d$counts_after == s2c[k(d)]
d$ll_diff_grm <- d$loglik_grm - ll("grm")[k(d)]
d$ll_diff_gpcm <- d$loglik_gpcm - ll("gpcm")[k(d)]
d$data_gate <- d$counts_match %in% TRUE & abs(d$ll_diff_grm) < 1e-6 & abs(d$ll_diff_gpcm) < 1e-6
qp <- tapply(qg$pass, k(qg), all)
d$quad_gate <- qp[k(d)]

# ---- predictive difference from S2 ----
es <- readRDS(file.path(D, "s2_estimates.rds"))
es <- es[es$cell %in% CELLS & es$rep %in% reps & es$estimator == "default" & es$scope == "poly" &
         es$comparison %in% c("gpcm_grm", "grm_gpcm"), ]
es <- es[es$comparison == ifelse(es$dgm == "grm", "gpcm_grm", "grm_gpcm"), ]
pv <- function(ix) { x <- es[es$index == ix, ]; setNames(x$value, k(x)) }
d$pred_t <- pv("t")[k(d)]; d$pred_c <- pv("c")[k(d)]

gates <- d[, c("cell", "rep", "counts_match", "ll_diff_grm", "ll_diff_gpcm", "data_gate", "quad_gate")]
cat(sprintf("Data gate (counts and log-likelihoods equal S2's): %d of %d replications pass; max |logLik diff| %.1e\n",
            sum(gates$data_gate), nrow(gates), max(abs(c(d$ll_diff_grm, d$ll_diff_gpcm)), na.rm = TRUE)))
cat(sprintf("Quadrature gate: %d of %d fits pass; max |EAP diff| %.1e, max |SD diff| %.1e\n",
            sum(qg$pass), nrow(qg), max(qg$max_eap_diff), max(qg$max_sd_diff)))
cat(sprintf("Predictive difference found for %d of %d replications\n", sum(!is.na(d$pred_t) & !is.na(d$pred_c)), nrow(d)))

# ---- cell summaries ----
Q <- c("pearson", "spearman", "std_diff", "decile_move", "precision_ratio",
       "pearson_aligned", "spearman_aligned", "std_diff_aligned", "decile_move_aligned",
       "rmse_grm", "rmse_gpcm", "rmse_diff", "pred_t", "pred_c")
fz <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); n <- sum(ok); r <- stats::cor(x[ok], y[ok])
  z <- atanh(r); c(r = r, lo = tanh(z - 1.96 / sqrt(n - 3)), hi = tanh(z + 1.96 / sqrt(n - 3)))
}
cm <- do.call(rbind, lapply(split(d, d$cell), function(x) {
  out <- x[1, c("cell", "dgm", "N", "J", "K", "profile")]
  out$reps <- nrow(x)
  for (q in Q) { out[[q]] <- mean(x[[q]]); out[[paste0(q, "_se")]] <- stats::sd(x[[q]]) / sqrt(nrow(x)) }
  out$reflected_grm <- sum(x$reflected_grm); out$reflected_gpcm <- sum(x$reflected_gpcm)
  out$not_converged_grm <- sum(!x$converged_grm); out$not_converged_gpcm <- sum(!x$converged_gpcm)
  for (ix in c("t", "c")) {
    f <- fz(x[[paste0("pred_", ix)]], x$std_diff_aligned)
    out[[paste0("cor_pred_", ix, "_stddiff")]] <- f[["r"]]; out[[paste0("cor_pred_", ix, "_lo")]] <- f[["lo"]]; out[[paste0("cor_pred_", ix, "_hi")]] <- f[["hi"]]
  }
  out
}))
cm <- cm[order(cm$dgm != "grm", cm$N, cm$J, cm$K), ]
print(cm[, c("cell", "dgm", "N", "J", "K", "pearson_aligned", "std_diff_aligned", "decile_move_aligned", "precision_ratio",
             "rmse_diff", "pred_t", "cor_pred_t_stddiff", "cor_pred_c_stddiff")], digits = 3, row.names = FALSE)
cat(sprintf("Reflected scales: GRM %d, GPCM %d of %d replications; fits at the cycle limit: GRM %d, GPCM %d; CPU %.1f hours\n",
            sum(d$reflected_grm), sum(d$reflected_gpcm), nrow(d), sum(!d$converged_grm), sum(!d$converged_gpcm), sum(d$seconds) / 3600))
if (test) { cat("--test: nothing written\n"); quit(save = "no") }
saveRDS(d, file.path(D, "s8_sim.rds"))
utils::write.csv(cm, file.path(TAB, "s8_ability_cells.csv"), row.names = FALSE)
utils::write.csv(gates, file.path(TAB, "s8_sim_gates.csv"), row.names = FALSE)
cat("wrote report_v3/data/s8_sim.rds, report_v3/tables/s8_ability_cells.csv, s8_sim_gates.csv\n")
