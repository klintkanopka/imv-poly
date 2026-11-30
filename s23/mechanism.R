# mechanism.R -- why cross-validated IMVs sit below the parallel draw at J = 10.
# Six S2 cells (GRM data, N = 1,000; J = 10 and 25; K = 3
# symmetric, K = 5 symmetric, K = 7 skewed), the 200 replications of each with
# the S2 seeds, so the data, the D4 merge and the full-data GRM fit are those
# of S2. The fresh draw is scored with IMV(CTT, GRM) three ways, all from the
# full-data GRM fit and the full-data CTT baseline, changing only the ability
# behind each prediction:
#   (i)   EAP from all of the respondent's training responses (S2's parallel draw);
#   (ii)  EAP from the respondent's training responses without the item scored;
#   (iii) every training response has a fold label 1-5 (the labels S2's
#         cv_imv() drew, seed + 1e6, first draw); a fresh response whose
#         training counterpart is in fold f is scored with EAP from the
#         respondent's training responses outside fold f.
# A respondent with no responses left gets the prior mean, 0 (counted).
# Test level: mean over items (all items have N responses). Writes
# report_v3/tables/mechanism_reps.csv and mechanism_summary.csv, the latter
# beside the S2 default, pooled and parallel values of the same cells.
#
# Usage: Rscript s23/mechanism.R [--cores 7]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("S23_ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
source(file.path(S23_ROOT, "s23", "design.R"))
suppressPackageStartupMessages(library(mirt))
cores <- as.integer(opt("cores", max(1L, parallel::detectCores() - 1L)))
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

g <- cells_A()
sel <- g$dgm == "grm" & g$N == 1000 & ((g$K == 3 & g$profile == "symmetric") | (g$K == 5 & g$profile == "symmetric") |
                                       (g$K == 7 & g$profile == "skewed"))
cells <- g[sel, ]
tt <- s23_tasks("S2", 200); tt <- tt[tt$cell %in% cells$cell, ]

one <- function(i) {
  row <- tt[i, ]; cell <- as.list(row[c("dgm", "N", "J", "K", "profile")]); seed <- row$seed
  # data exactly as s2_rep()
  set.seed(seed)
  N <- cell$N; J <- cell$J; K <- cell$K
  mu <- if (cell$profile == "symmetric") 0 else 1.5
  items <- draw_grm_test(J, K, mu)
  theta <- stats::rnorm(N)
  Ptrue <- lapply(items, item_prob, theta = theta)
  Xtr <- vapply(Ptrue, sample_multinomial, integer(N))
  Xfr <- vapply(Ptrue, sample_multinomial, integer(N))
  mg <- s23_merge(Xtr, Xfr, Ptrue, K)
  Kj <- mg$Kj; Jm <- ncol(mg$Xtr)
  fit <- fit_mirt(as.data.frame(mg$Xtr), "graded", S23_NCYCLES)
  if (!fit$ok) return(data.frame(cell = row$cell, rep = row$rep, error = fit$error))
  m <- fit$model
  eap <- function(pattern) {
    th <- mirt::fscores(m, method = "EAP", response.pattern = pattern)[, "F1"]
    n0 <- sum(is.na(th)); th[is.na(th)] <- 0
    list(th = th, n0 = n0)
  }
  # fold labels of S2's cv_imv(): long format is item by item, respondents within item
  set.seed(seed + S23_FOLD_OFFSET)
  lab <- matrix(sample(seq_len(5), N * Jm, replace = TRUE), N, Jm)
  th_all <- eap(mg$Xtr)$th
  th_loo <- lapply(seq_len(Jm), function(j) { p <- mg$Xtr; p[, j] <- NA; eap(p) })
  th_fold <- lapply(1:5, function(f) { p <- mg$Xtr; p[lab == f] <- NA; eap(p) })
  ctt <- lapply(seq_len(Jm), function(j) tabulate(mg$Xtr[, j] + 1L, Kj[j]) / N)
  P_at <- function(j, th) mirt::probtrace(mirt::extract.item(m, j), matrix(th))
  vals <- lapply(seq_len(Jm), function(j) {
    th3 <- numeric(N); for (f in 1:5) th3[lab[, j] == f] <- th_fold[[f]]$th[lab[, j] == f]
    sc <- function(th) { v <- pkg_polytomous_imv(mg$Xfr[, j], ctt[[j]], P_at(j, th), Kj[j]); c(c = v$omega_c1, t = v$omega_t) }
    rbind(i = sc(th_all), ii = sc(th_loo[[j]]$th), iii = sc(th3))
  })
  a <- Reduce(`+`, vals) / Jm
  data.frame(cell = row$cell, rep = row$rep, error = NA_character_,
             c_i = a["i", "c"], c_ii = a["ii", "c"], c_iii = a["iii", "c"],
             t_i = a["i", "t"], t_ii = a["ii", "t"], t_iii = a["iii", "t"],
             n_no_responses = sum(vapply(th_fold, `[[`, 0L, "n0")) + sum(vapply(th_loo, `[[`, 0L, "n0")))
}
t0 <- proc.time()[["elapsed"]]
res <- parallel::mclapply(seq_len(nrow(tt)), function(i) tryCatch(one(i), error = function(e)
  data.frame(cell = tt$cell[i], rep = tt$rep[i], error = conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE)
cols <- unique(unlist(lapply(res, names)))
res <- do.call(rbind, lapply(res, function(r) { r[setdiff(cols, names(r))] <- NA; r[cols] }))
out <- file.path(S23_ROOT, "report_v3", "tables")
utils::write.csv(res, file.path(out, "mechanism_reps.csv"), row.names = FALSE)
message(sprintf("%d replications in %.0f s, %d errors", nrow(res), proc.time()[["elapsed"]] - t0, sum(!is.na(res$error))))

# beside the S2 estimators of the same replications
w <- readRDS(file.path(S23_ROOT, "report_v3", "data", "partA_replication_summary.rds"))
d <- merge(res[is.na(res$error), ], w[, c("cell", "rep", "c1.ctt_true", "c1.ctt_true.pooled", "c1.ctt_true.parallel",
                                          "t.ctt_true", "t.ctt_true.pooled", "t.ctt_true.parallel")], by = c("cell", "rep"))
se <- function(x) stats::sd(x) / sqrt(length(x))
summ <- do.call(rbind, lapply(split(d, d$cell), function(x) do.call(rbind, lapply(c("c", "t"), function(ix) {
  s2 <- if (ix == "c") "c1" else "t"
  v <- list(default = x[[paste0(s2, ".ctt_true")]], pooled = x[[paste0(s2, ".ctt_true.pooled")]],
            parallel_s2 = x[[paste0(s2, ".ctt_true.parallel")]], i = x[[paste0(ix, "_i")]], ii = x[[paste0(ix, "_ii")]],
            iii = x[[paste0(ix, "_iii")]])
  cl <- cells[cells$cell == x$cell[1], ]
  data.frame(cell = cl$cell, J = cl$J, K = cl$K, profile = cl$profile, index = c(c = "omega_c", t = "omega_t")[[ix]],
             reps = nrow(x), as.data.frame(lapply(v, mean)), setNames(as.data.frame(lapply(v, se)), paste0("se_", names(v))),
             iii_minus_default = mean(v$iii - v$default), se_iii_minus_default = se(v$iii - v$default),
             rel_iii_default = mean(v$iii - v$default) / mean(v$default),
             i_minus_default = mean(v$i - v$default), rel_i_default = mean(v$i - v$default) / mean(v$default),
             check_i_equals_s2_parallel = max(abs(v$i - v$parallel_s2)))
}))))
summ <- summ[order(summ$index, summ$K, summ$J), ]
utils::write.csv(summ, file.path(out, "mechanism_summary.csv"), row.names = FALSE)
print(summ[, c("index", "J", "K", "profile", "default", "pooled", "i", "ii", "iii", "rel_i_default", "rel_iii_default", "check_i_equals_s2_parallel")], digits = 4)
