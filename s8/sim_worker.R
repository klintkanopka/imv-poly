# sim_worker.R -- S8 Stage 2 worker (simulation arm):
# ability estimates under the GRM and GPCM in the 24 S6 Part A cells of S2.
#
# Usage: Rscript s8/sim_worker.R --element <e> [--reps 1:200] [--out DIR] [--cores 1]
#   (on Torch through hpc/s8_worker.sbatch: element = SLURM_ARRAY_TASK_ID)
# Element e runs cell s6_cells_A()$cell[e + 1] (24 cells: both generating
# models, N = 500 and 2,500, J = 10 and 25, K = 3 and 5 symmetric and K = 7
# skewed). Replication r regenerates the S2 data exactly as s23/reps.R s2_rep
# does (seed 1e7 + 1e4 cell + r, the same draws in the same order, the D4
# merge), fits the GRM and GPCM to the merged data as S2's full-data fits and
# Section 2.3 (s8_fit_score of s8/common.R), and records:
#   agreement   s8_agree: Pearson and Spearman r of the EAPs, standardized
#               difference, decile movement, precision ratio; as defined and
#               with each model's scale turned to agree with true theta
#               (_aligned; reflected_* says where a scale was turned)
#   recovery    RMSE of each model's EAP against true theta (each scale turned
#               to agree with theta), and rmse_diff = generating model minus
#               the other
#   for the gates  the merged category counts and both fits' log-likelihoods,
#               which s8/collect_sim.R compares with S2's (s2_merge.rds,
#               s2_fits.rds); the quadrature-and-prior gate of each fit
# Writes DIR/c<cell>_r<rep>.rds (default $S8_TASKS/sim, else
# report_v3/data/tasks_s8sim) atomically and skips a replication whose file
# exists; an error goes to <file>.err.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
S6_ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(S6_ROOT, "s6", "common.R"))   # S2 design, seeds, generators, D4 merge, s6_posterior
source(file.path(S6_ROOT, "R", "multi_item.R"))
source(file.path(S6_ROOT, "s8", "common.R"))
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
S8_TASKS <- Sys.getenv("S8_TASKS")
out_dir <- opt("out", if (nzchar(S8_TASKS)) file.path(S8_TASKS, "sim") else file.path(S6_ROOT, "report_v3", "data", "tasks_s8sim"))
element <- as.integer(opt("element", Sys.getenv("SLURM_ARRAY_TASK_ID", NA)))
reps <- eval(parse(text = opt("reps", "1:200")))
cores <- as.integer(opt("cores", Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
cells <- s6_cells_A(); cells <- cells[order(cells$cell), ]
stopifnot(nrow(cells) == 24, !is.na(element), element >= 0, element < 24, all(reps %in% 1:200))
cell <- cells[element + 1, ]
tk <- tasks("A", 200); tk <- tk[tk$cell == cell$cell, ]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

one_rep <- function(r) {
  file <- file.path(out_dir, sprintf("c%03d_r%04d.rds", cell$cell, r))
  if (isTRUE(file.size(file) > 0)) return("skipped")
  seed <- tk$seed[tk$rep == r]
  res <- tryCatch({
    t0 <- proc.time()[["elapsed"]]
    # data exactly as s2_rep (s23/reps.R)
    set.seed(seed)
    N <- cell$N; J <- cell$J; K <- cell$K
    mu <- if (cell$profile == "symmetric") 0 else 1.5
    grm_items <- draw_grm_test(J, K, mu)
    items <- if (cell$dgm == "grm") grm_items else to_gpcm_test(grm_items)
    theta <- stats::rnorm(N)
    Ptrue <- lapply(items, item_prob, theta = theta)
    Xtr <- vapply(Ptrue, sample_multinomial, integer(N))
    Xfr <- vapply(Ptrue, sample_multinomial, integer(N))
    mg <- s23_merge(Xtr, Xfr, Ptrue, K)
    Xdf <- as.data.frame(mg$Xtr)
    g <- s8_fit_score(Xdf, "graded"); p <- s8_fit_score(Xdf, "gpcm")
    e <- data.frame(eap_grm = g$eap, sd_grm = g$sd, eap_gpcm = p$eap, sd_gpcm = p$sd)
    sg <- sign(stats::cor(e$eap_grm, theta)); sp <- sign(stats::cor(e$eap_gpcm, theta))
    ea <- e; ea$eap_grm <- sg * ea$eap_grm; ea$eap_gpcm <- sp * ea$eap_gpcm
    raw <- s8_agree(e); al <- s8_agree(ea)
    rmse <- c(grm = sqrt(mean((ea$eap_grm - theta)^2)), gpcm = sqrt(mean((ea$eap_gpcm - theta)^2)))
    other <- setdiff(c("grm", "gpcm"), cell$dgm)
    row <- data.frame(cell = cell$cell, rep = r, seed = seed, dgm = cell$dgm, N = N, J = J, K = K, profile = cell$profile,
                      J_merged = ncol(mg$Xtr), as.list(raw), as.list(setNames(al[1:4], paste0(names(al)[1:4], "_aligned"))),
                      reflected_grm = sg < 0, reflected_gpcm = sp < 0,
                      rmse_grm = rmse[["grm"]], rmse_gpcm = rmse[["gpcm"]], rmse_diff = rmse[[cell$dgm]] - rmse[[other]],
                      loglik_grm = g$fit$logLik, loglik_gpcm = p$fit$logLik,
                      converged_grm = g$fit$converged, converged_gpcm = p$fit$converged,
                      refit_grm = g$fit$refit_nlminb | g$fit$refit_unscored, refit_gpcm = p$fit$refit_nlminb | p$fit$refit_unscored,
                      counts_after = paste(mg$record$counts_after, collapse = "|"),
                      seconds = proc.time()[["elapsed"]] - t0)
    list(row = row, gate = cbind(cell = cell$cell, rep = r, rbind(g$gate, p$gate)),
         mirt_version = as.character(utils::packageVersion("mirt")), host = Sys.info()[["nodename"]])
  }, error = function(e) e)
  if (inherits(res, "error")) { writeLines(c(format(Sys.time()), conditionMessage(res)), paste0(file, ".err")); return("error") }
  tmp <- paste0(file, ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, file)
  if (file.exists(paste0(file, ".err"))) file.remove(paste0(file, ".err"))
  "done"
}

t0 <- proc.time()[["elapsed"]]
st <- unlist(parallel::mclapply(reps, one_rep, mc.cores = cores, mc.preschedule = FALSE))
cat(sprintf("S8 Stage 2, cell %d (%s, N = %d, J = %d, K = %d, %s): %s in %.1f min\n", cell$cell, cell$dgm, cell$N, cell$J, cell$K,
            cell$profile, paste(names(table(st)), table(st), collapse = ", "), (proc.time()[["elapsed"]] - t0) / 60))
