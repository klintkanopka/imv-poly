# truth_worker.R -- S8 Stage 2b worker:
# correlations of each model's ability estimates with true theta, in the 24
# S6 Part A cells or in all 96 S2 cells (--design all).
#
# Usage: Rscript s8/truth_worker.R --element <e> [--design s6a|all] [--reps 1:200] [--out DIR] [--cores 1]
#   (on Torch through hpc/s8b_worker.sbatch: element = SLURM_ARRAY_TASK_ID,
#   design = $S8B_DESIGN)
# Designs: s6a (default) the 24 S6 Part A cells, element = position in cell
# order; all, the fully crossed 96 S2 cells, element = cell - 1. Files are named
# by cell, so both designs share one folder and the crossed run skips the
# replications the 24-cell run already wrote.
# Same cells, seeds, data generation, merge, fits and scoring as Stage 2
# (s8/sim_worker.R; the data steps are copied from it and from s23/reps.R
# s2_rep unchanged; the reproduction gate in s8/collect_truth.R checks that the
# run is the same). Per replication:
#   pearson_grm, pearson_gpcm     correlation of each model's EAP with true theta
#   spearman_grm, spearman_gpcm   rank correlation of the same
#   reflected_grm, reflected_gpcm the model's Pearson correlation with theta is
#                                 negative; its scale is then reflected (the
#                                 correlations above are after reflection)
#   diff_pearson, diff_spearman   generating model minus the other
#   between_pearson, between_spearman  correlation of the two models' EAPs
#                                 (after any reflection); between_pearson_raw
#                                 before it, for the reproduction gate
#   loglik_*, counts_after        for the data gate; the quadrature gate rows
# Files (default $S8B_TASKS, else report_v3/data/tasks_s8b; all written
# atomically, skipped when they exist):
#   DIR/sim/c<cell>_r<rep>.rds       one replication: the row, the gate, and its
#                                    respondent-level values
#   DIR/persons/c<cell>.rds          once all 200 replications of the cell exist:
#                                    per replication and respondent, true theta and
#                                    each model's EAP and posterior SD (xz-compressed)

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
S6_ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(S6_ROOT, "s6", "common.R"))   # S2 design, seeds, generators, D4 merge, s6_posterior
source(file.path(S6_ROOT, "R", "multi_item.R"))
source(file.path(S6_ROOT, "s8", "common.R"))
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
S8B_TASKS <- Sys.getenv("S8B_TASKS")
base <- opt("out", if (nzchar(S8B_TASKS)) S8B_TASKS else file.path(S6_ROOT, "report_v3", "data", "tasks_s8b"))
out_dir <- file.path(base, "sim"); person_dir <- file.path(base, "persons")
element <- as.integer(opt("element", Sys.getenv("SLURM_ARRAY_TASK_ID", NA)))
reps <- eval(parse(text = opt("reps", "1:200")))
cores <- as.integer(opt("cores", Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
design <- opt("design", Sys.getenv("S8B_DESIGN", "s6a"))
stopifnot(design %in% c("s6a", "all"))
cells <- if (design == "all") cells_A() else s6_cells_A(); cells <- cells[order(cells$cell), ]
stopifnot(nrow(cells) == if (design == "all") 96 else 24, !is.na(element), element >= 0, element < nrow(cells), all(reps %in% 1:200))
cell <- cells[element + 1, ]
tk <- tasks("A", 200); tk <- tk[tk$cell == cell$cell, ]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); dir.create(person_dir, showWarnings = FALSE, recursive = TRUE)
rep_file <- function(r) file.path(out_dir, sprintf("c%03d_r%04d.rds", cell$cell, r))

one_rep <- function(r) {
  file <- rep_file(r)
  if (isTRUE(file.size(file) > 0)) return("skipped")
  seed <- tk$seed[tk$rep == r]
  res <- tryCatch({
    t0 <- proc.time()[["elapsed"]]
    # data exactly as s2_rep (s23/reps.R) and s8/sim_worker.R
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
    raw_between <- stats::cor(g$eap, p$eap)
    sg <- sign(stats::cor(g$eap, theta)); sp <- sign(stats::cor(p$eap, theta))
    eg <- sg * g$eap; ep <- sp * p$eap
    pr <- c(grm = stats::cor(eg, theta), gpcm = stats::cor(ep, theta))
    sr <- c(grm = stats::cor(eg, theta, method = "spearman"), gpcm = stats::cor(ep, theta, method = "spearman"))
    other <- setdiff(c("grm", "gpcm"), cell$dgm)
    row <- data.frame(cell = cell$cell, rep = r, seed = seed, dgm = cell$dgm, N = N, J = J, K = K, profile = cell$profile,
                      pearson_grm = pr[["grm"]], pearson_gpcm = pr[["gpcm"]], spearman_grm = sr[["grm"]], spearman_gpcm = sr[["gpcm"]],
                      diff_pearson = pr[[cell$dgm]] - pr[[other]], diff_spearman = sr[[cell$dgm]] - sr[[other]],
                      reflected_grm = sg < 0, reflected_gpcm = sp < 0,
                      between_pearson = stats::cor(eg, ep), between_spearman = stats::cor(eg, ep, method = "spearman"),
                      between_pearson_raw = raw_between,
                      loglik_grm = g$fit$logLik, loglik_gpcm = p$fit$logLik,
                      converged_grm = g$fit$converged, converged_gpcm = p$fit$converged,
                      refit_grm = g$fit$refit_nlminb | g$fit$refit_unscored, refit_gpcm = p$fit$refit_nlminb | p$fit$refit_unscored,
                      counts_after = paste(mg$record$counts_after, collapse = "|"),
                      seconds = proc.time()[["elapsed"]] - t0)
    list(row = row, gate = cbind(cell = cell$cell, rep = r, rbind(g$gate, p$gate)),
         persons = data.frame(rep = r, person = seq_len(N), theta = theta, eap_grm = g$eap, sd_grm = g$sd, eap_gpcm = p$eap, sd_gpcm = p$sd),
         mirt_version = as.character(utils::packageVersion("mirt")), host = Sys.info()[["nodename"]])
  }, error = function(e) e)
  if (inherits(res, "error")) { writeLines(c(format(Sys.time()), conditionMessage(res)), paste0(file, ".err")); return("error") }
  tmp <- paste0(file, ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, file)
  if (file.exists(paste0(file, ".err"))) file.remove(paste0(file, ".err"))
  "done"
}

t0 <- proc.time()[["elapsed"]]
st <- unlist(parallel::mclapply(reps, one_rep, mc.cores = cores, mc.preschedule = FALSE))
cat(sprintf("S8 Stage 2b, cell %d (%s, N = %d, J = %d, K = %d, %s): %s in %.1f min\n", cell$cell, cell$dgm, cell$N, cell$J, cell$K,
            cell$profile, paste(names(table(st)), table(st), collapse = ", "), (proc.time()[["elapsed"]] - t0) / 60))

# the cell's respondent-level file, once every replication of the cell exists
pfile <- file.path(person_dir, sprintf("c%03d.rds", cell$cell))
if (!isTRUE(file.size(pfile) > 0) && all(vapply(1:200, function(r) isTRUE(file.size(rep_file(r)) > 0), TRUE))) {
  ps <- do.call(rbind, lapply(1:200, function(r) readRDS(rep_file(r))$persons))
  tmp <- paste0(pfile, ".tmp", Sys.getpid()); saveRDS(ps, tmp, compress = "xz"); file.rename(tmp, pfile)
  cat(sprintf("wrote %s (%d rows)\n", pfile, nrow(ps)))
}
