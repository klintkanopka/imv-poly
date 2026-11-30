# part_b.R -- E6 Part B worker: estimation cost.
#
# Usage: Rscript e6/part_b.R --element <e> [--chunks C] [--reps 1000] [--out DIR] [--cores n]
#   (on Torch through hpc/e6_worker.sbatch, which passes SLURM_ARRAY_TASK_ID)
# Cells: the 20 E6 items x N in {100, 250, 500, 1,000, 2,500, 5,000, 10,000},
# cell = 7 (item - 1) + (index of N); each cell's replications are split into
# C chunks, element e = C cell + chunk. Each replication r (seed 9.6e7 + 1e4
# cell + r): draw theta ~ N(0, 1) and N responses from the item; discard and
# count it if a category has fewer than 5 responses; otherwise fit the
# generating model by maximum likelihood with theta known (fit_known_theta, as
# in Section 3) and compute the population IMV of the true item (enhanced) over
# the fitted item (baseline), on omega_t and omega_c (the dichotomous IMV for
# 2PL items). Writes one file per element, DIR/e6b_<cell>_<chunk>.rds,
# atomically, and skips an element whose file exists.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(ROOT, "e6", "common.R"))
pkg <- load_imv_pkg(ROOT)
E6B_NS <- c(100, 250, 500, 1000, 2500, 5000, 10000)
element <- as.integer(opt("element", Sys.getenv("SLURM_ARRAY_TASK_ID", NA)))
chunks <- as.integer(opt("chunks", "1")); reps <- as.integer(opt("reps", "1000"))
out_dir <- opt("out", file.path(Sys.getenv("SCRATCH_BASE", file.path(ROOT, "scratch")), "e6"))
cores <- as.integer(opt("cores", Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
items <- e6_items()
stopifnot(!is.na(element), element >= 0, element < length(items) * length(E6B_NS) * chunks)
cell <- element %/% chunks; chunk <- element %% chunks
it <- items[[cell %/% length(E6B_NS) + 1]]; N <- E6B_NS[cell %% length(E6B_NS) + 1]
rr <- which((seq_len(reps) - 1L) %/% ceiling(reps / chunks) == chunk)   # this chunk's replications
file <- file.path(out_dir, sprintf("e6b_%03d_%02d.rds", cell, chunk))
if (file.exists(file)) { message("exists, skipped: ", file); quit(save = "no") }
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

one <- function(r) {
  set.seed(9.6e7 + 1e4 * cell + r)
  th <- stats::rnorm(N); x <- sample_multinomial(item_prob(it, th))
  nk <- tabulate(x + 1L, it$K)
  row <- data.frame(rep = r, min_count = min(nk), discarded = min(nk) < 5, converged = NA, a_hat = NA_real_,
                    b_hat = NA_character_, imv = NA_real_, omega_t = NA_real_, omega_c = NA_real_, error = NA_character_)
  if (row$discarded) return(row)
  res <- tryCatch({
    f <- fit_known_theta(x, th, it$model, fix_a = FALSE, K = it$K, slope = "positive")
    fit <- list(family = it$family, model = it$model, K = it$K, a = f$a, b = f$b)
    v <- pop_imv(it, fit)
    row$converged <- f$convergence == 0; row$a_hat <- f$a; row$b_hat <- paste(signif(f$b, 8), collapse = " ")
    if (it$family == "2PL") row$imv <- v$omega_t else { row$omega_t <- v$omega_t; row$omega_c <- v$omega_c }
    row
  }, error = function(e) { row$error <- conditionMessage(e); row })
  res
}
t0 <- proc.time()[["elapsed"]]
rows <- do.call(rbind, parallel::mclapply(rr, one, mc.cores = cores))
res <- list(cell = cell, chunk = chunk, chunks = chunks, item = it$id, family = it$family, K = it$K, a = it$a, b = it$b, c = it$c,
            N = N, reps = rr, results = rows, seconds = proc.time()[["elapsed"]] - t0,
            imv_version = pkg[["version"]], imv_sha = pkg[["sha"]], gh_nodes = length(GH$x), sigma = SIGMA, host = Sys.info()[["nodename"]])
tmp <- paste0(file, ".tmp", Sys.getpid())
saveRDS(res, tmp); file.rename(tmp, file)
message(sprintf("%s, N = %d, reps %d-%d: %d kept, %d discarded, %d errors, %.0f s", it$id, N, min(rr), max(rr),
                sum(!rows$discarded & is.na(rows$error)), sum(rows$discarded), sum(!is.na(rows$error)), res$seconds))
