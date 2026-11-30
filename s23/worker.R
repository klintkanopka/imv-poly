# worker.R -- run a share of the S2 or S3 tasks (as phase3/worker.R).
#
# Usage:
#   Rscript s23/worker.R --study S2 --reps 200 [--index 0 --of 1] [--cores 8] [--dry-run]
#   Rscript s23/worker.R --study S2 --cells 1,96 --reps 3      # only these cells (pilot)
#
# Tasks are dealt round-robin (task position p goes to worker p %% of), run in
# parallel on --cores cores, and skipped when their file exists, so any worker
# can be rerun. Under Slurm, --index and --of default to the array task and
# count, and --cores to SLURM_CPUS_PER_TASK.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
envint <- function(v, default) { x <- Sys.getenv(v); if (nzchar(x)) as.integer(x) else default }
study <- opt("study", NA)
if (!study %in% c("S2", "S3")) stop("--study must be S2 or S3")
R <- as.integer(opt("reps", NA)); if (is.na(R)) stop("--reps is required")
index <- as.integer(opt("index", envint("SLURM_ARRAY_TASK_ID", 0L) - envint("SLURM_ARRAY_TASK_MIN", 0L)))
of <- as.integer(opt("of", envint("SLURM_ARRAY_TASK_COUNT", 1L)))
cores <- as.integer(opt("cores", envint("SLURM_CPUS_PER_TASK", max(1L, parallel::detectCores() - 1L))))
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("S23_ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
source(file.path(S23_ROOT, "s23", "design.R"))
suppressPackageStartupMessages(library(mirt))

tt <- s23_tasks(study, R)
cells <- opt("cells", NA)
if (!is.na(cells)) tt <- tt[tt$cell %in% as.integer(strsplit(cells, ",")[[1]]), ]
mine <- tt[(seq_len(nrow(tt)) - 1L) %% of == index, ]
todo <- mine[is.na(file.size(mine$file)) | file.size(mine$file) == 0, ]
if (study == "S3") invisible(partB_targets())
message(sprintf("[%s] %s, worker %d of %d: %d tasks, %d already done, %d to run on %d cores (imv %s %s)",
                format(Sys.time()), study, index, of, nrow(mine), nrow(mine) - nrow(todo), nrow(todo), cores,
                IMV_VERSION, substr(IMV_SHA, 1, 7)))
if ("--dry-run" %in% args) { print(table(cell = todo$cell)); quit(status = 0) }
if (!nrow(todo)) quit(status = 0)

t0 <- proc.time()[["elapsed"]]
st <- parallel::mclapply(seq_len(nrow(todo)), function(i) s23_run_task(study, todo[i, ]),
                         mc.cores = cores, mc.preschedule = FALSE)
st <- unlist(lapply(st, function(s) if (is.character(s)) s else "crashed"))
message(sprintf("[%s] finished in %.0f s: %s", format(Sys.time()), proc.time()[["elapsed"]] - t0,
                paste(names(table(st)), table(st), sep = " ", collapse = ", ")))
quit(status = if (any(st %in% c("error", "crashed"))) 1 else 0)
