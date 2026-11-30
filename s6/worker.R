# worker.R -- run a share of the S6 tasks (as s23/worker.R).
#
# Usage:
#   Rscript s6/worker.R --part A [--index 0 --of 1] [--cores 8] [--dry-run]
#   Rscript s6/worker.R --part C [--index 0]     # Part C: the tables of sample element --index
#
# Parts A and B deal tasks round-robin (task position p goes to worker p %% of);
# Part C runs the tables whose element in report_v3/tables/s6_irw_sample.csv is
# --index (elements are packed to about 30 minutes by s6/gates.R). Tasks run in
# parallel on --cores cores and are skipped when their file exists, so any worker
# can be rerun. Under Slurm, --index and --of default to the array task and count,
# and --cores to SLURM_CPUS_PER_TASK.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
envint <- function(v, default) { x <- Sys.getenv(v); if (nzchar(x)) as.integer(x) else default }
part <- opt("part", NA)
if (!part %in% c("A", "B", "C")) stop("--part must be A, B or C")
# Part C: the array index is the element itself (a resubmission lists only some elements)
index <- as.integer(opt("index", envint("SLURM_ARRAY_TASK_ID", 0L) - if (part == "C") 0L else envint("SLURM_ARRAY_TASK_MIN", 0L)))
of <- as.integer(opt("of", envint("SLURM_ARRAY_TASK_COUNT", 1L)))
cores <- as.integer(opt("cores", envint("SLURM_CPUS_PER_TASK", max(1L, parallel::detectCores() - 1L))))
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("S6_ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
source(file.path(S6_ROOT, "s6", "common.R"))

tt <- s6_tasks(part)
mine <- if (part == "C") tt[tt$element == index, ] else tt[(seq_len(nrow(tt)) - 1L) %% of == index, ]
todo <- mine[is.na(file.size(mine$file)) | file.size(mine$file) == 0, ]
message(sprintf("[%s] S6 part %s, worker %d%s: %d tasks, %d already done, %d to run on %d cores (imv %s %s)",
                format(Sys.time()), part, index, if (part == "C") "" else paste(" of", of), nrow(mine),
                nrow(mine) - nrow(todo), nrow(todo), cores, IMV_VERSION, substr(IMV_SHA, 1, 7)))
if ("--dry-run" %in% args) { print(utils::head(todo[, setdiff(names(todo), "file")], 20)); quit(status = 0) }
if (!nrow(todo)) quit(status = 0)

t0 <- proc.time()[["elapsed"]]
st <- parallel::mclapply(seq_len(nrow(todo)), function(i) s6_run_task(part, todo[i, ]),
                         mc.cores = cores, mc.preschedule = FALSE)
st <- unlist(lapply(st, function(s) if (is.character(s)) s else "crashed"))
message(sprintf("[%s] finished in %.0f s: %s", format(Sys.time()), proc.time()[["elapsed"]] - t0,
                paste(names(table(st)), table(st), sep = " ", collapse = ", ")))
quit(status = if (any(st %in% c("error", "crashed"))) 1 else 0)
