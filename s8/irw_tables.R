# irw_tables.R -- S8 Stage 1 worker (empirical arm):
# ability estimates under the GRM and GPCM for the 108 IRW tables of S6 Part C.
#
# Usage: Rscript s8/irw_tables.R [--cores 8] [--out DIR] [--only TABLE]
# For each table in report_v3/tables/s6_irw_sample.csv, prepared as in S6 Part C
# (s6/parts.R s6_partC_table: D4 merge at 5 responses, dichotomous items kept,
# items named 1..J renamed): fit the GRM and GPCM to all of the data as in
# Section 2.3 (s8_fit_score of s8/common.R), and take each respondent's EAP and
# posterior SD from mirt::fscores
# at its defaults (standard normal prior). Gate: the
# EAP and SD equal the posterior mean and SD computed by hand on 121 equally
# spaced points on [-6, 6] under a normal prior with the fitted mean and
# variance (s6_posterior), and that prior is N(0, 1); tolerance 1e-6.
# Writes DIR/<table>.rds (default report_v3/data/tasks_s8) atomically and skips
# a table whose file exists; an error goes to DIR/<table>.rds.err.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
S6_ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(S6_ROOT, "s6", "common.R"))
source(file.path(S6_ROOT, "R", "multi_item.R"))
source(file.path(S6_ROOT, "s8", "common.R"))   # s8_fit_score, the gate
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
out_dir <- opt("out", file.path(S6_ROOT, "report_v3", "data", "tasks_s8"))
cores <- as.integer(opt("cores", "8"))
tables <- utils::read.csv(S6_SAMPLE, stringsAsFactors = FALSE)$table
if (!is.na(opt("only", NA))) tables <- opt("only", NA)
stopifnot(length(tables) %in% c(1, 108))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

one_table <- function(table) {
  file <- file.path(out_dir, paste0(table, ".rds"))
  if (isTRUE(file.size(file) > 0)) return("skipped")
  res <- tryCatch({
    st <- readRDS(file.path(P4_DATA, paste0(table, ".rds")))
    sr <- apply_sparse_rule(st$X, st$items$K, S6_THRESHOLD)   # as s6_partC_table
    X <- sr$X
    if (all(colnames(X) %in% seq_len(ncol(X)))) colnames(X) <- paste0("item_", colnames(X))
    X <- as.data.frame(X)
    g <- s8_fit_score(X, "graded"); p <- s8_fit_score(X, "gpcm")
    list(table = table, N = nrow(X), J = ncol(X), J_poly = sum(sr$record$K_final[!sr$record$dropped] > 2),
         n_obs = rowSums(!is.na(X)),
         eap = data.frame(eap_grm = g$eap, sd_grm = g$sd, eap_gpcm = p$eap, sd_gpcm = p$sd),
         gate = cbind(table = table, rbind(g$gate, p$gate)), fits = cbind(table = table, rbind(g$fit, p$fit)),
         mirt_version = as.character(utils::packageVersion("mirt")))
  }, error = function(e) e)
  if (inherits(res, "error")) { writeLines(c(format(Sys.time()), conditionMessage(res)), paste0(file, ".err")); return("error") }
  tmp <- paste0(file, ".tmp", Sys.getpid()); saveRDS(res, tmp); file.rename(tmp, file)
  if (file.exists(paste0(file, ".err"))) file.remove(paste0(file, ".err"))
  "done"
}

t0 <- proc.time()[["elapsed"]]
st <- unlist(parallel::mclapply(tables, one_table, mc.cores = cores, mc.preschedule = FALSE))
cat(sprintf("S8 Stage 1: %s in %.1f min\n", paste(names(table(st)), table(st), collapse = ", "), (proc.time()[["elapsed"]] - t0) / 60))
