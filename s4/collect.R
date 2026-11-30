# collect.R -- combine the S4 table files (s4/run_table.R) into a few tables.
#
# Usage: Rscript s4/collect.R [--results dir] [--out dir] [--cores n]
# Reads <results>/<table>.rds (default $S4_RESULTS) for every included table
# of phase4/manifest.csv and writes to --out (default $S4_OUT, else
# report_v3/data):
#   s4_tables.csv       one row per finished table (run_table.R's table row, tier)
#   s4_status.csv       every included table: done, error (with the reason from
#                       <table>.rds.err) or missing (no file: time-out, memory, not run)
#   s4_values.csv       table values: comparison x index x scope (all = imv(),
#                       poly = polytomous items, D5): mean, sd, interval, n_folds
#   s4_folds.csv        fold values
#   s4_items.rds        pooled out-of-fold item values, merge record, Overfit,
#                       Indices 5 and 6 (one row per item)
#   s4_fold_items.rds, s4_components.rds, s4_boundaries.rds
#   s4_merge.csv        the sparse-category record of every item (D4)
#   s4_cv_fits.csv, s4_full_fits.csv   fold and full-data fits

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), ".."))
res_dir <- opt("results", Sys.getenv("S4_RESULTS")); if (!nzchar(res_dir)) stop("--results or S4_RESULTS is required")
out <- opt("out", Sys.getenv("S4_OUT")); if (!nzchar(out)) out <- file.path(root, "report_v3", "data")
cores <- as.integer(opt("cores", Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
dir.create(out, showWarnings = FALSE, recursive = TRUE)

man <- utils::read.csv(file.path(root, "phase4", "manifest.csv"), stringsAsFactors = FALSE)
man <- man[man$include, c("table", "tier", "task_index", "n_obs")]
f <- file.path(res_dir, paste0(man$table, ".rds"))
e <- paste0(f, ".err")
man$status <- ifelse(!is.na(file.size(f)) & file.size(f) > 0, "done", ifelse(file.exists(e), "error", "missing"))
man$reason <- vapply(seq_len(nrow(man)), function(i) if (man$status[i] == "error") readLines(e[i])[2] else NA_character_, "")
utils::write.csv(man, file.path(out, "s4_status.csv"), row.names = FALSE)
message(sprintf("S4: %d of %d tables done, %d with errors, %d missing", sum(man$status == "done"), nrow(man),
                sum(man$status == "error"), sum(man$status == "missing")))

done <- man[man$status == "done", ]
rs <- parallel::mclapply(file.path(res_dir, paste0(done$table, ".rds")), readRDS, mc.cores = cores)
tag <- function(d, t) if (is.null(d) || !NROW(d)) NULL else cbind(table = t, d[, setdiff(names(d), "table"), drop = FALSE], row.names = NULL)
bind <- function(name) do.call(rbind, lapply(seq_along(rs), function(i) tag(rs[[i]][[name]], done$table[i])))
tb <- bind("table"); tb <- merge(tb, done[, c("table", "tier", "n_obs")], by = "table")
utils::write.csv(tb, file.path(out, "s4_tables.csv"), row.names = FALSE)
utils::write.csv(bind("values"), file.path(out, "s4_values.csv"), row.names = FALSE)
utils::write.csv(bind("folds"), file.path(out, "s4_folds.csv"), row.names = FALSE)
utils::write.csv(bind("merge"), file.path(out, "s4_merge.csv"), row.names = FALSE)
utils::write.csv(bind("cv_fits"), file.path(out, "s4_cv_fits.csv"), row.names = FALSE)
utils::write.csv(bind("full_fits"), file.path(out, "s4_full_fits.csv"), row.names = FALSE)
for (nm in c("items", "fold_items", "components", "boundaries")) {
  # items: columns differ between tables (comparisons missing when a model failed)
  parts <- lapply(seq_along(rs), function(i) tag(rs[[i]][[nm]], done$table[i]))
  cols <- unique(unlist(lapply(parts, names)))
  d <- do.call(rbind, lapply(parts, function(p) { if (is.null(p)) return(NULL); p[setdiff(cols, names(p))] <- NA; p[cols] }))
  saveRDS(d, file.path(out, paste0("s4_", nm, ".rds")))
  message(sprintf("  s4_%s.rds: %d rows", nm, NROW(d)))
}
message("collected into ", out)
