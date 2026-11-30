# estimation_counts.R -- estimation counts of every study of the final rerun:
# fits, D7 refits, fits at the 2,000-cycle cap, fits not
# converged, and failed fits, written to report_v3/tables/estimation_counts.csv
# so that figures/values_v3.R reads only that folder.
#
# Usage: Rscript s23/estimation_counts.R
# Sources: report_v3/data/e4_replicates.rds (S1: only E4 records convergence; the
# other S1 experiments fit with theta known and record none), s2_fits.rds and
# s2_cv_fits.rds (S2), s3_cv_fits.rds (S3: no full-data mirt fits are stored),
# s4_full_fits.csv and s4_cv_fits.csv (S4). A full-data refit with nlminb is
# counted from the fit's warnings where they are stored (S2); S4 stores only
# their number. NA marks a count the study does not record.
root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), ".."))
D <- file.path(root, "report_v3", "data"); OUT <- file.path(root, "report_v3", "tables")
CAP <- 2000

row <- function(study, kind, fits, refits, cap, nonconv, failed, tables = NA)
  data.frame(study = study, fits = kind, n = fits, refits = refits, at_cap = cap, not_converged = nonconv,
             failed = failed, units_with_cap = tables)
fold <- function(study, x, unit) {
  ok <- is.na(x$error)
  row(study, "fold", nrow(x), sum(x$refit, na.rm = TRUE), sum(ok & x$iterations >= CAP, na.rm = TRUE),
      sum(ok & !x$converged %in% TRUE), sum(!ok), length(unique(unit[ok & x$iterations >= CAP])))
}

e4 <- readRDS(file.path(D, "e4_replicates.rds"))
s2 <- readRDS(file.path(D, "s2_fits.rds")); s2cv <- readRDS(file.path(D, "s2_cv_fits.rds"))
s3cv <- readRDS(file.path(D, "s3_cv_fits.rds"))
s4 <- utils::read.csv(file.path(D, "s4_full_fits.csv"), stringsAsFactors = FALSE)
s4cv <- utils::read.csv(file.path(D, "s4_cv_fits.csv"), stringsAsFactors = FALSE)
w2 <- if (is.list(s2$warnings)) vapply(s2$warnings, paste, "", collapse = "; ") else s2$warnings

out <- rbind(
  # E4: two known-theta fits per replication (GRM and 2PL), optim convergence code
  row("S1 (E4)", "known theta", 2 * nrow(e4), NA, NA, sum(e4$conv != 0), NA),
  row("S2", "full data", nrow(s2), sum(grepl("nlminb", w2)), sum(s2$ok & s2$iterations >= CAP, na.rm = TRUE),
      sum(s2$ok & !s2$converged %in% TRUE), sum(!s2$ok),
      length(unique(paste(s2$cell, s2$rep)[s2$ok & s2$iterations >= CAP]))),
  fold("S2", s2cv, paste(s2cv$cell, s2cv$rep)),
  fold("S3", s3cv, paste(s3cv$cell, s3cv$rep)),
  row("S4", "full data", nrow(s4), NA, sum(s4$ok & s4$iterations >= CAP, na.rm = TRUE),
      sum(s4$ok & !s4$converged %in% TRUE), sum(!s4$ok), length(unique(s4$table[s4$ok & s4$iterations >= CAP]))),
  fold("S4", s4cv, s4cv$table))
# fold-fit refits by model (D7 refits only GRM fits in practice)
by_model <- do.call(rbind, lapply(list(S2 = s2cv, S3 = s3cv, S4 = s4cv), function(x)
  stats::aggregate(cbind(refits = x$refit, at_cap = x$iterations >= CAP) ~ model, x, sum)))
by_model$study <- sub("\\..*", "", rownames(by_model)); rownames(by_model) <- NULL
utils::write.csv(out, file.path(OUT, "estimation_counts.csv"), row.names = FALSE)
utils::write.csv(by_model[, c("study", "model", "refits", "at_cap")], file.path(OUT, "estimation_counts_by_model.csv"), row.names = FALSE)
print(out); print(by_model)
