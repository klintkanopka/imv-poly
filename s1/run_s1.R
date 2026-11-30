# run_s1.R -- run study S1 of the final rerun:
# the collapse study (Figure 1) and E1 to E5 (Figures 2, 3, S1; Tables 1, S1,
# S4) on the imv package engine.
#
# Usage: Rscript s1/run_s1.R [studies...]
# Studies: collapse e1 e2 e3 e4 e5 (default: all, in that order). Output:
# report_v3/tables/*.csv, report_v3/data/*.rds and, per study,
# report_v3/data/<study>_summary.rds (checks, run time, package version,
# clip). Gate G4 reruns everything with IMV_SIGMA=1e-6
# IMV_REPORT_DIR=report_v3/clip_1e-6. E0 is not rerun (it involves no IMV):
# the matched items are read from report/data/e0_matches.rds.

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("ROOT", normalizePath(file.path(here, "..")), envir = globalenv())
})
setwd(ROOT)
source(file.path(ROOT, "s1", "common.R"))
message(sprintf("S1: imv %s (%s), sigma = %g, %d replications per cell, output %s",
                IMV_PKG[["version"]], substr(IMV_PKG[["sha"]], 1, 7), SIGMA, R_DEFAULT, REPORT_DIR))

all_studies <- c("collapse", "e1", "e2", "e3", "e4", "e5")
which_studies <- commandArgs(trailingOnly = TRUE)
if (!length(which_studies)) which_studies <- all_studies

for (e in which_studies) {
  message("==== ", e, " ====")
  .ctx$checks <- .ctx$checks[0, ]
  t0 <- proc.time()[["elapsed"]]
  tryCatch(
    source(file.path(ROOT, "s1", paste0(e, ".R")), local = new.env(parent = globalenv())),
    error = function(err) check(e, "study ran without error", FALSE, conditionMessage(err)))
  saveRDS(list(checks = .ctx$checks, seconds = proc.time()[["elapsed"]] - t0, reps = R_DEFAULT,
               sigma = SIGMA, imv = IMV_PKG, finished = Sys.time(), session = utils::sessionInfo()),
          file.path(DATA_DIR, paste0(e, "_summary.rds")))
}
checks <- do.call(rbind, lapply(all_studies, function(e) {
  f <- file.path(DATA_DIR, paste0(e, "_summary.rds"))
  if (file.exists(f)) cbind(study = e, readRDS(f)$checks)
}))
save_table(checks, "s1_checks")
message(sprintf("S1: %d checks, %d pass, %d fail", nrow(checks), sum(checks$pass), sum(!checks$pass)))
