# common.R -- shared setup for Phase 5: paths and
# loaders for the Phase 4 outputs. Requires ROOT (report scripts) or
# P4_ROOT (cluster tasks) to be set.

if (!exists("P4_ROOT")) P4_ROOT <- ROOT
source(file.path(P4_ROOT, "phase4", "common.R"))
P5_DATA <- Sys.getenv("P5_DATA"); if (!nzchar(P5_DATA)) P5_DATA <- file.path(P4_ROOT, "report", "data", "phase5")
P5_RESULTS <- Sys.getenv("P5_RESULTS"); if (!nzchar(P5_RESULTS)) P5_RESULTS <- file.path(P4_ROOT, "results", "phase5")
P5_NULL_SIMS <- 50
P5_NULL_SIMS_CAPPED <- 20       # tables with J > 100 or N = 10,000 (brief, Part 2)
dir.create(P5_DATA, showWarnings = FALSE, recursive = TRUE)

p4_tables <- function() {
  tb <- utils::read.csv(file.path(P4_ROOT, "report", "data", "phase4_tables.csv"), stringsAsFactors = FALSE)
  tb[tb$table %in% p4_usable(tb), ]
}
p4_items <- function() {
  it <- utils::read.csv(file.path(P4_ROOT, "report", "data", "phase4_items.csv"), stringsAsFactors = FALSE)
  it <- it[it$table %in% p4_tables()$table, ]   # tables with usable results only
  cnt <- strsplit(it$cat_freq, "/")
  it$min_cat <- vapply(cnt, function(v) min(as.numeric(v)), 0)
  it$min_prop <- it$min_cat / it$n_oof
  it
}

#' Index 5, reversal-invariant as in Phase 4: the larger of the labelled and
#' reversed orders.
index5_inv <- function(sl) max(index5(sl), index5(rev(sl)))

#' Full-data mirt fit with the Phase 4 settings; the NRM starts from a GPCM
#' fit to the same data.
fit_phase4_nrm <- function(Xd) {
  g <- fit_mirt(Xd, "gpcm", P4_NCYCLES)
  start <- if (g$ok) tryCatch(nrm_start_from_gpcm(Xd, mirt::mod2values(g$model)), error = function(e) NULL) else NULL
  n <- fit_mirt(Xd, "nominal", P4_NCYCLES, pars = start)
  list(gpcm = g, nrm = n)
}
