# g4_clip.R -- gate G4: clip sensitivity of
# every Section 3 table. S1 is run twice with the same seeds, so the draws and
# fits are identical and only the probability clip differs: report_v3/ (the
# package default, 1e-4) and report_v3/clip_1e-6/ (IMV_SIGMA=1e-6). For every
# table and numeric column, the largest change is set next to the Monte Carlo
# interval half-width of that row (gates/compare_tables.R); changes above it
# are counted for investigation.
#
# Usage: Rscript gates/g4_clip.R   (after both S1 runs; writes report_v3/gates/g4_*.csv)

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("ROOT", normalizePath(file.path(here, "..")), envir = globalenv())
})
source(file.path(ROOT, "gates", "compare_tables.R"))
OUT <- file.path(ROOT, "report_v3", "gates")
A <- file.path(ROOT, "report_v3", "tables")
B <- file.path(ROOT, "report_v3", "clip_1e-6", "tables")
for (d in c(A, B)) if (!dir.exists(d)) stop(d, " not found: run s1/run_s1.R at both clips first")

cols <- compare_folders(A, B)
names(cols) <- sub("value_a", "value_1e-4", sub("value_b", "value_1e-6", names(cols)))
utils::write.csv(cols, file.path(OUT, "g4_columns.csv"), row.names = FALSE)

# per table: the largest change over all columns, and over the columns with an MC
# interval; component weights (products of category counts, not IMVs) are left out
tabs <- do.call(rbind, lapply(split(cols[cols$column != "weight", ], cols$table[cols$column != "weight"]), function(d) {
  mc <- d[!is.na(d$mc_halfwidth_at), ]
  w <- d[which.max(d$max_abs_change), ]
  wm <- if (nrow(mc)) mc[which.max(mc$max_abs_change), ] else NULL
  data.frame(table = d$table[1], rows = max(d$rows), max_abs_change = w$max_abs_change,
             column = w$column, at = w$at,
             max_abs_change_mc_columns = if (is.null(wm)) NA else wm$max_abs_change,
             mc_column = if (is.null(wm)) NA else wm$column,
             mc_halfwidth_at = if (is.null(wm)) NA else wm$mc_halfwidth_at,
             rows_change_above_mc = if (nrow(mc)) sum(mc$n_rows_change_above_mc) else NA)
}))
tabs <- tabs[match(names(TABLE_KEYS), tabs$table, nomatch = 0), ]
utils::write.csv(tabs, file.path(OUT, "g4_tables.csv"), row.names = FALSE)
print(tabs, row.names = FALSE)
message(sprintf("G4: %d tables; largest change %.2e; %d (row, column) changes above their MC half-width",
                nrow(tabs), max(tabs$max_abs_change, na.rm = TRUE), sum(tabs$rows_change_above_mc, na.rm = TRUE)))
