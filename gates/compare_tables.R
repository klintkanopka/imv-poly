# compare_tables.R -- compare two folders of S1 tables row by row. Used by
# gate G4 (report_v3/tables against report_v3/clip_1e-6/tables) and by the
# comparison of report_v3/tables with report/tables (s1/compare_report.R).
#
# Rows are matched on each table's key columns (TABLE_KEYS); every numeric
# column present in both is compared. A column's Monte Carlo interval is taken
# from the first folder: the columns <col>_lo and <col>_hi, or lo and hi for
# the column "mean", or 1.96 * mc_se for "mean" in E4; tables of single
# oracle draws have none.

TABLE_KEYS <- list(
  collapse_convergence = c("sequence", "b1", "b2"),
  collapse_convergence_k5 = c("sequence", "b1", "b2", "b3", "b4"),
  collapse_limits = c("sequence", "quantity"),
  e1_summary = c("dgm", "K", "relabel", "comparison"),
  e2_items = c("dgm", "K", "c"),
  e2_components = c("dgm", "K", "c", "component_type", "k", "kp"),
  e2_sign_regions = c("K", "c"),
  e2_fitted = c("dgm", "K", "c"),
  e2_decomposition = c("dgm", "K", "c"),
  e2_component_gap = c("components", "row"),
  e3_merged_items = c("dgm", "c", "scheme", "K"),
  e3_surviving_thresholds = c("dgm", "c", "scheme", "K", "k"),
  e3_monotonicity = c("dgm", "c", "scheme"),
  e4_summary = c("item", "condition", "index", "N"),
  e4_scaling = c("item", "condition", "index"),
  e4_empty_categories = c("item", "N"),
  e5_design = c("b2"),
  e5_summary = c("dgm", "b2", "quantity"),
  e5_sign_rule = c("dgm", "b2"))

#' Compare one table in two folders. Output: one row per compared numeric
#' column: table, column, rows matched, max |change| and the key of its row,
#' the MC half-width there (NA if none), and the number of rows whose change
#' exceeds their MC half-width. NULL when the table is missing from either.
compare_table <- function(name, dir_a, dir_b) {
  fa <- file.path(dir_a, paste0(name, ".csv")); fb <- file.path(dir_b, paste0(name, ".csv"))
  if (!file.exists(fa) || !file.exists(fb)) return(NULL)
  a <- utils::read.csv(fa, stringsAsFactors = FALSE); b <- utils::read.csv(fb, stringsAsFactors = FALSE)
  key <- TABLE_KEYS[[name]]
  if ("row" %in% key) {
    a$row <- stats::ave(seq_len(nrow(a)), a[[key[1]]], FUN = seq_along)
    b$row <- stats::ave(seq_len(nrow(b)), b[[key[1]]], FUN = seq_along)
  }
  ka <- do.call(paste, c(a[key], sep = " | ")); kb <- do.call(paste, c(b[key], sep = " | "))
  m <- match(ka, kb)
  num <- setdiff(intersect(names(a)[vapply(a, is.numeric, TRUE)], names(b)[vapply(b, is.numeric, TRUE)]), key)
  num <- num[!grepl("_lo$|_hi$|^lo$|^hi$|^mc_se$|^se$|^n$|^q0|^q9|^rep", num)]
  if (!length(num) || !any(!is.na(m))) return(NULL)
  do.call(rbind, lapply(num, function(cl) {
    va <- a[[cl]]; vb <- b[[cl]][m]
    d <- abs(va - vb)
    half <- if (all(paste0(cl, c("_lo", "_hi")) %in% names(a))) (a[[paste0(cl, "_hi")]] - a[[paste0(cl, "_lo")]]) / 2
            else if (cl == "mean" && all(c("lo", "hi") %in% names(a))) (a$hi - a$lo) / 2
            else if (cl == "mean" && "mc_se" %in% names(a)) 1.96 * a$mc_se
            else rep(NA_real_, nrow(a))
    j <- if (all(is.na(d))) NA_integer_ else which.max(d)
    data.frame(table = name, column = cl, rows = sum(!is.na(m)), rows_unmatched = sum(is.na(m)),
               max_abs_change = if (is.na(j)) NA_real_ else d[j], at = if (is.na(j)) NA_character_ else ka[j],
               value_a = if (is.na(j)) NA_real_ else va[j], value_b = if (is.na(j)) NA_real_ else vb[j],
               mc_halfwidth_at = if (is.na(j)) NA_real_ else half[j],
               n_rows_change_above_mc = if (all(is.na(half))) NA_integer_ else sum(d > half, na.rm = TRUE))
  }))
}

compare_folders <- function(dir_a, dir_b, tables = names(TABLE_KEYS)) {
  do.call(rbind, lapply(tables, compare_table, dir_a = dir_a, dir_b = dir_b))
}
