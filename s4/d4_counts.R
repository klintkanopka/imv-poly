# d4_counts.R -- reach of the sparse-category rule (D4) on the staged IRW
# tables, without fitting anything.
#
# Usage: Rscript s4/d4_counts.R [--out report_v3/s4_pilot]
# For every table included in phase4/manifest.csv (1,568), applies the rule at
# thresholds 2, 5 and 10 to the staged matrix (data/irw/<table>.rds: already
# subsampled to 10,000 respondents and recoded to 0..K-1, rule step 1) and
# counts items and tables affected, items made dichotomous or dropped, the
# share of responses recoded, tables left with fewer than 5 polytomous items
# (the Phase 4 eligibility rule), and the items of the Index 5 null sample
# (phase5/tasks_null.csv) that the rule changes. Writes d4_items.csv (one row
# per item and threshold) and d4_counts.csv (the summary).

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), ".."))
source(file.path(root, "R", "sparse_merge.R"))
out <- file.path(root, opt("out", "report_v3/s4_pilot"))
dir.create(out, showWarnings = FALSE, recursive = TRUE)

man <- utils::read.csv(file.path(root, "phase4", "manifest.csv"), stringsAsFactors = FALSE)
tabs <- man$table[man$include]
items <- do.call(rbind, parallel::mclapply(tabs, function(t) {
  st <- readRDS(file.path(root, "data", "irw", paste0(t, ".rds")))
  do.call(rbind, lapply(c(2, 5, 10), function(th) {
    r <- apply_sparse_rule(st$X, st$items$K, th)$record
    cbind(table = t, threshold = th, r)
  }))
}, mc.cores = max(1L, parallel::detectCores() - 1L)))
items$merged_any <- items$merged != ""
items$poly_after <- items$K_final > 2
utils::write.csv(items, file.path(out, "d4_items.csv"), row.names = FALSE)

null <- utils::read.csv(file.path(root, "phase5", "tasks_null.csv"), stringsAsFactors = FALSE)
null_items <- unique(do.call(rbind, lapply(seq_len(nrow(null)), function(i)
  data.frame(table = null$table[i], item = strsplit(null$items[i], "|", fixed = TRUE)[[1]]))))   # items are "|"-separated

summ <- do.call(rbind, lapply(c(2, 5, 10), function(th) {
  d <- items[items$threshold == th, ]
  pt <- aggregate(cbind(poly_after, poly_before = K_orig > 2) ~ table, d, sum)
  key <- paste(d$table, d$item)
  data.frame(threshold = th, tables = length(tabs), items = nrow(d), items_poly = sum(d$K_orig > 2),
             items_merged = sum(d$merged_any), items_poly_merged = sum(d$merged_any & d$K_orig > 2),
             tables_affected = length(unique(d$table[d$merged_any])),
             items_dichotomized = sum(d$dichotomized), items_dropped = sum(d$dropped),
             responses = sum(d$n), responses_recoded = sum(d$n_recoded),
             share_recoded = sum(d$n_recoded) / sum(d$n),
             tables_below_5_poly = sum(pt$poly_before >= 5 & pt$poly_after < 5),
             null_items = nrow(null_items),
             null_items_merged = sum(paste(null_items$table, null_items$item) %in% key[d$merged_any]))
}))
utils::write.csv(summ, file.path(out, "d4_counts.csv"), row.names = FALSE)
print(t(summ))
