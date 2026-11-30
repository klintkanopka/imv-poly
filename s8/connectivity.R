# connectivity.R -- S8 Stage 1 follow-up: is each IRW table's respondent-by-item graph of observed
# responses connected? Where it is not, the blocks share no respondents and no
# items, so nothing in the data links their ability scales; each model's scale
# within a block is fixed only by the N(0, 1) prior, and its sign and location
# can differ between blocks. Report first: the main Stage 1 result and the
# macros are unchanged.
#
# For every table, prepared as in s8/irw_tables.R (D4 merge at 5 responses):
#   the bipartite graph with a node per respondent and per item and an edge per
#   observed response; its connected blocks, with respondents and items in each
#   (a respondent with no observed response after the merge is its own block).
# For every disconnected table: the within-block Pearson and Spearman
#   correlation of the GRM and GPCM EAPs (Stage 1 fits, report_v3/data/tasks_s8),
#   the GPCM reflected within each block whose correlation is negative (blocks
#   with fewer than 3 respondents are left as they are), and the between-model
#   correlations over the whole table recomputed.
# Usage: Rscript s8/connectivity.R
# Outputs (new; nothing existing is overwritten), report_v3/tables/:
#   s8_connectivity.csv                    one row per table
#   s8_connectivity_blocks.csv             one row per block of each disconnected table
#   s8_ability_irw_blockaligned.csv        one row per table: correlations before (Stage 1
#                                          aligned) and after block alignment
#   s8_ability_irw_blockaligned_summary.csv  the Stage 1 summary (median, 10th and 90th
#                                          percentile, minimum, Spearman rho with IMV(GPCM, GRM)) before and after
S6_ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(S6_ROOT, "s6", "common.R"))
TAB <- file.path(S6_ROOT, "report_v3", "tables")
outs <- c("s8_connectivity.csv", "s8_connectivity_blocks.csv", "s8_ability_irw_blockaligned.csv", "s8_ability_irw_blockaligned_summary.csv")
for (f in outs) if (file.exists(file.path(TAB, f))) stop(f, " exists: not overwritten")
tables <- utils::read.csv(S6_SAMPLE, stringsAsFactors = FALSE)$table
stopifnot(length(tables) == 108)
per_old <- utils::read.csv(file.path(TAB, "s8_ability_irw_wholetable.csv"), stringsAsFactors = FALSE)   # whole-table alignment (s8_ability_irw.csv is block-aligned)

blocks_of <- function(X) {
  obs <- which(!is.na(as.matrix(X)), arr.ind = TRUE)
  N <- nrow(X); J <- ncol(X)
  g <- igraph::graph_from_edgelist(cbind(obs[, 1], N + obs[, 2]), directed = FALSE)
  g <- igraph::add_vertices(g, max(0, N + J - igraph::vcount(g)))   # respondents with no response at the end
  igraph::components(g)$membership
}
res <- lapply(tables, function(table) {
  st <- readRDS(file.path(P4_DATA, paste0(table, ".rds")))
  X <- apply_sparse_rule(st$X, st$items$K, S6_THRESHOLD)$X   # as s8/irw_tables.R
  N <- nrow(X); J <- ncol(X)
  mem <- blocks_of(X); pb <- mem[seq_len(N)]; ib <- mem[N + seq_len(J)]
  r <- readRDS(file.path(S6_ROOT, "report_v3", "data", "tasks_s8", paste0(table, ".rds")))
  stopifnot(nrow(r$eap) == N, r$J == J)
  e <- r$eap
  ids <- sort(unique(mem))
  blk <- do.call(rbind, lapply(ids, function(b) {
    i <- which(pb == b); n <- length(i)
    ok <- n >= 3 && stats::sd(e$eap_grm[i]) > 0 && stats::sd(e$eap_gpcm[i]) > 0
    data.frame(table = table, block = b, respondents = n, items = sum(ib == b),
               items_answered = if (n) paste(sort(unique(rowSums(!is.na(X[i, , drop = FALSE])))), collapse = " ") else "",
               pearson_raw = if (ok) stats::cor(e$eap_grm[i], e$eap_gpcm[i]) else NA,
               spearman_raw = if (ok) stats::cor(e$eap_grm[i], e$eap_gpcm[i], method = "spearman") else NA)
  }))
  blk <- blk[order(-blk$respondents, -blk$items), ]; blk$block <- seq_len(nrow(blk))
  blk$reflected <- !is.na(blk$pearson_raw) & blk$pearson_raw < 0
  connected <- length(ids) == 1
  ea <- e
  if (!connected) {
    old_id <- ids[order(-tabulate(pb, max(ids))[ids], -tabulate(ib, max(ids))[ids])]   # block numbers as in blk
    for (k in which(blk$reflected)) { i <- which(pb == old_id[k]); ea$eap_gpcm[i] <- -ea$eap_gpcm[i] }
  } else {
    if (stats::cor(e$eap_grm, e$eap_gpcm) < 0) ea$eap_gpcm <- -ea$eap_gpcm   # the Stage 1 alignment
  }
  list(table = table, N = N, J = J, connected = connected, blocks = blk,
       pearson_after = stats::cor(ea$eap_grm, ea$eap_gpcm), spearman_after = stats::cor(ea$eap_grm, ea$eap_gpcm, method = "spearman"))
})

conn <- do.call(rbind, lapply(res, function(x) data.frame(
  table = x$table, N = x$N, J = x$J, connected = x$connected, blocks = nrow(x$blocks),
  block_respondents = paste(x$blocks$respondents, collapse = " "), block_items = paste(x$blocks$items, collapse = " "))))
blocks <- do.call(rbind, lapply(res, function(x) if (!x$connected) x$blocks))
ba <- do.call(rbind, lapply(res, function(x) data.frame(table = x$table, connected = x$connected, pearson_after = x$pearson_after, spearman_after = x$spearman_after)))
ba <- merge(per_old[, c("table", "N", "J", "pearson", "spearman", "reflected", "pearson_aligned", "spearman_aligned", "converged_gpcm", "imv_t", "imv_c")],
            ba, by = "table")
stopifnot(nrow(ba) == 108)
# connected tables must reproduce the Stage 1 aligned values exactly
stopifnot(all(abs(ba$pearson_after - ba$pearson_aligned)[ba$connected] < 1e-12))
ba$blocks_reflected <- vapply(ba$table, function(t) if (is.null(blocks)) 0L else sum(blocks$reflected[blocks$table == t]), 0L)
rho <- function(x, y) stats::cor(x, y, method = "spearman")
summ <- function(x, label, q) data.frame(version = label, quantity = q, median = stats::median(x), p10 = unname(stats::quantile(x, 0.1)),
                                         p90 = unname(stats::quantile(x, 0.9)), min = min(x), max = max(x),
                                         rho_imv_t = rho(x, ba$imv_t), rho_imv_c = rho(x, ba$imv_c))
sm <- rbind(summ(ba$pearson_aligned, "Stage 1 (whole-table alignment)", "pearson"), summ(ba$pearson_after, "block-aligned", "pearson"),
            summ(ba$spearman_aligned, "Stage 1 (whole-table alignment)", "spearman"), summ(ba$spearman_after, "block-aligned", "spearman"))

cat(sprintf("Connected: %d of 108 tables. Disconnected: %d\n", sum(conn$connected), sum(!conn$connected)))
print(conn[!conn$connected, ], row.names = FALSE)
if (!is.null(blocks)) { cat("\nBlocks of the disconnected tables:\n"); print(blocks, digits = 4, row.names = FALSE) }
cat("\nTables affected (disconnected):\n")
print(ba[!ba$connected, c("table", "N", "J", "pearson_aligned", "pearson_after", "spearman_aligned", "spearman_after", "blocks_reflected", "converged_gpcm")], digits = 4, row.names = FALSE)
cat("\nStage 1 summary before and after:\n"); print(sm, digits = 4, row.names = FALSE)
utils::write.csv(conn, file.path(TAB, outs[1]), row.names = FALSE)
utils::write.csv(if (is.null(blocks)) data.frame() else blocks, file.path(TAB, outs[2]), row.names = FALSE)
utils::write.csv(ba, file.path(TAB, outs[3]), row.names = FALSE)
utils::write.csv(sm, file.path(TAB, outs[4]), row.names = FALSE)
cat("wrote", paste0("report_v3/tables/", outs), "\n")
