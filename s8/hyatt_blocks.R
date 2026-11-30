# hyatt_blocks.R -- S8 Stage 1 follow-up: hyatt_2023_aggression_aeq splits into disconnected blocks of
# respondents and items (s8/connectivity.R). For the GRM fit and each GPCM start
# in s8_hyatt_starts.csv, the Pearson and Spearman correlation of the GPCM EAPs
# with the GRM EAPs within each block, raw (sign as estimated) and after
# reflecting the GPCM within each block whose correlation is negative, and over
# the whole table after that block alignment.
# Usage: Rscript s8/hyatt_blocks.R
# Inputs: report_v3/data/s8_hyatt_starts_eaps.rds (s8/hyatt_starts.R --eaps),
#   report_v3/tables/s8_connectivity_blocks.csv (block sizes, to check the blocks).
# Output (new): report_v3/tables/s8_hyatt_blocks.csv
S6_ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(S6_ROOT, "s6", "common.R"))
TAB <- file.path(S6_ROOT, "report_v3", "tables"); OUT <- file.path(TAB, "s8_hyatt_blocks.csv")
if (file.exists(OUT)) stop(OUT, " exists: not overwritten")
table <- "hyatt_2023_aggression_aeq"
st <- readRDS(file.path(P4_DATA, paste0(table, ".rds")))
X <- apply_sparse_rule(st$X, st$items$K, S6_THRESHOLD)$X   # as s8/irw_tables.R
N <- nrow(X); J <- ncol(X)
obs <- which(!is.na(as.matrix(X)), arr.ind = TRUE)
mem <- igraph::components(igraph::graph_from_edgelist(cbind(obs[, 1], N + obs[, 2]), directed = FALSE))$membership
pb <- mem[seq_len(N)]; ib <- mem[N + seq_len(J)]
sizes <- sort(tabulate(pb), decreasing = TRUE)
bk <- utils::read.csv(file.path(TAB, "s8_connectivity_blocks.csv"), stringsAsFactors = FALSE)
stopifnot(identical(as.integer(sizes), as.integer(bk$respondents[bk$table == table])))
ord <- order(-tabulate(pb), -tabulate(ib)); blk <- match(pb, ord)   # block 1 = largest, as in s8_connectivity_blocks.csv
E <- readRDS(file.path(S6_ROOT, "report_v3", "data", "s8_hyatt_starts_eaps.rds"))
stopifnot(nrow(E$eaps) == N)
g <- E$eaps$grm
out <- do.call(rbind, lapply(names(E$eaps)[-1], function(fit) {
  p <- E$eaps[[fit]]; pa <- p
  rows <- do.call(rbind, lapply(sort(unique(blk)), function(b) {
    i <- which(blk == b); r <- stats::cor(g[i], p[i]); if (r < 0) pa[i] <<- -p[i]
    data.frame(fit = fit, block = b, respondents = length(i), items = sum(ord[b] == ib),
               pearson_raw = r, spearman_raw = stats::cor(g[i], p[i], method = "spearman"), reflected = r < 0)
  }))
  rbind(rows, data.frame(fit = fit, block = "all, block-aligned", respondents = N, items = J,
                         pearson_raw = stats::cor(g, pa), spearman_raw = stats::cor(g, pa, method = "spearman"), reflected = NA))
}))
names(out)[names(out) == "pearson_raw"] <- "pearson"; names(out)[names(out) == "spearman_raw"] <- "spearman"
runs <- E$runs[E$runs$model == "gpcm", ]
out$logLik <- runs$logLik[match(out$fit, paste0("gpcm_", runs$start, "_", runs$ncycles))]
utils::write.csv(out, OUT, row.names = FALSE)
print(out, digits = 4, row.names = FALSE)
cat("wrote report_v3/tables/s8_hyatt_blocks.csv\n")
