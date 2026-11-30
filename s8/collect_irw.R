# collect_irw.R -- S8 Stage 1 collector: agreement of
# GRM and GPCM ability estimates in the 108 IRW tables of S6 Part C.
#
# Usage: Rscript s8/collect_irw.R [--in DIR]
# Inputs: DIR/<table>.rds from s8/irw_tables.R (default report_v3/data/tasks_s8);
# report_v3/data/s4_values.csv for each table's IMV(GPCM, GRM) as S5 uses it
# (comparison gpcm_grm, polytomous items, mean over folds; positive when the
# GRM predicts better).
# Per table, over all respondents:
#   pearson, spearman   correlation of the two sets of EAP estimates
#   std_diff            mean |EAP_GRM - EAP_GPCM| / mean posterior SD, the SD
#                       averaged over both models and all respondents
#   decile_move         share of respondents whose decile differs; deciles are
#                       cut at each model's own sample deciles (ties fall in
#                       the same decile)
#   precision_ratio     mean posterior SD under the GPCM / under the GRM
# The direction of a full-data mirt scale is not identified: a fit and its mirror
# image predict identically. The suffix _aligned marks quantities computed after
# block alignment, the Stage 1 result of record: the
# respondent-by-item graph of observed responses (table prepared as in
# s8/irw_tables.R) is split into connected blocks, as in s8/connectivity.R, and the
# GPCM EAPs are reflected within each block of 3 or more respondents in which they
# correlate negatively with the GRM EAPs. For a connected table this is the earlier
# whole-table alignment. Columns: blocks, blocks_reflected, alignment ("none",
# "whole table" for a connected table, "within blocks" for a disconnected one), and
# reflected (any reflection applied). The quantities without the suffix are as the
# spec defines them. The earlier whole-table results are kept as
# s8_ability_irw_wholetable.csv and s8_ability_irw_summary_wholetable.csv.
# Outputs (report_v3/tables/):
#   s8_ability_irw.csv          one row per table, with the S5 values and the fits
#   s8_ability_irw_summary.csv  median, 10th and 90th percentile of each quantity
#       across tables, and its Spearman correlation across tables with the
#       table's IMV(GPCM, GRM) on omega_t and omega_c, signed and absolute
#   s8_gates.csv                the quadrature-and-prior gate, one row per fit

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
in_dir <- opt("in", file.path(ROOT, "report_v3", "data", "tasks_s8"))
TAB <- file.path(ROOT, "report_v3", "tables")
sample <- utils::read.csv(file.path(TAB, "s6_irw_sample.csv"), stringsAsFactors = FALSE)
files <- file.path(in_dir, paste0(sample$table, ".rds"))
if (!all(file.exists(files))) stop(sprintf("%d of %d table files in %s: run what is missing first", sum(file.exists(files)), length(files), in_dir))
res <- lapply(files, readRDS)

source(file.path(ROOT, "s8", "common.R"))   # s8_agree
S6_ROOT <- ROOT; source(file.path(ROOT, "s6", "common.R"))   # P4_DATA, apply_sparse_rule, S6_THRESHOLD
blocks_of <- function(table, N) {   # block of each respondent, as s8/connectivity.R
  st <- readRDS(file.path(P4_DATA, paste0(table, ".rds")))
  X <- apply_sparse_rule(st$X, st$items$K, S6_THRESHOLD)$X
  stopifnot(nrow(X) == N)
  obs <- which(!is.na(as.matrix(X)), arr.ind = TRUE)
  g <- igraph::graph_from_edgelist(cbind(obs[, 1], N + obs[, 2]), directed = FALSE)
  g <- igraph::add_vertices(g, max(0, N + ncol(X) - igraph::vcount(g)))
  igraph::components(g)$membership[seq_len(N)]
}
per <- do.call(rbind, lapply(res, function(r) {
  e <- r$eap; pb <- blocks_of(r$table, nrow(e)); ea <- e; nrefl <- 0L
  for (b in unique(pb)) {
    i <- which(pb == b)
    if (length(i) >= 3 && stats::sd(e$eap_grm[i]) > 0 && stats::sd(e$eap_gpcm[i]) > 0 &&
        stats::cor(e$eap_grm[i], e$eap_gpcm[i]) < 0) { ea$eap_gpcm[i] <- -e$eap_gpcm[i]; nrefl <- nrefl + 1L }
  }
  nb <- length(unique(pb)); refl <- nrefl > 0
  raw <- s8_agree(e); al <- s8_agree(ea)
  data.frame(table = r$table, N = r$N, J = r$J, J_poly = r$J_poly,
             pearson = raw[["pearson"]], spearman = raw[["spearman"]],
             mean_abs_diff = mean(abs(e$eap_grm - e$eap_gpcm)), mean_sd = mean(c(e$sd_grm, e$sd_gpcm)),
             std_diff = raw[["std_diff"]], decile_move = raw[["decile_move"]], precision_ratio = raw[["precision_ratio"]],
             converged_grm = r$fits$converged[1], converged_gpcm = r$fits$converged[2],
             refit_grm = r$fits$refit_nlminb[1] | r$fits$refit_unscored[1], refit_gpcm = r$fits$refit_nlminb[2] | r$fits$refit_unscored[2],
             blocks = nb, blocks_reflected = nrefl,
             alignment = if (!refl) "none" else if (nb == 1) "whole table" else "within blocks",
             reflected = refl, pearson_aligned = al[["pearson"]], spearman_aligned = al[["spearman"]],
             std_diff_aligned = al[["std_diff"]], decile_move_aligned = al[["decile_move"]])
}))
v4 <- utils::read.csv(file.path(ROOT, "report_v3", "data", "s4_values.csv"), stringsAsFactors = FALSE)
v4 <- v4[v4$comparison == "gpcm_grm" & v4$scope == "poly", ]
per$imv_t <- v4$mean[v4$type == "t"][match(per$table, v4$table[v4$type == "t"])]
per$imv_c <- v4$mean[v4$type == "c"][match(per$table, v4$table[v4$type == "c"])]
stopifnot(nrow(per) == 108, !anyNA(per$imv_t), !anyNA(per$imv_c))
per <- cbind(per, sample[match(per$table, sample$table), c("J_stratum", "N_stratum")])
utils::write.csv(per, file.path(TAB, "s8_ability_irw.csv"), row.names = FALSE)

Q <- c("pearson", "spearman", "std_diff", "decile_move", "precision_ratio",
       "pearson_aligned", "spearman_aligned", "std_diff_aligned", "decile_move_aligned")
rho <- function(x, y) stats::cor(x, y, method = "spearman")
sm <- do.call(rbind, lapply(Q, function(q) {
  x <- per[[q]]
  data.frame(quantity = q, median = stats::median(x), p10 = unname(stats::quantile(x, 0.1)), p90 = unname(stats::quantile(x, 0.9)),
             min = min(x), max = max(x), rho_imv_t = rho(x, per$imv_t), rho_imv_c = rho(x, per$imv_c),
             rho_abs_imv_t = rho(x, abs(per$imv_t)), rho_abs_imv_c = rho(x, abs(per$imv_c)))
}))
utils::write.csv(sm, file.path(TAB, "s8_ability_irw_summary.csv"), row.names = FALSE)
gates <- do.call(rbind, lapply(res, `[[`, "gate"))
utils::write.csv(gates, file.path(TAB, "s8_gates.csv"), row.names = FALSE)
fits <- do.call(rbind, lapply(res, `[[`, "fits"))

cat(sprintf("Gate (quadrature and prior): %d of %d fits pass; max |EAP diff| %.1e, max |SD diff| %.1e\n",
            sum(gates$pass), nrow(gates), max(gates$max_eap_diff), max(gates$max_sd_diff)))
cat(sprintf("Reflected as a whole table: %s\nReflected within blocks: %s\n",
            paste(per$table[per$alignment == "whole table"], collapse = ", "), paste(per$table[per$alignment == "within blocks"], collapse = ", ")))
cat(sprintf("Fits: %d not converged, %d refit with nlminb, %.1f CPU min\n", sum(!fits$converged),
            sum(fits$refit_nlminb | fits$refit_unscored), sum(fits$seconds) / 60))
print(sm, digits = 3, row.names = FALSE)
