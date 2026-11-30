# collect.R -- combine S2 or S3 task files into a few tables (as phase3/collect.R).
#
# Usage: Rscript s23/collect.R --study S2 --reps 200 [--cores 8] [--out dir]
# Reads every completed task file and writes to $S23_OUT (default
# report_v3/data; --out overrides):
#   S2: s2_estimates.rds   test-level values: comparison x index x scope x
#                          estimator (default, pooled, parallel) per replication
#       s2_item_imv.rds    item-level values, pooled and parallel
#       s2_merge.rds       D4 record per item (realized K, categories merged)
#       s2_cv_fits.rds     fold fits: converged, iterations, D7 refit
#       s2_fits.rds, s2_ic.rds, s2_timing.rds
#       partA_replication_summary.rds  one row per replication in the layout of
#           phase3/analyze_A.R, so figures/ can read it: t.<role>, c1.<role> are
#           the package default (cv_imv, all items); .pooled and .parallel
#           suffixes the other estimators; oracle, insample and overfit come from
#           the parallel draw; c2.<role> (two-stage omega_c) from pooled
#           predictions, since imv() has no two-stage index. Plus the merge flags.
#   S3: partB_items.rds    one row per item (premiums, boundary profiles, order
#                          recovery, Indices 5 and 6, realized K, planted_survived)
#       partB0_boot_grm.rds GRM minimum-boundary bootstrap per item
#       partB0_boot_nrm.rds NRM boundary bootstrap per item and boundary
#       s3_merge.rds, s3_cv_fits.rds, s3_timing.rds
# Missing tasks are reported, not fatal.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
study <- opt("study", NA); R <- as.integer(opt("reps", NA))
cores <- as.integer(opt("cores", Sys.getenv("SLURM_CPUS_PER_TASK", max(1L, parallel::detectCores() - 1L))))
if (!study %in% c("S2", "S3") || is.na(R)) stop("usage: collect.R --study S2|S3 --reps R [--cores n] [--out dir]")
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("S23_ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
source(file.path(S23_ROOT, "s23", "design.R"))
out <- opt("out", S23_OUT)
dir.create(out, showWarnings = FALSE, recursive = TRUE)

tt <- s23_tasks(study, R)
tt <- tt[!is.na(file.size(tt$file)) & file.size(tt$file) > 0, ]
message(sprintf("collecting %d task files for %s into %s", nrow(tt), study, out))
key_cols <- if (study == "S2") c("cell", "rep", "dgm", "N", "J", "K", "profile") else c("cell", "rep", "departure", "N")

read_one <- function(i) {
  r <- readRDS(tt$file[i])
  key <- tt[i, key_cols]
  tag <- function(d) if (is.null(d) || !nrow(d)) NULL else cbind(key[rep(1, nrow(d)), , drop = FALSE], d, row.names = NULL)
  common <- list(merge = tag(r$merge), cv_fits = tag(r$cv_fits),
                 timing = tag(data.frame(t(r$timing), tries = r$cv_settings$tries, n_ood = r$cv_settings$n_ood)))
  if (study == "S2") {
    c(common, list(estimates = tag(r$estimates), item_imv = tag(r$item_imv), fits = tag(r$fits), ic = tag(r$ic)))
  } else {
    it <- r$items
    c(common, list(items = tag(it[, setdiff(names(it), c("departure", "N"))]),
                   boot_grm = tag(data.frame(item = it$item, min_adj_grm = it$min_adj_grm, lo = it$min_adj_grm_lo, hi = it$min_adj_grm_hi)),
                   boot_nrm = tag(r$nrm_boundaries)))
  }
}
parts <- parallel::mclapply(seq_len(nrow(tt)), read_one, mc.cores = cores)
bad <- vapply(parts, function(p) is.null(p) || inherits(p, "try-error"), TRUE)
if (any(bad)) parts[bad] <- lapply(which(bad), function(i) try(read_one(i), silent = TRUE))
bad <- vapply(parts, function(p) is.null(p) || inherits(p, "try-error"), TRUE)
if (any(bad)) stop(sum(bad), " task files could not be read, e.g. ", tt$file[which(bad)[1]])

names_out <- if (study == "S2") c(estimates = "s2_estimates", item_imv = "s2_item_imv", merge = "s2_merge", cv_fits = "s2_cv_fits",
                                  fits = "s2_fits", ic = "s2_ic", timing = "s2_timing") else
             c(items = "partB_items", boot_grm = "partB0_boot_grm", boot_nrm = "partB0_boot_nrm",
                    merge = "s3_merge", cv_fits = "s3_cv_fits", timing = "s3_timing")
tabs <- list()
for (nm in names(names_out)) {
  d <- do.call(rbind, lapply(parts, `[[`, nm))
  if (is.null(d)) next
  saveRDS(d, file.path(out, paste0(names_out[[nm]], ".rds")))
  message(sprintf("  %s.rds: %d rows", names_out[[nm]], nrow(d)))
  if (nm %in% c("estimates", "ic", "merge")) tabs[[nm]] <- d
}
rm(parts); invisible(gc())

if (study == "S2") {
  # one row per replication, in the layout of phase3/analyze_A.R
  keys <- key_cols
  e <- tabs$estimates
  e <- e[e$scope == "all", ]
  wrong <- ifelse(e$dgm == "grm", "gpcm", "grm")
  e$role <- ifelse(e$comparison == paste0("ctt_", e$dgm), "ctt_true",
            ifelse(e$comparison == paste0(wrong, "_", e$dgm), "wrong_true",
            ifelse(e$comparison == paste0(e$dgm, "_nrm"), "true_nrm",
            ifelse(e$comparison == paste0("ctt_", wrong), "ctt_wrong",
            ifelse(e$comparison == "ctt_nrm", "ctt_nrm",
            ifelse(e$comparison %in% c("oracle", "insample"), e$comparison, NA_character_))))))
  e <- e[!is.na(e$role), ]
  e$ix <- c(c = "c1", t = "t")[e$index]
  e$col <- paste0(e$ix, ".", e$role, ifelse(e$estimator == "default" | e$role %in% c("oracle", "insample"), "", paste0(".", e$estimator)))
  wide <- reshape(e[, c(keys, "col", "value")], idvar = keys, timevar = "col", direction = "wide")
  names(wide) <- sub("^value\\.", "", names(wide))
  # two-stage omega_c from the pooled out-of-fold item values
  ii <- readRDS(file.path(out, "s2_item_imv.rds"))
  ii <- ii[ii$estimator == "pooled", ]
  c2 <- aggregate(cbind(v = c2 * n, n = n) ~ cell + rep + comparison, ii, sum)
  c2$c2 <- c2$v / c2$n
  wr <- ifelse(wide$dgm == "grm", "gpcm", "grm")
  cmp <- list(ctt_true = paste0("ctt_", wide$dgm), wrong_true = paste0(wr, "_", wide$dgm), true_nrm = paste0(wide$dgm, "_nrm"))
  for (role in names(cmp)) {
    wide[[paste0("c2.", role)]] <- c2$c2[match(paste(wide$cell, wide$rep, cmp[[role]]), paste(c2$cell, c2$rep, c2$comparison))]
  }
  for (ix in c("c1", "t")) wide[[paste0(ix, ".overfit")]] <- wide[[paste0(ix, ".insample")]] - wide[[paste0(ix, ".ctt_true.parallel")]]
  wide <- merge(wide, tabs$ic, by = keys)
  m <- tabs$merge
  mf <- aggregate(cbind(n_items_merged = merged != "", n_dichotomized = dichotomized, n_dropped = dropped) ~ cell + rep, m, sum)
  wide <- merge(wide, mf, by = c("cell", "rep"))
  wide$any_merged <- wide$n_items_merged > 0
  wide$true_is_grm <- wide$dgm == "grm"
  wide$bic_decisive <- abs(wide$dBIC) > 10
  wide$aic_decisive <- abs(wide$dAIC) > 4
  wide$vuong_decisive <- wide$vuong_p < 0.05
  wide$bic_correct <- (wide$dBIC < 0) == wide$true_is_grm
  wide$aic_correct <- (wide$dAIC < 0) == wide$true_is_grm
  wide$vuong_correct <- (wide$vuong_stat > 0) == wide$true_is_grm
  wide <- wide[order(wide$cell, wide$rep), ]
  saveRDS(wide, file.path(out, "partA_replication_summary.rds"))
  message(sprintf("  partA_replication_summary.rds: %d rows", nrow(wide)))
}
