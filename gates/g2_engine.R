# g2_engine.R -- gate G2: the package's imv_c()
# and imv_t() with sigma = 1e-6 against R/imv_poly.R on the Phase 0 identity
# datasets, and the package's own test-imv-paper.R.
#
# The datasets are those of tests/test_identities.R (gates/identity_data.R):
# 25 K = 2 datasets, the K = 3 and 5 permutation datasets with their 20
# relabelings each, the two reversal datasets (and their reversals), the K = 5
# pair-symmetry dataset and the 198 old-versus-new datasets. On each, the package (default weights; and weights = "legacy")
# is compared with the repository code (omega_c "pairs" single-stage, omega_t
# "varadj"; and omega_c "either" two-stage, omega_t "category"), at the index
# and at the component (pair, cut) level. Pass: every difference below 1e-12,
# and test-imv-paper.R passes.
#
# Usage: Rscript gates/g2_engine.R [path to the imv source at commit ff9cb67]
# (the source is needed only for tests/testthat/test-imv-paper.R)

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("ROOT", normalizePath(file.path(here, "..")), envir = globalenv())
})
setwd(ROOT)
for (f in c("imv_core.R", "imv_poly.R", "simulators.R", "imv_pkg.R")) source(file.path(ROOT, "R", f))
source(file.path(ROOT, "gates", "identity_data.R"))
load_imv_pkg(ROOT)
OUT <- file.path(ROOT, "report_v3", "gates")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
SIG <- 1e-6
TOL <- 1e-12

rows <- list()
#' Compare the package with the repository code on one dataset.
compare <- function(set, x, P0, P1, K) {
  pc <- quiet_imv(imv_c(x, P0, P1, K = K, sigma = SIG))$value
  pt <- quiet_imv(imv_t(x, P0, P1, K = K, sigma = SIG))$value
  lc <- quiet_imv(imv_c(x, P0, P1, K = K, sigma = SIG, weights = "legacy"))$value
  lt <- quiet_imv(imv_t(x, P0, P1, K = K, sigma = SIG, weights = "legacy"))$value
  rc <- omega_c(x, P0, P1, K, weights = "pairs")
  rt <- omega_t(x, P0, P1, K, weights = "varadj")
  re <- omega_c(x, P0, P1, K, weights = "either")
  rk <- omega_t(x, P0, P1, K, weights = "category")
  d <- function(a, b) if (is.na(a) && is.na(b)) 0 else abs(a - b)
  dcomp <- function(a, b) {
    both <- is.na(a) & is.na(b)
    if (any(xor(is.na(a), is.na(b)))) return(Inf)
    if (all(both)) 0 else max(abs(a - b)[!both])
  }
  rows[[length(rows) + 1]] <<- data.frame(
    set = set, K = K, N = length(x),
    omega_c = d(as.numeric(pc), as.numeric(rc)),
    omega_t = d(as.numeric(pt), as.numeric(rt)),
    omega_c_legacy_vs_either_2s = d(as.numeric(lc), attr(re, "two_stage")),
    omega_t_legacy_vs_category = d(as.numeric(lt), as.numeric(rk)),
    pair_components = dcomp(attr(pc, "components")$omega, attr(rc, "pairs")$omega),
    cut_components = dcomp(attr(pt, "components")$omega, attr(rt, "thresholds")$omega),
    binary = if (K == 2) d(pkg_imv_bin(x, P0[, 2], P1[, 2], SIG), as.numeric(imv_bin(x, P0[, 2], P1[, 2]))) else NA_real_)
}

replay <- list()
# --- the datasets of tests/test_identities.R ------------------------------------------
for (d in identity_datasets()) {
  compare(if (d$set == "permutation") paste0("permutation", if (is.null(d$perm)) " (identity labels)" else " (relabelled)") else d$set,
          d$x, d$P0, d$P1, d$K)
  if (d$set == "reversal") compare("reversal (reversed)", d$K - 1 - d$x, d$P0[, d$K:1], d$P1[, d$K:1], d$K)
  if (d$set == "old versus new") replay[[length(replay) + 1]] <- as.numeric(omega_c(d$x, d$P0, d$P1, d$K, "pairs"))
}

# the replay reproduces the stored datasets: the repository's omega_c on them equals
# report/tables/identities_old_vs_new.csv (written by tests/test_identities.R)
stored <- utils::read.csv(file.path(ROOT, "report", "tables", "identities_old_vs_new.csv"))$new_omega_c_pairs
replay_diff <- if (length(stored) == length(replay)) max(abs(unlist(replay) - stored)) else Inf
message(sprintf("replayed old-versus-new datasets: %d (stored %d), max |omega_c - stored| = %.2e",
                length(replay), length(stored), replay_diff))

res <- do.call(rbind, rows)
cols <- c("omega_c", "omega_t", "omega_c_legacy_vs_either_2s", "omega_t_legacy_vs_category",
          "pair_components", "cut_components", "binary")
res$max_abs_diff <- apply(res[cols], 1, max, na.rm = TRUE)
utils::write.csv(res, file.path(OUT, "g2_datasets.csv"), row.names = FALSE)
summ <- do.call(rbind, lapply(split(res, res$set), function(d) data.frame(
  set = d$set[1], n_datasets = nrow(d), t(vapply(cols, function(cl) suppressWarnings(max(d[[cl]], na.rm = TRUE)), 0)))))
summ[sapply(summ, is.numeric)] <- lapply(summ[sapply(summ, is.numeric)], function(v) ifelse(is.finite(v), v, NA))
utils::write.csv(summ, file.path(OUT, "g2_summary.csv"), row.names = FALSE)
print(summ)

# --- the package's own test-imv-paper.R ----------------------------------------------
src <- commandArgs(trailingOnly = TRUE)[1]
paper_test <- NA
if (!is.na(src)) {
  sha <- system2("git", c("-C", shQuote(src), "rev-parse", "HEAD"), stdout = TRUE)
  if (!identical(sha, IMV_SHA)) stop("imv source at ", src, " is at ", sha, ", not ", IMV_SHA)
  tr <- as.data.frame(testthat::test_dir(file.path(src, "tests", "testthat"), filter = "imv-paper",
                                         package = "imv", load_package = "installed",
                                         reporter = "summary", stop_on_failure = FALSE))
  paper_test <- sum(tr$failed) == 0 && sum(tr$error) == 0 && sum(tr$skipped) == 0
  utils::write.csv(tr[, c("file", "test", "nb", "failed", "skipped", "error", "warning")],
                   file.path(OUT, "g2_package_test.csv"), row.names = FALSE)
}
worst <- max(res$max_abs_diff)
message(sprintf("G2: %d datasets (replay check %.1e); largest difference %.2e (tolerance %g): %s. test-imv-paper.R: %s",
                nrow(res), replay_diff, worst, TOL, if (worst < TOL) "pass" else "FAIL",
                if (is.na(paper_test)) "not run" else if (paper_test) "pass" else "FAIL"))
