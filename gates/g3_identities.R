# g3_identities.R -- gate G3: the Phase 0
# identity checks (tests/test_identities.R, tests/test_weights.R) rerun on
# the package engine at its defaults (sigma = 1e-4).
#
# Checks, each on the Phase 0 datasets and with the Phase 0 tolerances:
#   reduction    at K = 2, imv_c() and imv_t() (default and legacy weights)
#                equal imv.binary() (25 datasets; < 1e-12)
#   permutation  imv_c() (single-stage, two-stage, legacy) is unchanged by
#                every relabeling (< 1e-12); imv_t() changes under every
#                non-reversal relabeling (> 1e-6)
#   reversal     imv_t() (default weights, and the pairs weights from its
#                components) is unchanged by k -> K-1-k (< 1e-12); the legacy
#                (category-count) imv_t() is not (> 1e-6)
#   collapse     tests/test_weights.R's design and limits (in-sample baseline,
#                one draw of 200,000, s1/collapse_lib.R): each default index
#                tends to the merged item's index; the legacy weights tend to
#                their known limits; the two discontinuous alternatives at
#                K = 5 do not converge.
#
# Usage: Rscript gates/g3_identities.R   (writes report_v3/gates/g3_*.csv)

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("ROOT", normalizePath(file.path(here, "..")), envir = globalenv())
})
setwd(ROOT)
for (f in c("imv_core.R", "imv_poly.R", "simulators.R", "imv_pkg.R")) source(file.path(ROOT, "R", f))
source(file.path(ROOT, "gates", "identity_data.R"))
source(file.path(ROOT, "s1", "collapse_lib.R"))
load_imv_pkg(ROOT)
OUT <- file.path(ROOT, "report_v3", "gates")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
N_CORES <- max(1L, parallel::detectCores() - 1L)

checks <- data.frame(check = character(), observed = numeric(), criterion = character(), pass = logical())
add_check <- function(name, observed, criterion, pass) {
  checks[nrow(checks) + 1, ] <<- list(name, observed, criterion, isTRUE(pass))
  message(sprintf("[%s] %s: %.3g (%s)", if (isTRUE(pass)) "PASS" else "FAIL", name, observed, criterion))
}

#' Every package index of one dataset.
indices <- function(x, P0, P1, K) {
  v <- pkg_polytomous_imv(x, P0, P1, K)
  c(v[c("omega_c1", "omega_c2", "omega_t", "omega_t_pairs")], as.list(pkg_legacy_imv(x, P0, P1, K)))
}

ds <- identity_datasets()

# --- reduction at K = 2 -------------------------------------------------------------
k2 <- vapply(Filter(function(d) d$set == "K = 2 identity", ds), function(d) {
  ref <- pkg_imv_bin(d$x, d$P0[, 2], d$P1[, 2])
  max(abs(unlist(indices(d$x, d$P0, d$P1, 2)) - ref))
}, 0)
add_check("K = 2: imv_c = imv_t = imv.binary (default and legacy weights, single- and two-stage)",
          max(k2), "< 1e-12", max(k2) < 1e-12)

# --- permutation and reversal -----------------------------------------------------------
perm <- do.call(rbind, lapply(seq_along(ds), function(i) {
  d <- ds[[i]]
  if (d$set != "permutation" || is.null(d$perm)) return(NULL)
  b <- ds[[d$base]]
  v <- unlist(indices(d$x, d$P0, d$P1, d$K)); v0 <- unlist(indices(b$x, b$P0, b$P1, b$K))
  data.frame(K = d$K, perm = paste(d$perm, collapse = ""), reversal = all(d$perm == (d$K - 1):0),
             d_c = max(abs(v[c("omega_c1", "omega_c2", "omega_c_legacy")] - v0[c("omega_c1", "omega_c2", "omega_c_legacy")])),
             d_t = abs(v[["omega_t"]] - v0[["omega_t"]]))
}))
utils::write.csv(perm, file.path(OUT, "g3_permutation.csv"), row.names = FALSE)
add_check("permutation: imv_c invariant (default single- and two-stage, legacy)", max(perm$d_c), "< 1e-12", max(perm$d_c) < 1e-12)
add_check("permutation: imv_t changes under every non-reversal relabeling", min(perm$d_t[!perm$reversal]),
          "> 1e-6", min(perm$d_t[!perm$reversal]) > 1e-6)
rev <- do.call(rbind, lapply(Filter(function(d) d$set == "reversal", ds), function(d) {
  K <- d$K
  v <- unlist(indices(d$x, d$P0, d$P1, K)); vr <- unlist(indices(K - 1 - d$x, d$P0[, K:1], d$P1[, K:1], K))
  data.frame(K = K, d_t = abs(v[["omega_t"]] - vr[["omega_t"]]), d_t_pairs = abs(v[["omega_t_pairs"]] - vr[["omega_t_pairs"]]),
             d_t_legacy = abs(v[["omega_t_legacy"]] - vr[["omega_t_legacy"]]))
}))
add_check("reversal: imv_t (default) invariant", max(rev$d_t), "< 1e-12", max(rev$d_t) < 1e-12)
add_check("reversal: imv_t with pairs weights (components) invariant", max(rev$d_t_pairs), "< 1e-12", max(rev$d_t_pairs) < 1e-12)
add_check("reversal: imv_t (legacy, category counts) not invariant", min(rev$d_t_legacy), "> 1e-6", min(rev$d_t_legacy) > 1e-6)

# --- collapse limits (in sample, as in Phase 0) --------------------------------------------
tabs <- collapse_tables(oos = FALSE, cores = N_CORES)
lim <- collapse_limits(tabs)
utils::write.csv(tabs$k3, file.path(OUT, "g3_collapse_k3.csv"), row.names = FALSE)
utils::write.csv(tabs$k5, file.path(OUT, "g3_collapse_k5.csv"), row.names = FALSE)
utils::write.csv(lim, file.path(OUT, "g3_collapse_limits.csv"), row.names = FALSE)
for (i in seq_len(nrow(lim))) {
  add_check(sprintf("collapse, %s: %s", lim$sequence[i], lim$quantity[i]),
            if (is.na(lim$extrapolated_limit[i])) lim$ratio_smallest_f[i] else lim$extrapolated_limit[i],
            sprintf("%s %.4f (tol 0.02)", lim$expected[i], lim$limit[i]), lim$pass[i])
}

utils::write.csv(checks, file.path(OUT, "g3_checks.csv"), row.names = FALSE)
message(sprintf("G3: %d checks, %d pass, %d fail", nrow(checks), sum(checks$pass), sum(!checks$pass)))
