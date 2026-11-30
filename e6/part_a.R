# part_a.R -- E6 Part A: shift curves.
#
# Usage: Rscript e6/part_a.R
# Baseline: the true item with perturbed parameters; enhanced: the true item;
# population values by quadrature (e6/common.R). Perturbations: common shift
# (every location parameter + delta), single shift (the location parameter
# nearest zero, lower index on a tie), slope (a x exp(delta)); delta from 0 to
# 0.35 by 0.005, and also negative for items with b = 1 or c = 1.5. Indices:
# the dichotomous IMV for 2PL items (index "imv"), omega_t and omega_c otherwise.
# Outputs in report_v3/tables/:
#   e6_shift_curves.csv   one row per item, perturbation, sign, delta, index:
#                         exact IMV and the Claim 1 / Claim 3 approximation
#   e6_shift_targets.csv  one row per item, perturbation, sign, index: IMV /
#                         delta^2 at 0.05, exact / approximation at 0.05, 0.10,
#                         0.20, and |delta| at which the IMV equals each target
#                         (NA when not reached by 0.35)

ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(ROOT, "e6", "common.R"))
CORES <- max(1L, parallel::detectCores() - 1L)
GRID <- seq(0, 0.35, by = 0.005)
TARGETS <- c(0.0004, 0.0005, 0.001, 0.0044, 0.0057, 0.01)

items <- e6_items()
jobs <- do.call(rbind, lapply(seq_along(items), function(i) {
  signs <- if (items[[i]]$c != 0) c(1, -1) else 1
  expand.grid(i = i, perturbation = c("common", "single", "slope"), sign = signs, stringsAsFactors = FALSE)
}))

value <- function(it, type, d) {
  v <- pop_imv(it, perturb(it, type, d))
  if (it$family == "2PL") c(imv = v$omega_t, approx_imv = v$approx_t)
  else c(omega_t = v$omega_t, omega_c = v$omega_c, approx_omega_t = v$approx_t, approx_omega_c = v$approx_c)
}

res <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  it <- items[[jobs$i[j]]]; type <- jobs$perturbation[j]; sg <- jobs$sign[j]
  vals <- t(vapply(GRID, function(d) value(it, type, sg * d), value(it, type, 0)))
  idx <- grep("^approx_", colnames(vals), value = TRUE, invert = TRUE)
  key <- data.frame(item = it$id, family = it$family, K = it$K, a = it$a, c = it$c, perturbation = type, sign = sg)
  curves <- do.call(rbind, lapply(idx, function(ix)
    cbind(key, delta = sg * GRID, index = ix, imv = vals[, ix], approx = vals[, paste0("approx_", ix)])))
  at <- function(ix, d) vals[abs(GRID - d) < 1e-9, ix]
  targets <- do.call(rbind, lapply(idx, function(ix) {
    f <- function(d) value(it, type, sg * d)[[ix]]
    cross <- vapply(TARGETS, function(tg) {
      k <- which(vals[-1, ix] >= tg & vals[-length(GRID), ix] < tg)[1]   # first grid interval in which the curve reaches tg
      if (is.na(k)) NA_real_ else stats::uniroot(function(d) f(d) - tg, GRID[c(k, k + 1)], tol = 1e-10)$root
    }, 0)
    cbind(key, index = ix, coef_at_0.05 = at(ix, 0.05) / 0.05^2,
          ratio_0.05 = at(ix, 0.05) / at(paste0("approx_", ix), 0.05), ratio_0.10 = at(ix, 0.10) / at(paste0("approx_", ix), 0.10),
          ratio_0.20 = at(ix, 0.20) / at(paste0("approx_", ix), 0.20),
          as.data.frame(setNames(as.list(cross), paste0("delta_at_", formatC(TARGETS, format = "fg")))))
  }))
  list(curves = curves, targets = targets)
}, mc.cores = CORES)
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) stop("Part A failed for ", sum(bad), " jobs: ", as.character(res[[which(bad)[1]]]))
write_e6(do.call(rbind, lapply(res, `[[`, "curves")), "e6_shift_curves.csv")
write_e6(do.call(rbind, lapply(res, `[[`, "targets")), "e6_shift_targets.csv")
