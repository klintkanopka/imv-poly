# gates.R -- study S6: draw the Part C sample and run validation gates M1 to
# M3 (on Torch, before any production array).
#
# Usage: Rscript s6/gates.R [--cores 8]
#   M1  the posterior mean from the S6 quadrature weights (s6_posterior)
#       reproduces mirt's EAP (fscores) for the same fit, to 1e-6: every fold-1
#       fit of the gate cases (GRM, GPCM, NRM; S2 and S4 data). The posterior
#       SD against fscores' SE is reported (not a gate).
#   M2  the plug-in values of the S6 code reproduce, to 1e-10, the stored S2
#       values of the same cell, replication and seed (task files in
#       $SCRATCH_BASE/tasks_v3/S2, else report_v3/data/s2_estimates.rds):
#       default and pooled estimates and fold-item values; and the stored S4
#       values of the same table ($SCRATCH_BASE/s4_v3/<table>.rds): table
#       values, pooled item values (c1, c2, t) and fold-item values.
#   M3  with the known ability as a point mass (W the identity, nodes the
#       generating thetas), the marginal prediction equals the plug-in
#       prediction at those thetas to 1e-12, and so do the IMVs scored from
#       them (fold-1 held-out responses of the S2 gate cases).
# Writes report_v3/tables/s6_irw_sample.csv (Part C: 12 small-tier tables per
# stratum of J_poly x N, seed 606, packed into array elements of about 30
# minutes from the S4 run times), s6_gates.csv (one row per check) and
# s6_gate_timing.csv (seconds per gate case, for sizing the arrays). Exits 1
# when any check fails.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
cores <- as.integer(opt("cores", Sys.getenv("SLURM_CPUS_PER_TASK", "2")))
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("S6_ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
source(file.path(S6_ROOT, "s6", "common.R"))
TB <- file.path(S6_ROOT, "report_v3", "tables")
dir.create(TB, showWarnings = FALSE, recursive = TRUE)   # not on Torch before S6
SB <- Sys.getenv("SCRATCH_BASE")
S2_DIR <- file.path(SB, "tasks_v3", "S2")
S4_DIR <- file.path(SB, "s4_v3")

# ---- Part C sample -------------------------------------------------------------------
t4 <- utils::read.csv(file.path(S6_ROOT, "report_v3", "data", "s4_tables.csv"), stringsAsFactors = FALSE)
sm <- t4[t4$tier == "small", ]
sm$J_stratum <- ifelse(sm$J_poly <= 8, "J<=8", ifelse(sm$J_poly <= 20, "J9-20", "J>20"))
sm$N_stratum <- ifelse(sm$N < 1000, "N<1000", ifelse(sm$N <= 3000, "N1000-3000", "N>3000"))
set.seed(S6_C_SEED)
samp <- do.call(rbind, lapply(c("J<=8", "J9-20", "J>20"), function(js) do.call(rbind, lapply(c("N<1000", "N1000-3000", "N>3000"), function(ns) {
  d <- sm[sm$J_stratum == js & sm$N_stratum == ns, ]
  d <- d[order(d$table), ]
  d[sort(sample.int(nrow(d), min(S6_C_PER_STRATUM, nrow(d)))), ]
}))))
# predicted seconds: the S4 cross-validation time plus a margin for the marginal
# prediction; elements packed first-fit decreasing to 1,800 s (a longer table alone)
samp$pred_seconds <- 1.5 * samp$cv_seconds + 30
ord <- order(-samp$pred_seconds, samp$table); load <- numeric(); samp$element <- NA_integer_
for (i in ord) {
  b <- which(load + samp$pred_seconds[i] <= 1800)[1]
  if (is.na(b)) { load <- c(load, 0); b <- length(load) }
  load[b] <- load[b] + samp$pred_seconds[i]; samp$element[i] <- b - 1L
}
samp <- samp[, c("table", "J_stratum", "N_stratum", "N", "J", "J_poly", "items_merged", "items_renamed", "cv_seconds", "pred_seconds", "element")]
utils::write.csv(samp, S6_SAMPLE, row.names = FALSE)
message(sprintf("Part C sample: %d tables in %d elements; predicted %.1f CPU hours", nrow(samp), length(load), sum(samp$pred_seconds) / 3600))

# ---- gate cases ----------------------------------------------------------------------
ca <- s6_cells_A()
cid <- function(dgm, N, J, K, profile) ca$cell[ca$dgm == dgm & ca$N == N & ca$J == J & ca$K == K & ca$profile == profile]
s2_cases <- data.frame(cell = c(cid("grm", 500, 10, 3, "symmetric"), cid("gpcm", 500, 10, 3, "symmetric"),
                                cid("grm", 500, 25, 5, "symmetric"), cid("gpcm", 2500, 10, 3, "symmetric"),
                                cid("grm", 2500, 25, 7, "skewed"), cid("gpcm", 2500, 25, 5, "symmetric")),
                       rep = c(1, 1, 2, 1, 1, 2))
pick <- function(d) d$table[which.min(d$cv_seconds)]
s4_tables <- unique(c(pick(samp[samp$J_stratum == "J<=8", ]), pick(samp[samp$J_stratum == "J9-20", ]),
                      pick(samp[samp$items_merged > 0, ])))
row <- function(gate, case, quantity, a, b, tol) {
  a <- as.numeric(a); b <- as.numeric(b)
  both <- is.finite(a) & is.finite(b)
  d <- if (any(both)) max(abs(a[both] - b[both])) else NA_real_
  nam <- sum(is.finite(a) != is.finite(b))
  data.frame(gate = gate, case = case, quantity = quantity, n = sum(both), max_abs_diff = d, na_mismatch = nam,
             tolerance = tol, pass = length(a) == length(b) && any(both) && nam == 0 && d <= tol)
}
m1 <- function(case, kept) do.call(rbind, lapply(names(kept$models), function(m) {
  md <- kept$models[[m]]
  if (is.null(md)) return(data.frame(gate = "M1", case = case, quantity = paste(m, "fit failed"), n = 0, max_abs_diff = NA,
                                     na_mismatch = NA, tolerance = 1e-6, pass = FALSE))
  po <- s6_posterior(md, kept$train)
  fs <- mirt::fscores(md, method = "EAP", full.scores.SE = TRUE)
  rbind(row("M1", case, paste0(m, ": posterior mean vs fscores EAP"), po$mean, fs[, 1], 1e-6),
        transform(row("M1 (report)", case, paste0(m, ": posterior SD vs fscores SE"), po$sd, fs[, 2], 1e-6), pass = NA))
}))
# stored values in long form, for M2
long_items <- function(w) do.call(rbind, lapply(names(CV_COMPARISONS), function(cn) {
  if (!paste0(cn, "_t") %in% names(w)) return(NULL)
  data.frame(item = w$item, comparison = cn, omega_c1 = w[[paste0(cn, "_c1")]], omega_c2 = w[[paste0(cn, "_c2")]], omega_t = w[[paste0(cn, "_t")]])
}))
mrg <- function(a, b, by) merge(a, b, by = by, suffixes = c(".s6", ".stored"), all = TRUE)

gate_s2 <- function(i) {
  cs <- s2_cases[i, ]; cl <- ca[ca$cell == cs$cell, ]
  seed <- tasks("A", cs$rep)$seed[tasks("A", cs$rep)$cell == cs$cell & tasks("A", cs$rep)$rep == cs$rep]
  case <- sprintf("S2 c%03d r%d (%s N=%d J=%d K=%d %s)", cs$cell, cs$rep, cl$dgm, cl$N, cl$J, cl$K, cl$profile)
  t0 <- proc.time()[["elapsed"]]
  r <- s6_partA_rep(as.list(cl[c("dgm", "N", "J", "K", "profile")]), seed, S6_NCYCLES, keep = 1L)
  secs <- proc.time()[["elapsed"]] - t0
  out <- list(m1(case, r$kept[["1"]]))
  # M2
  f <- file.path(S2_DIR, sprintf("c%03d_r%04d.rds", cs$cell, cs$rep))
  if (file.exists(f)) {
    s <- readRDS(f); se <- s$estimates; src <- "task file"
  } else {
    se <- readRDS(file.path(S6_ROOT, "report_v3", "data", "s2_estimates.rds"))
    se <- se[se$cell == cs$cell & se$rep == cs$rep, ]; s <- NULL; src <- "s2_estimates.rds"
  }
  se <- se[se$estimator %in% c("default", "pooled"), c("comparison", "index", "scope", "estimator", "value")]
  pe <- r$estimates[r$estimates$prediction == "plugin", c("comparison", "index", "scope", "estimator", "value")]
  m <- mrg(pe, se, c("comparison", "index", "scope", "estimator"))
  out[[2]] <- row("M2", case, paste("default and pooled estimates vs", src), m$value.s6, m$value.stored, 1e-10)
  if (!is.null(s)) {
    pf <- r$fold_items[r$fold_items$prediction == "plugin", ]
    m <- mrg(pf[, c("fold", "item", "comparison", "type", "n", "value")], s$fold_items[, c("fold", "item", "comparison", "type", "n", "value")],
             c("fold", "item", "comparison", "type"))
    out[[3]] <- rbind(row("M2", case, "fold-item values vs task file", m$value.s6, m$value.stored, 1e-10),
                      row("M2", case, "fold-item n vs task file", m$n.s6, m$n.stored, 0))
  }
  # M3: known theta as a point mass, fold-1 held-out responses
  k <- r$kept[["1"]]
  dp <- di <- numeric()
  for (mn in names(k$models)) {
    md <- k$models[[mn]]
    if (is.null(md)) next
    for (it in unique(k$test$item)) {
      te <- k$test[k$test$item == it, ]
      th <- r$theta[te$id]
      itm <- mirt::extract.item(md, it)
      Pp <- mirt::probtrace(itm, matrix(th))
      Pm <- s6_marginal(diag(length(th)), th, itm)
      cats <- sort(unique(r$Xtr[, it])); Kj <- length(cats)
      xs <- match(te$resp, cats) - 1L
      P0 <- matrix(tabulate(match(k$train[[it]][!is.na(k$train[[it]])], cats), Kj) / sum(!is.na(k$train[[it]])), length(xs), Kj, byrow = TRUE)
      dp <- c(dp, max(abs(Pp - Pm)))
      di <- c(di, abs(as.numeric(quiet_imv(imv::imv_c(xs, P0, Pp, K = Kj))$value) - as.numeric(quiet_imv(imv::imv_c(xs, P0, Pm, K = Kj))$value)),
                  abs(as.numeric(quiet_imv(imv::imv_t(xs, P0, Pp, K = Kj))$value) - as.numeric(quiet_imv(imv::imv_t(xs, P0, Pm, K = Kj))$value)))
    }
  }
  out[[4]] <- rbind(row("M3", case, "point-mass marginal vs plug-in at known theta: probabilities", dp, numeric(length(dp)), 1e-12),
                    row("M3", case, "point-mass marginal vs plug-in at known theta: IMV(CTT, model), c and t", di, numeric(length(di)), 1e-12))
  list(checks = do.call(rbind, out), timing = data.frame(case = case, part = "A", N = cl$N, J = cl$J, K = cl$K, seconds = secs))
}

gate_s4 <- function(tab) {
  case <- paste("S4", tab)
  t0 <- proc.time()[["elapsed"]]
  r <- s6_partC_table(tab, keep = 1L)
  secs <- proc.time()[["elapsed"]] - t0
  s <- readRDS(file.path(S4_DIR, paste0(tab, ".rds")))
  out <- list(m1(case, r$kept[["1"]]))
  pv <- r$values[r$values$prediction == "plugin", ]
  m <- mrg(pv[, c("comparison", "type", "scope", "mean")], s$values[, c("comparison", "type", "scope", "mean")], c("comparison", "type", "scope"))
  out[[2]] <- row("M2", case, "table values vs S4 file", m$mean.s6, m$mean.stored, 1e-10)
  pi <- r$items[r$items$prediction == "plugin", c("item", "comparison", "omega_c1", "omega_c2", "omega_t")]
  m <- mrg(pi, long_items(s$items), c("item", "comparison"))
  out[[3]] <- row("M2", case, "pooled item values (c1, c2, t) vs S4 file",
                  c(m$omega_c1.s6, m$omega_c2.s6, m$omega_t.s6), c(m$omega_c1.stored, m$omega_c2.stored, m$omega_t.stored), 1e-10)
  pf <- r$fold_items[r$fold_items$prediction == "plugin", ]
  m <- mrg(pf[, c("fold", "item", "comparison", "type", "value")], s$fold_items[, c("fold", "item", "comparison", "type", "value")],
           c("fold", "item", "comparison", "type"))
  out[[4]] <- row("M2", case, "fold-item values vs S4 file", m$value.s6, m$value.stored, 1e-10)
  list(checks = do.call(rbind, out), timing = data.frame(case = case, part = "C", N = r$table$N, J = r$table$J, K = NA, seconds = secs))
}

# Part B has no stored values to reproduce: one replication is run so that a code error stops here
smoke_b <- function() {
  t0 <- proc.time()[["elapsed"]]
  r <- s6_partB_rep(S6_B_SEED + 1)
  k <- r$pooled[r$pooled$item == 5, ]
  list(checks = data.frame(gate = "smoke", case = "Part B rep 1", quantity = paste0("item 5 pooled IMV(true, mis), t: ",
         paste(sprintf("%s %.4g", k$prediction, k$t), collapse = ", ")), n = sum(k$n), max_abs_diff = NA, na_mismatch = NA,
         tolerance = NA, pass = all(is.finite(k$t))),
       timing = data.frame(case = "Part B rep 1", part = "B", N = S6B_N, J = 5, K = 4, seconds = proc.time()[["elapsed"]] - t0))
}
jobs <- c(lapply(seq_len(nrow(s2_cases)), function(i) function() gate_s2(i)), lapply(s4_tables, function(t) function() gate_s4(t)),
          list(smoke_b))
res <- parallel::mclapply(jobs, function(f) tryCatch(f(), error = function(e) e), mc.cores = cores, mc.preschedule = FALSE)
# a case whose process died (e.g. out of memory) comes back from mclapply as a try-error string
err <- vapply(res, function(r) !is.list(r) || inherits(r, "error") || is.null(r$checks), TRUE)
case_names <- c(sprintf("S2 c%03d r%d", s2_cases$cell, s2_cases$rep), paste("S4", s4_tables), "Part B rep 1")
checks <- do.call(rbind, c(lapply(res[!err], `[[`, "checks"),
  lapply(which(err), function(i) data.frame(gate = "error", case = case_names[i],
    quantity = if (inherits(res[[i]], "error")) conditionMessage(res[[i]]) else paste("worker crashed:", substr(paste(res[[i]], collapse = " "), 1, 200)),
    n = 0, max_abs_diff = NA, na_mismatch = NA, tolerance = NA, pass = FALSE))))
timing <- do.call(rbind, lapply(res[!err], `[[`, "timing"))
utils::write.csv(checks, file.path(TB, "s6_gates.csv"), row.names = FALSE)
utils::write.csv(timing, file.path(TB, "s6_gate_timing.csv"), row.names = FALSE)
g <- checks[checks$gate != "M1 (report)", ]
print(checks, row.names = FALSE)
message(sprintf("gates: %d of %d checks passed; M1 %s, M2 %s, M3 %s", sum(g$pass %in% TRUE), nrow(g),
                if (all(g$pass[g$gate == "M1"])) "pass" else "FAIL", if (all(g$pass[g$gate == "M2"])) "pass" else "FAIL",
                if (all(g$pass[g$gate == "M3"])) "pass" else "FAIL"))
ta <- timing[timing$part == "A", ]
if (nrow(ta)) message(sprintf("Part A: %.0f s per replication on average over the %d gate cases; about %.0f CPU hours for %d replications",
                              mean(ta$seconds), nrow(ta), mean(ta$seconds) * nrow(s6_tasks("A")) / 3600, nrow(s6_tasks("A"))))
quit(status = if (all(g$pass %in% TRUE) && !any(err)) 0 else 1)
