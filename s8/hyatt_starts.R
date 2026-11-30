# hyatt_starts.R -- S8 Stage 1 diagnostic: why hyatt_2023_aggression_aeq has a between-model
# correlation of 0.53. Diagnostic only; the main result keeps its fits.
#   1. Refit the GPCM from several starting values and report each run's
#      log-likelihood and aligned correlations with the GRM EAPs:
#        default       mirt's starting values, 2,000 cycles (the main fit) and 20,000
#        grm_derived   slopes from the GRM fit; GPCM intercepts d_k = sum of the
#                      GRM intercepts d_1..d_k (GPCM step locations at the GRM
#                      thresholds)
#        grm_slopes    slopes from the GRM fit, mirt's default intercepts
#        jitter_1, _2  mirt's defaults, slopes x exp(N(0, 0.5^2)) and intercepts
#                      + N(0, 0.5^2); seeds 801 and 802
#      Alternative starts use a 20,000-cycle limit.
#   2. Each model's correlation with the unweighted sum score (sum of the observed
#      responses), and the number of items with a negative slope under each model.
# Usage: Rscript s8/hyatt_starts.R [--cores 7] [--eaps]
# --eaps: refit the same runs and save every fit's EAPs to
#   report_v3/data/s8_hyatt_starts_eaps.rds (new) instead of writing the CSV files;
#   each log-likelihood must equal s8_hyatt_starts.csv within 1e-6.
# Outputs (new): report_v3/tables/s8_hyatt_starts.csv (one row per fit),
#   report_v3/tables/s8_hyatt_slopes.csv (one row per item: slope under the GRM and each GPCM fit)
args <- commandArgs(trailingOnly = TRUE)
cores <- if ("--cores" %in% args) as.integer(args[match("--cores", args) + 1]) else 7
S6_ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(S6_ROOT, "s6", "common.R"))
source(file.path(S6_ROOT, "R", "multi_item.R"))
source(file.path(S6_ROOT, "s8", "common.R"))
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
TAB <- file.path(S6_ROOT, "report_v3", "tables")
eaps_mode <- "--eaps" %in% args
EAPS <- file.path(S6_ROOT, "report_v3", "data", "s8_hyatt_starts_eaps.rds")
if (eaps_mode) { if (file.exists(EAPS)) stop(EAPS, " exists: not overwritten") } else
  for (f in c("s8_hyatt_starts.csv", "s8_hyatt_slopes.csv")) if (file.exists(file.path(TAB, f))) stop(f, " exists: not overwritten")
table <- "hyatt_2023_aggression_aeq"
st <- readRDS(file.path(P4_DATA, paste0(table, ".rds")))
sr <- apply_sparse_rule(st$X, st$items$K, S6_THRESHOLD)   # as s8/irw_tables.R
X <- sr$X
if (all(colnames(X) %in% seq_len(ncol(X)))) colnames(X) <- paste0("item_", colnames(X))
X <- as.data.frame(X)
main <- readRDS(file.path(S6_ROOT, "report_v3", "data", "tasks_s8", paste0(table, ".rds")))
answered <- rowSums(!is.na(X)); sumscore <- rowSums(X, na.rm = TRUE)
cat(sprintf("%s: N = %d, J = %d; items answered per respondent: %s\n", table, nrow(X), ncol(X),
            paste(names(table(answered)), table(answered), sep = " x", collapse = ", ")))

# GRM first: its slopes and intercepts give two of the starts
g <- fit_mirt(X, "graded", 2000)
stopifnot(abs(g$logLik - main$fits$logLik[1]) < 1e-6)   # the Stage 1 fit
gv <- mirt::mod2values(g$model)
sv <- mirt::mirt(X, 1, itemtype = "gpcm", pars = "values")
items <- colnames(X)
starts <- list(default = sv)
s <- sv
for (it in items) {
  gi <- gv[gv$item == it, ]; a <- gi$value[gi$name == "a1"]; dg <- gi$value[grepl("^d[0-9]+$", gi$name)]
  si <- which(s$item == it)
  s$value[si[s$name[si] == "a1"]] <- a
  dk <- si[grepl("^d[0-9]+$", s$name[si]) & s$name[si] != "d0"]
  stopifnot(length(dk) == length(dg)); s$value[dk] <- cumsum(dg)
}
starts$grm_derived <- s
s <- sv
for (it in items) { gi <- gv[gv$item == it, ]; s$value[s$item == it & s$name == "a1"] <- gi$value[gi$name == "a1"] }
starts$grm_slopes <- s
for (k in 1:2) {
  set.seed(800 + k); s <- sv
  ia <- s$name == "a1" & s$est; s$value[ia] <- s$value[ia] * exp(stats::rnorm(sum(ia), 0, 0.5))
  id <- grepl("^d[0-9]+$", s$name) & s$est; s$value[id] <- s$value[id] + stats::rnorm(sum(id), 0, 0.5)
  starts[[paste0("jitter_", k)]] <- s
}
runs <- list(list(start = "default", ncycles = 2000), list(start = "default", ncycles = 20000),
             list(start = "grm_derived", ncycles = 20000), list(start = "grm_slopes", ncycles = 20000),
             list(start = "jitter_1", ncycles = 20000), list(start = "jitter_2", ncycles = 20000))
fits <- parallel::mclapply(runs, function(r) {
  f <- if (r$start == "default") fit_mirt(X, "gpcm", r$ncycles) else fit_mirt(X, "gpcm", r$ncycles, pars = starts[[r$start]])
  list(run = r, fit = f, eap = s8_score(f$model)[, 1], slopes = mirt::coef(f$model, simplify = TRUE)$items[, "a1"])
}, mc.cores = cores, mc.preschedule = FALSE)

geap <- s8_score(g$model)[, 1]
stopifnot(max(abs(geap - main$eap$eap_grm)) < 1e-6)
gsl <- mirt::coef(g$model, simplify = TRUE)$items[, "a1"]
row <- function(model, start, ncycles, f, eap, sl) {
  sg <- sign(stats::cor(eap, geap))
  data.frame(table = table, model = model, start = start, ncycles = ncycles, converged = f$converged, iterations = f$iterations,
             logLik = f$logLik, logLik_minus_grm = f$logLik - g$logLik,
             pearson_aligned_grm = stats::cor(sg * eap, geap), spearman_aligned_grm = stats::cor(sg * eap, geap, method = "spearman"),
             pearson_sumscore = stats::cor(eap, sumscore), spearman_sumscore = stats::cor(eap, sumscore, method = "spearman"),
             negative_slopes = sum(sl < 0), items = length(sl), seconds = f$seconds)
}
out <- rbind(row("grm", "default", 2000, g, geap, gsl),
             do.call(rbind, lapply(fits, function(x) row("gpcm", x$run$start, x$run$ncycles, x$fit, x$eap, x$slopes))))
m2 <- out$model == "gpcm" & out$start == "default" & out$ncycles == 2000
stopifnot(abs(out$logLik[m2] - main$fits$logLik[2]) < 1e-6)   # the Stage 1 GPCM fit
if (eaps_mode) {
  prev <- utils::read.csv(file.path(TAB, "s8_hyatt_starts.csv"), stringsAsFactors = FALSE)
  stopifnot(nrow(prev) == nrow(out), all(prev$start == out$start), all(prev$ncycles == out$ncycles),
            max(abs(prev$logLik - out$logLik)) < 1e-6)
  eaps <- data.frame(grm = geap); for (x in fits) eaps[[paste0("gpcm_", x$run$start, "_", x$run$ncycles)]] <- x$eap
  saveRDS(list(table = table, eaps = eaps, answered = answered, runs = out), EAPS)
  cat(sprintf("log-likelihoods equal s8_hyatt_starts.csv (max |diff| %.1e); wrote %s\n", max(abs(prev$logLik - out$logLik)), EAPS))
  quit(save = "no")
}
slopes <- data.frame(item = items, grm = unname(gsl))
for (x in fits) slopes[[paste0("gpcm_", x$run$start, "_", x$run$ncycles)]] <- unname(x$slopes)
utils::write.csv(out, file.path(TAB, "s8_hyatt_starts.csv"), row.names = FALSE)
utils::write.csv(slopes, file.path(TAB, "s8_hyatt_slopes.csv"), row.names = FALSE)
print(out[, -1], digits = 6, row.names = FALSE)
cat("wrote report_v3/tables/s8_hyatt_starts.csv and s8_hyatt_slopes.csv\n")
