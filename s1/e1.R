# e1.R -- S1, E1: relabeling, on the package engine (experiments/e1.R with
# polytomous_imv() replaced by pkg_polytomous_imv(); design and seeds
# unchanged). Feeds Table S4.
#
# GRM (a = 1, span 2, c = 0) and matched GPCM, K in {3, 5}. Within each
# replication all relabelings are applied to the same training and test draw,
# so differences from the identity are paired. Fitted GRM and GPCM estimate
# their slope with free sign.

TEST <- "E1 relabeling"
R <- R_DEFAULT
N <- N_DEFAULT

relabelings <- function(K, seed) {
  sw <- function(i, j) { p <- 0:(K - 1); p[c(i, j) + 1] <- c(j, i); p }
  m <- floor(K / 2)
  out <- list(identity = 0:(K - 1),
              mid_swap = sw(m - 1, m),
              top_swap = sw(K - 2, K - 1),
              extremes_swap = sw(0, K - 1),
              reversal = (K - 1):0)
  set.seed(seed)
  repeat {
    p <- sample(0:(K - 1))
    if (!any(vapply(out, function(q) all(q == p), TRUE))) break
  }
  out$random <- p
  out
}

one_rep <- function(it, perms) {
  K <- it$K
  th_tr <- stats::rnorm(N); th_te <- stats::rnorm(N)
  P_tr <- oracle_prob(it, th_tr); P_te <- oracle_prob(it, th_te)
  x_tr <- sample_multinomial(P_tr); x_te <- sample_multinomial(P_te)
  res <- list()
  nrm_id <- NULL
  for (pn in names(perms)) {
    p <- perms[[pn]]; inv <- order(p)
    xr_tr <- p[x_tr + 1]; xr_te <- p[x_te + 1]
    Por <- P_te[, inv]
    base <- ctt(xr_tr, K)
    fits <- list(
      grm = fit_known_theta(xr_tr, th_tr, "grm", FALSE, K, "free"),
      gpcm = fit_known_theta(xr_tr, th_tr, "gpcm", FALSE, K, "free"),
      nrm = fit_known_theta(xr_tr, th_tr, "nrm", K = K))
    Pf <- lapply(fits, predict, theta = th_te)
    if (pn == "identity") nrm_id <- Pf$nrm
    nrm_eqv <- max(abs(Pf$nrm[, p + 1] - nrm_id))
    nrm_id_t <- pkg_polytomous_imv(xr_te, base, nrm_id[, inv], K)$omega_t
    for (en in c("oracle", names(Pf))) {
      Pe <- if (en == "oracle") Por else Pf[[en]]
      v <- pkg_polytomous_imv(xr_te, base, Pe, K)
      res[[length(res) + 1]] <- c(relabel = pn, comparison = paste0("CTT -> ", en),
                                  omega_c1 = v$omega_c1, omega_c2 = v$omega_c2, omega_t = v$omega_t,
                                  nrm_eqv = nrm_eqv, nrm_id_t = nrm_id_t)
    }
    for (fn in names(Pf)) {
      v <- pkg_polytomous_imv(xr_te, Pf[[fn]], Por, K)
      res[[length(res) + 1]] <- c(relabel = pn, comparison = paste0(fn, " -> oracle"),
                                  omega_c1 = v$omega_c1, omega_c2 = v$omega_c2, omega_t = v$omega_t,
                                  nrm_eqv = nrm_eqv, nrm_id_t = nrm_id_t)
    }
  }
  as.data.frame(do.call(rbind, res), stringsAsFactors = FALSE)
}

designs <- expand.grid(dgm = c("grm", "gpcm"), K = c(3, 5), stringsAsFactors = FALSE)
raw <- do.call(rbind, lapply(seq_len(nrow(designs)), function(i) {
  K <- designs$K[i]
  it <- if (designs$dgm[i] == "grm") grm_item(K, 0) else gpcm_item(K, 0)
  perms <- relabelings(K, seed = 7100 + K)
  reps <- parallel::mclapply(1:R, function(r) {
    set.seed(71000 + 1000 * i + r)
    cbind(rep = r, one_rep(it, perms))
  }, mc.cores = N_CORES)
  d <- do.call(rbind, reps)
  d$dgm <- designs$dgm[i]; d$K <- K
  d$perm <- vapply(d$relabel, function(pn) paste(perms[[pn]], collapse = ""), "")
  d
}))
for (v in c("omega_c1", "omega_c2", "omega_t", "nrm_eqv", "nrm_id_t")) raw[[v]] <- as.numeric(raw[[v]])
raw$rep <- as.integer(raw$rep)
raw$is_reversal <- mapply(function(p, K) p == paste((K - 1):0, collapse = ""), raw$perm, raw$K)
saveRDS(raw, file.path(DATA_DIR, "e1_replicates.rds"))

# paired differences from the identity relabeling
key <- c("dgm", "K", "rep", "comparison")
id <- raw[raw$relabel == "identity", c(key, "omega_c1", "omega_c2", "omega_t")]
names(id)[5:7] <- paste0(names(id)[5:7], "_id")
dd <- merge(raw, id, by = key)
for (v in c("omega_c1", "omega_c2", "omega_t")) dd[[paste0("d_", v)]] <- dd[[v]] - dd[[paste0(v, "_id")]]
dd$tminusc1 <- dd$d_omega_t - dd$d_omega_c1
dd$tminusc2 <- dd$d_omega_t - dd$d_omega_c2
dd$c1_minus_t <- dd$omega_c1 - dd$omega_t
dd$c2_minus_t <- dd$omega_c2 - dd$omega_t

g <- c("dgm", "K", "relabel", "comparison")
summ <- Reduce(function(a, b) merge(a, b, by = g), lapply(
  c("omega_c1", "omega_c2", "omega_t", "d_omega_c1", "d_omega_c2", "d_omega_t", "tminusc1", "tminusc2",
    "c1_minus_t", "c2_minus_t"),
  function(v) { s <- mc_by(dd, v, g); s <- s[, c(g, "mean", "lo", "hi")]
                names(s)[5:7] <- paste0(v, c("", "_lo", "_hi")); s }))
summ$perm <- dd$perm[match(paste(summ$dgm, summ$K, summ$relabel), paste(dd$dgm, dd$K, dd$relabel))]
summ$is_reversal <- dd$is_reversal[match(paste(summ$dgm, summ$K, summ$relabel), paste(dd$dgm, dd$K, dd$relabel))]
save_table(summ, "e1_summary")

reps_done <- tapply(raw$rep, paste(raw$dgm, raw$K), function(r) length(unique(r)))
check(TEST, "every design has all replications", all(reps_done == R),
      paste(sprintf("%s: %d", names(reps_done), reps_done), collapse = "; "))
oc <- summ[summ$comparison == "CTT -> oracle" & summ$relabel != "identity", ]
check(TEST, "oracle omega_c unchanged by every relabeling", max(abs(oc$d_omega_c1)) < 1e-12,
      sprintf("max |mean change| %.1e", max(abs(oc$d_omega_c1))))
