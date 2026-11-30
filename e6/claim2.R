# claim2.R -- E6 Part B predictions (Claims 2 and 3): the expected
# IMV of the true item over its maximum likelihood fit from N responses.
#
# Usage: Rscript e6/claim2.R
# For each item, with psi = (a, b) and theta ~ N(0, 1) known:
#   I       per-response Fisher information, E_theta sum_k (dp_k/dpsi)(dp_k/dpsi)' / p_k
#   H_task  Hessian at the truth of the task's mean divergence, which equals the
#           task's Fisher information, E[s grad r grad r' / (r (1 - r))] / E[s]
#           (s = 1 for a threshold task, s = p_k + p_k' for a pair task)
#   predicted E Dbar_task = tr(H_task I^-1) / (2N); predicted task IMV =
#   E Dbar_task / (w logit w), w the true model's coin on the task (Claim 1);
#   predicted index = the weighted average with the population weights (Claim 3).
# Derivatives by central differences (h = 1e-5) at the quadrature nodes. The
# trace does not depend on the parameterization. Output:
# report_v3/tables/e6_claim2.csv, one row per item and task plus the index
# rows; N x prediction is constant in N and is reported as pred_x_N.

ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
source(file.path(ROOT, "e6", "common.R"))
H_STEP <- 1e-5

grad_prob <- function(it) {
  psi <- c(it$a, it$b); n <- length(psi)
  set <- function(v) { it$a <- v[1]; it$b <- v[-1]; it }
  lapply(seq_len(n), function(j) {
    e <- replace(numeric(n), j, H_STEP)
    (item_prob(set(psi + e), GH$x) - item_prob(set(psi - e), GH$x)) / (2 * H_STEP)
  })
}

sdiv <- function(num, den) ifelse(den > 0, num / den, 0)   # nodes where a probability underflows to 0 carry no weight

predict_item <- function(it) {
  P <- item_prob(it, GH$x); dP <- grad_prob(it); n <- length(dP); K <- it$K
  I <- matrix(0, n, n)
  for (j in 1:n) for (l in 1:n) I[j, l] <- sum(GH$w * rowSums(sdiv(dP[[j]] * dP[[l]], P)))
  Iinv <- solve(I)
  task <- function(r, dr, s) {
    H <- matrix(0, n, n)
    for (j in 1:n) for (l in 1:n) H[j, l] <- sum(GH$w * s * sdiv(dr[[j]] * dr[[l]], r * (1 - r))) / sum(GH$w * s)
    sum(diag(H %*% Iinv))
  }
  tr_thr <- vapply(0:(K - 2), function(k) {
    cs <- function(M) rowSums(M[, 1:(k + 1), drop = FALSE])
    task(cs(P), lapply(dP, cs), 1)
  }, 0)
  pairs <- utils::combn(0:(K - 1), 2, simplify = FALSE)
  tr_pair <- vapply(pairs, function(kk) {
    i <- kk[1] + 1; j <- kk[2] + 1; s <- P[, i] + P[, j]
    task(sdiv(P[, i], s), lapply(dP, function(d) sdiv(d[, i] * P[, j] - d[, j] * P[, i], s^2)), s)
  }, 0)
  comp <- pop_imv(it, "prevalence")$components   # the true model's coins and the population weights
  comp$trace <- c(tr_thr, tr_pair)
  comp$pred_x_N <- comp$trace / (2 * comp$w1 * stats::qlogis(comp$w1))
  wm <- function(type) { d <- comp[comp$type == type, ]; sum(d$weight * d$pred_x_N) / sum(d$weight) }
  out <- data.frame(item = it$id, family = it$family, K = K, n_par = n, task = c(paste(comp$type, comp$k, ifelse(is.na(comp$kp), "", comp$kp)), "omega_t", "omega_c"),
                    trace = c(comp$trace, NA, NA), w1 = c(comp$w1, NA, NA), weight = c(comp$weight, NA, NA),
                    pred_x_N = c(comp$pred_x_N, wm("threshold"), wm("pair")))
  if (it$family == "2PL") { out <- out[out$task == "threshold 0 ", ]; out$task <- "imv" }
  out
}

d <- do.call(rbind, lapply(e6_items(), predict_item))
tr2 <- d$trace[d$family == "2PL"]
stopifnot(max(abs(tr2 - 2)) < 1e-6)   # for a dichotomous item the trace is the number of parameters
write_e6(d, "e6_claim2.csv")
print(d[d$task %in% c("imv", "omega_t", "omega_c"), c("item", "task", "pred_x_N")], row.names = FALSE, digits = 4)
