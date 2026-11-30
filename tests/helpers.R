# helpers.R -- assertion recording and Markdown helpers shared by the tests.
# Sourced by run_all.R; each test file records checks with check() and report
# text with md_add(), and run_all.R assembles report/phase0_report.md.

.ctx <- new.env()
.ctx$checks <- data.frame(test = character(), check = character(),
                          pass = logical(), detail = character())
.ctx$md <- list()
.ctx$res <- list()

#' Record an assertion. cond must be a single TRUE/FALSE; NA counts as fail.
check <- function(test, name, cond, detail = "") {
  pass <- isTRUE(cond)
  .ctx$checks[nrow(.ctx$checks) + 1, ] <- list(test, name, pass, detail)
  message(sprintf("[%s] %s: %s %s", if (pass) "PASS" else "FAIL", test, name,
                  if (nzchar(detail)) paste0("(", detail, ")") else ""))
  invisible(pass)
}

md_add <- function(section, ...) {
  .ctx$md[[section]] <- c(.ctx$md[[section]], ...)
}

fmt <- function(x, d = 4) {
  ifelse(is.na(x), "NA",
         ifelse(abs(x) < 1e-3 & x != 0, formatC(x, digits = 2, format = "e"),
                formatC(x, digits = d, format = "f")))
}

md_table <- function(df, digits = 4) {
  df <- as.data.frame(df)
  cells <- lapply(df, function(v) {
    if (is.numeric(v) && !all(v == round(v), na.rm = TRUE)) fmt(v, digits)
    else as.character(v)
  })
  cells <- as.data.frame(cells, stringsAsFactors = FALSE)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(cells, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

save_table <- function(df, name) {
  utils::write.csv(df, file.path(TAB_DIR, paste0(name, ".csv")),
                   row.names = FALSE)
  invisible(df)
}

#' Mean with a normal-theory 95 percent Monte Carlo interval.
mc_summary <- function(v) {
  v <- v[!is.na(v)]
  m <- mean(v)
  se <- stats::sd(v) / sqrt(length(v))
  c(mean = m, se = se, lo = m - 1.96 * se, hi = m + 1.96 * se,
    q025 = unname(stats::quantile(v, 0.025)),
    q975 = unname(stats::quantile(v, 0.975)), n = length(v))
}

#' Build the data frame layout expected by the old imv_c / imv_t.
old_layout <- function(x, P0, P1, K) {
  N <- length(x)
  P0 <- as_prob_matrix(P0, N, K)
  P1 <- as_prob_matrix(P1, N, K)
  y <- data.frame(resp = x)
  for (k in 0:(K - 1)) {
    y[[paste0("base", k)]] <- P0[, k + 1]
    y[[paste0("enh", k)]] <- P1[, k + 1]
  }
  y
}

#' Load the old imvhelper.R into two environments: one untouched (nlminb root
#' finder) and one whose imv() is replaced by imv_bin_df (new root finder).
load_old_imv <- function(path) {
  old <- new.env(parent = globalenv())
  sys.source(path, envir = old)
  new_root <- new.env(parent = globalenv())
  sys.source(path, envir = new_root)
  new_root$imv <- function(pr, p1, p2, eps = 1e-6) {
    as.numeric(imv_bin_df(pr, p1, p2, eps = eps))
  }
  # imv_c / imv_t look up imv() in their enclosing environment
  environment(new_root$imv_c) <- new_root
  environment(new_root$imv_t) <- new_root
  list(old = old, new_root = new_root)
}

quietly <- function(expr) {
  out <- NULL
  utils::capture.output(out <- expr)
  out
}
