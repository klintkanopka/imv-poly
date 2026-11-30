# common.R -- shared setup for the manuscript figures and tables.
# Sourced by every script in figures/.

local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("ROOT", normalizePath(file.path(here, "..")), envir = globalenv())
})
# The plotting packages are not in the cluster library (hpc/install_packages.R);
# table scripts run without them there (make_v3.R s6 is built on Torch)
if (all(vapply(c("ggplot2", "patchwork"), requireNamespace, logical(1), quietly = TRUE))) {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
  })
}

# Inputs and outputs default to report/ and manuscript/fig, manuscript/tab; the
# final rerun points them at its own folders (FIG_RD, FIG_RT, FIG_OUT, TAB_OUT,
# relative to the repository root; see make_v3.R)
envdir <- function(v, default) { d <- Sys.getenv(v); if (nzchar(d)) file.path(ROOT, d) else default }
RD <- envdir("FIG_RD", file.path(ROOT, "report", "data"))        # Phase 1-5 data
RT <- envdir("FIG_RT", file.path(ROOT, "report", "tables"))      # Phase 0-2 tables
FIG <- envdir("FIG_OUT", file.path(ROOT, "manuscript", "fig"))
TAB <- envdir("TAB_OUT", file.path(ROOT, "manuscript", "tab"))
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(TAB, showWarnings = FALSE, recursive = TRUE)
rd <- function(...) file.path(RD, ...)
rt <- function(...) file.path(RT, ...)

# Colors: the palette and the role-to-color mapping are in palette.R (PAL, ROLE,
# pal_alpha); no figure script sets a color any other way.
source(file.path(ROOT, "figures", "palette.R"))

#' Save a figure as PDF (cairo_pdf) and PNG at the given size in inches.
save_fig <- function(p, name, width, height) {
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = width, height = height, dpi = 300)
  message("wrote ", file.path(basename(FIG), name), ".pdf and .png")
}

# ---- number formatting for LaTeX ---------------------------------------------------
num <- function(x, d) {
  out <- formatC(x, digits = d, format = "f")
  out <- ifelse(is.na(x), "", out)
  neg <- !is.na(x) & x < 0 & as.numeric(out) != 0
  out[neg] <- paste0("$-", substring(out[neg], 2), "$")
  out <- sub("^-(0\\.0+)$", "\\1", out)        # no "-0.000"
  out
}
f3 <- function(x) num(x, 3)
f2 <- function(x) num(x, 2)
#' Integer with LaTeX thousands separators: 1{,}568.
cnt <- function(x) {
  s <- formatC(round(x), format = "d", big.mark = ",")
  ifelse(is.na(x), "", gsub(",", "{,}", s, fixed = TRUE))
}
#' Value with Monte Carlo SE in parentheses: 0.183 (0.002).
with_se <- function(m, se, d = 3) paste0(num(m, d), " (", formatC(se, digits = d, format = "f"), ")")
#' Escape LaTeX specials in text cells.
esc <- function(x) {
  x <- gsub("\\\\", "\\\\textbackslash{}", x)
  x <- gsub("([_&%#$])", "\\\\\\1", x)
  x
}

#' Write a booktabs tabular (or a complete longtable).
#'
#' df: data frame of already formatted cells (strings); align: column format;
#' header: character vector of header lines (each ending in \\\\, may include
#' \cmidrule); midrule_after: data row numbers after which a \midrule goes;
#' blocks: optional character vector, one entry per data row, naming the block the
#' row belongs to; a \midrule (except before the first) and an italic label row
#' spanning the table go before each new block; longtable: NULL, or
#' list(caption, label) to write a complete longtable with the header repeated
#' on every page.
write_tabular <- function(df, file, align, header, midrule_after = integer(), blocks = NULL, longtable = NULL) {
  df[] <- lapply(df, function(v) trimws(as.character(v)))
  rows <- apply(df, 1, function(r) paste0(paste(ifelse(is.na(r), "", r), collapse = " & "), " \\\\"))
  body <- character()
  for (i in seq_along(rows)) {
    if (!is.null(blocks) && (i == 1 || blocks[i] != blocks[i - 1])) {
      if (i > 1) body <- c(body, "\\midrule")
      body <- c(body, sprintf("\\multicolumn{%d}{l}{\\emph{%s}} \\\\", ncol(df), blocks[i]))
    }
    body <- c(body, rows[i])
    if (i %in% midrule_after && i < length(rows)) body <- c(body, "\\midrule")
  }
  if (is.null(longtable)) {
    out <- c(sprintf("\\begin{tabular}{%s}", align), "\\toprule", header, "\\midrule", body, "\\bottomrule", "\\end{tabular}")
  } else {
    out <- c(sprintf("\\begin{longtable}{%s}", align),
             sprintf("\\caption{%s}\\label{%s}\\\\", longtable$caption, longtable$label),
             "\\toprule", header, "\\midrule", "\\endfirsthead",
             sprintf("\\multicolumn{%d}{l}{\\emph{(continued)}}\\\\", ncol(df)),
             "\\toprule", header, "\\midrule", "\\endhead",
             body, "\\bottomrule", "\\end{longtable}")
  }
  writeLines(out, file.path(TAB, file))
  message("wrote ", file.path(basename(TAB), file))
}

#' Log10 axis breaks and plain labels for |Delta BIC| (0.01, 1, 100, 10,000).
log_breaks_bic <- c(0.01, 0.1, 1, 10, 100, 1000, 10000)
log_labels_bic <- c("0.01", "0.1", "1", "10", "100", "1,000", "10,000")

# ---- Phase 4 inputs restricted to the tables with usable results ------------------
#' Same rule as phase4/common.R p4_usable(): at least 3 of 4 GRM fold fits and a
#' finite table-mean IMV(CTT, GRM).
p4_tables_usable <- function() {
  tb <- utils::read.csv(rd("phase4_tables.csv"), stringsAsFactors = FALSE)
  tb[tb$n_folds_ok_grm >= 3 & is.finite(tb$mean_ctt_grm_c1), ]
}
p4_items_usable <- function() {
  it <- utils::read.csv(rd("phase4_items.csv"), stringsAsFactors = FALSE)
  it[it$table %in% p4_tables_usable()$table & it$polytomous %in% TRUE, ]
}
#' Model-comparison column heads as in the manuscript.
H_CTT <- "CTT$\\to M^*$"; H_BAR <- "$\\bar{M} \\to M^*$"; H_NRM <- "$M^* \\to$ NRM"

#' Column format with a fixed gap between columns (default tabcolsep is 6pt a side,
#' a 12pt gap) and no outer padding: tight(c("l", "r", "r"), "5pt").
tight <- function(cols, gap = "6pt") paste0("@{}", paste(cols, collapse = sprintf("@{\\hspace{%s}}", gap)), "@{}")
