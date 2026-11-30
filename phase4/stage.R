# stage.R -- fetch and preprocess the IRW tables (run locally, where Redivis is
# authenticated; the cluster then needs no network or credentials).
#
# Usage: Rscript phase4/stage.R [--workers 4] [--tables a,b,c]
# The warehouse is taken to be every table in the IRW metadata table (4,918
# tables across six Redivis datasets, item_response_warehouse and
# item_response_warehouse_2 ... _6). irw 1.0.0's own listing covers only the
# first ~1,870 and its metadata reference is stale, so tables are fetched
# directly from their dataset with the redivis package.
# Writes, per candidate table, data/irw/<table>.rds (preprocessed response
# matrix, item table, record) and data/irw/records/<table>.rds (the record
# only, for the funnel). Tables excluded from the metadata alone (all items
# dichotomous; fewer than 500 respondents or 5 items) are recorded without
# fetching. Resumable: tables with a record are skipped; failed fetches and
# "not found" records are retried.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  assign("P4_ROOT", normalizePath(file.path(dirname(normalizePath(f)), "..")), envir = globalenv())
})
source(file.path(P4_ROOT, "phase4", "common.R"))
suppressPackageStartupMessages({ library(irw); library(redivis) })
workers <- as.integer(opt("workers", 4))
rec_dir <- file.path(P4_DATA, "records")
dir.create(rec_dir, showWarnings = FALSE, recursive = TRUE)

# metadata (irw 1.0.0's metadata reference is stale; the table now lives at
# datapages / irw_meta:bdxt); it is the table listing
core <- irw::irw_list_tables()
save_atomic(core, file.path(P4_DATA, "core_tables.rds"))   # kept for the funnel note
meta_file <- file.path(P4_DATA, "irw_metadata.rds")
if (!file.exists(meta_file)) {
  md <- redivis::redivis$organization("datapages")$dataset("irw_meta:bdxt")$table("metadata")$to_tibble()
  save_atomic(as.data.frame(md), meta_file)
}
md <- readRDS(meta_file)
tabs <- sort(md$table)
only <- opt("tables", NA)
if (!is.na(only)) tabs <- intersect(tabs, strsplit(only, ",")[[1]])

pre <- function(name) {
  m <- md[md$table == name, ]
  if (!nrow(m)) return(NA_character_)
  if (is.na(m$n_categories) || is.na(m$n_participants) || is.na(m$n_items)) return(NA_character_)
  if (m$n_categories <= 2) return("dichotomous (metadata)")
  if (m$n_participants < P4_MIN_RESP || m$n_items < P4_MIN_POLY) return("too small (metadata)")
  NA_character_
}

# tables still to do: no record yet, or a record of a failed fetch / preprocessing
# (retried on every run)
have <- file.exists(file.path(rec_dir, paste0(tabs, ".rds")))
failed <- vapply(tabs[have], function(t) readRDS(file.path(rec_dir, paste0(t, ".rds")))$reason %in%
                   c("fetch error", "preprocessing error", "not in current warehouse version"), TRUE)
todo <- c(tabs[!have], tabs[have][failed])
message(sprintf("%d warehouse tables, %d still to stage", length(tabs), length(todo)))
st <- parallel::mclapply(todo, function(name) {
  r0 <- pre(name)
  if (!is.na(r0)) {
    save_atomic(data.frame(table = name, reason = r0, eligible = FALSE, stage = "metadata"),
                file.path(rec_dir, paste0(name, ".rds")))
    return(r0)
  }
  t0 <- proc.time()[["elapsed"]]
  # irw_fetch can print an HTTP error and return nothing: retry, and treat an
  # empty or malformed result as a failed fetch
  # irw_fetch reports some failures by printing rather than raising, so its
  # messages are captured: "Not found" (a table in the listing but not in the
  # current warehouse version) is permanent and is not retried; other failures
  # (HTTP errors, empty results) are retried twice.
  d <- NULL; msgs <- character()
  for (attempt in 1:3) {
    msgs <- character()
    ds <- md$dataset[md$table == name][1]
    d <- withCallingHandlers(
      tryCatch(as.data.frame(redivis::redivis$organization("datapages")$dataset(ds)$table(name)$to_tibble()),
               error = function(e) e),
      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
    out_txt <- paste(c(msgs, if (inherits(d, "error")) conditionMessage(d)), collapse = " ")
    ok <- is.data.frame(d) && nrow(d) > 0 && all(c("id", "item", "resp") %in% names(d))
    if (ok) break
    if (!inherits(d, "error")) d <- simpleError(paste("empty or malformed result from irw_fetch:", out_txt))
    if (grepl("Not found", out_txt)) break
    Sys.sleep(5 * attempt)
  }
  if (inherits(d, "error") && grepl("Not found", paste(msgs, conditionMessage(d)))) {
    save_atomic(data.frame(table = name, reason = "not in current warehouse version", eligible = FALSE, stage = "fetch",
                           error = substr(paste(msgs, conditionMessage(d)), 1, 300)), file.path(rec_dir, paste0(name, ".rds")))
    return("not in current warehouse version")
  }
  if (inherits(d, "error")) {
    save_atomic(data.frame(table = name, reason = "fetch error", eligible = FALSE, stage = "fetch",
                           error = substr(conditionMessage(d), 1, 300)), file.path(rec_dir, paste0(name, ".rds")))
    return("fetch error")
  }
  pp <- tryCatch(preprocess_table(d, name), error = function(e) e)
  if (inherits(pp, "error")) {
    save_atomic(data.frame(table = name, reason = "preprocessing error", eligible = FALSE, stage = "preprocess",
                           error = conditionMessage(pp)), file.path(rec_dir, paste0(name, ".rds")))
    return("preprocessing error")
  }
  pp$record$stage <- "preprocessed"
  pp$record$stage_seconds <- proc.time()[["elapsed"]] - t0
  if (pp$record$eligible) save_atomic(pp, file.path(P4_DATA, paste0(name, ".rds")))
  save_atomic(pp$record, file.path(rec_dir, paste0(name, ".rds")))
  pp$record$reason
}, mc.cores = workers, mc.preschedule = FALSE)
print(table(unlist(st)))
