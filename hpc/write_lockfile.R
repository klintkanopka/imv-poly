# write_lockfile.R -- write renv.lock from the installed project library: imv,
# mirt, and every package they need (Depends, Imports, LinkingTo,
# recursively), each at its installed version. Run on Torch through
# hpc/rscript.sh (so the library is the one the runs use), after imv is
# installed there; base R only, so it needs neither renv nor jsonlite.
#   hpc/rscript.sh hpc/write_lockfile.R [output file, default renv.lock]
# Packages that ship with R itself (priority "base") are not listed; the R
# version is recorded instead.

out <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(out)) out <- "renv.lock"
ip <- utils::installed.packages(fields = c("RemoteType", "RemoteUsername", "RemoteRepo", "RemoteSha", "Repository"))
ip <- ip[!duplicated(ip[, "Package"]), , drop = FALSE]   # first on .libPaths() wins, as library() does
rownames(ip) <- ip[, "Package"]
for (p in c("imv", "mirt")) if (!p %in% rownames(ip)) stop(p, " is not installed")
deps <- tools::package_dependencies(c("imv", "mirt"), db = ip, which = c("Depends", "Imports", "LinkingTo"),
                                    recursive = TRUE)
pkgs <- sort(unique(c("imv", "mirt", unlist(deps))))
pkgs <- pkgs[pkgs %in% rownames(ip) & !ip[pkgs, "Priority"] %in% "base"]
missing <- setdiff(unique(unlist(deps)), c(rownames(ip), "R"))
if (length(missing)) stop("dependencies not installed: ", paste(missing, collapse = ", "))

q <- function(x) paste0("\"", x, "\"")
entry <- function(p) {
  f <- if (identical(unname(ip[p, "RemoteType"]), "github")) {
    c(Package = p, Version = ip[p, "Version"], Source = "GitHub", RemoteType = "github",
      RemoteHost = "api.github.com", RemoteUsername = ip[p, "RemoteUsername"],
      RemoteRepo = ip[p, "RemoteRepo"], RemoteRef = ip[p, "RemoteSha"], RemoteSha = ip[p, "RemoteSha"])
  } else {
    c(Package = p, Version = ip[p, "Version"], Source = "Repository", Repository = "CRAN")
  }
  paste0("    ", q(p), ": {\n", paste0("      ", q(names(f)), ": ", q(f), collapse = ",\n"), "\n    }")
}
json <- paste0(
  "{\n  \"R\": {\n    \"Version\": ", q(paste(R.version$major, R.version$minor, sep = ".")), ",\n",
  "    \"Repositories\": [\n      {\n        \"Name\": \"CRAN\",\n        \"URL\": \"https://cloud.r-project.org\"\n      }\n    ]\n  },\n",
  "  \"Packages\": {\n", paste(vapply(pkgs, entry, ""), collapse = ",\n"), "\n  }\n}\n")
writeLines(json, out, sep = "")
cat(sprintf("wrote %s: R %s.%s, %d packages (imv %s %s, mirt %s)\n", out, R.version$major, R.version$minor,
            length(pkgs), ip["imv", "Version"], substr(ip["imv", "RemoteSha"], 1, 7), ip["mirt", "Version"]))
