# install_packages.R -- install the packages the cluster run needs into
# R_LIBS_USER (run through hpc/rscript.sh by hpc/setup_env.sh). Only mirt and
# its dependencies are needed on the cluster; figures and the report are made
# locally from the collected tables.
lib <- Sys.getenv("R_LIBS_USER")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
want <- Sys.getenv("MIRT_VERSION", "1.47")
options(Ncpus = max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))))   # parallel compiles
repo <- getOption("repos")[["CRAN"]]
if (is.null(repo) || repo == "@CRAN@") repo <- "https://cloud.r-project.org"
have <- tryCatch(as.character(packageVersion("mirt", lib.loc = lib)), error = function(e) "")
if (have != want) {
  install.packages("remotes", lib = lib, repos = repo)
  remotes::install_version("mirt", version = want, lib = lib, repos = repo, upgrade = "never",
                           dependencies = c("Depends", "Imports", "LinkingTo"))
}
library(mirt, lib.loc = lib)
cat("R", R.version$major, ".", R.version$minor, " mirt ", as.character(packageVersion("mirt")), "\n", sep = "")
if (as.character(packageVersion("mirt")) != want) stop("mirt version mismatch")
