### Install the R packages needed to run the experiments.
### Usage (from the repository root): Rscript inst/code/install-packages.R
### Packages go to R_LIBS_USER if set, otherwise to the default library.
### Gurobi is not on CRAN: install Gurobi 14.0 and its R package from the
### Gurobi distribution first (see inst/code/README.md).

### Args
lib <- Sys.getenv("R_LIBS_USER", .libPaths()[1])
dir.create(lib, recursive = TRUE, showWarnings = FALSE)

# Precompiled Linux binaries from Posit Package Manager when available.
binary_repo <- if (Sys.info()[["sysname"]] == "Linux") {
  "https://p3m.dev/cran/__linux__/noble/latest"
} else {
  "https://cloud.r-project.org"
}
options(
  repos = c(CRAN = binary_repo),
  Ncpus = max(1L, parallel::detectCores()),
  HTTPUserAgent = sprintf(
    "R/%s R (%s)", getRversion(),
    paste(getRversion(), R.version$platform, R.version$arch, R.version$os)
  )
)

# ---- CRAN --------------------------------------------------------------------

cran <- c(
  # muglip imports
  "Formula", "data.table", "coin", "ranger", "survival", "expm", "future",
  "future.apply", "stringr", "dplyr", "MatrixExtra", "mvtnorm", "Matrix",
  "igraph",
  # comets dependencies and plotting
  "glmnet", "Rcpp", "ggplot2",
  # development tools used by the scripts (devtools::load_all)
  "devtools", "remotes", "testthat", "slam"
)
install.packages(cran, lib = lib)

# ---- GitHub, pinned to the commit used for the experiments -------------------

remotes::install_github(
  "LucasKook/comets@5eb19ab2d5a6b48a24a2a6d0d6b227205960aaa3",
  lib = lib, upgrade = "never", dependencies = FALSE
)

# ---- Check -------------------------------------------------------------------

needed <- c(cran, "comets")
missing <- setdiff(needed, rownames(installed.packages(lib.loc = .libPaths())))
if (length(missing)) stop("Not installed: ", paste(missing, collapse = ", "))
if (!requireNamespace("gurobi", quietly = TRUE)) {
  message("Note: the 'gurobi' R package is not installed yet (see README).")
}
cat("All required packages are installed.\n")
