### Finite-sample DMG simulation (E2): run one paired PC/GLIP fit from the
### design's fits.csv on its prepared data case (see dmg-server-prepare.R).
### Usage:
###   Rscript inst/code/dmg-server-fit.R <design_dir> <data_root> <fit_root> \
###     <case_id|row> <prepare|fit|report> <seconds> <threads>
### Numeric row selectors support job arrays. Build the shared constraint
### cache (dmg-server-cache.R) sequentially before parallel fit jobs. Each
### budget/thread setting gets its own output leaf s<seconds>_t<threads>.

### CLI-ARGS
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7L) {
  stop("Expected design dir, data root, fit root, case ID/row, mode, seconds and threads")
}

devtools::load_all()
source("inst/code/dmg-evaluation.R")
source("inst/code/dmg-test-decisions.R")
source("inst/code/dmg-paired-learning.R")
source("inst/code/dmg-fit-case.R")

# args[1] design dir, args[2] data root, args[3] fit root, args[4] case ID/row
mode <- args[5L] # prepare, fit or report
seconds <- as.numeric(args[6L]) # Gurobi time limit: 60 or 300
threads <- as.numeric(args[7L]) # Gurobi threads
if (!mode %in% c("prepare", "fit", "report") || !seconds %in% c(60, 300) ||
    !is.finite(threads) || threads < 1 || threads != as.integer(threads)) {
  stop("Invalid mode/resources")
}

# ---- Case and evidence -------------------------------------------------------

design <- read.csv(file.path(args[1L], "fits.csv"), stringsAsFactors = FALSE)
index <- if (grepl("^[0-9]+$", args[4L])) {
  as.integer(args[4L])
} else {
  match(args[4L], design$case_id)
}
if (is.na(index) || index < 1L || index > nrow(design)) {
  stop("Unknown fit ID/row")
}
row <- design[index, ]
data_dir <- file.path(args[2L], row$data_id)
data_path <- file.path(data_dir, "case.rds")
if (!file.exists(data_path) ||
    !file.exists(file.path(data_dir, "validation.rds"))) {
  stop("Prepare data case first")
}
if (!identical(
  readRDS(file.path(data_dir, "validation.rds"))$data_md5,
  tools::md5sum(data_path)
)) {
  stop("Prepared data checksum changed")
}
case <- readRDS(data_path)
for (k in c("d", "n", "M1prob", "M2prob", "graph_seed", "data_seed")) {
  if (!isTRUE(all.equal(case$config[[k]], row[[k]]))) {
    stop("Data/design mismatch: ", k)
  }
}
# Weak fits select their restricted bank from the shared full evidence.
tests <- case$tests[case$tests$size <= row$max_size, ]
V <- colnames(case$data)
invisible(dmg_test_decisions(tests, V, row$alpha, row$adjustment, row$max_size))
input <- list(
  tests = tests, graph = case$graph, data_id = row$data_id,
  data_md5 = tools::md5sum(data_path)
)
config <- list(
  V = V, alpha = row$alpha, adjustment = row$adjustment,
  objective = row$objective, max_size = as.integer(row$max_size),
  solver_args = list(
    TimeLimit = seconds, Threads = as.integer(threads),
    Seed = 1L, MIPGap = 0, MIPGapAbs = 0
  ),
  cache_dir = file.path(args[3L], "constraint-cache")
)

# Fitting only reads a complete cache built by the current optimizer source.
if (mode == "fit") {
  cache_mf <- file.path(config$cache_dir, "cache-manifest.rds")
  if (!file.exists(cache_mf) ||
      dir.exists(file.path(config$cache_dir, ".building"))) {
    stop("Run dmg-server-cache.R to completion before parallel fits")
  }
  cached <- readRDS(cache_mf)
  identity <- list(
    optimizer_md5 = tools::md5sum("R/dmg_optim.R"),
    R_version = as.character(getRversion()),
    Matrix_version = as.character(packageVersion("Matrix"))
  )
  if (!identical(cached$identity, identity)) {
    stop("Constraint cache source/version differs")
  }
  files <- file.path(config$cache_dir, paste0(
    c("lhs", "rhs", "dmin", "bmin", "lmin"),
    "dim", row$d, "max", row$max_size, c(".mtx", rep(".rds", 4))
  ))
  if (!all(files %in% names(cached$files)) ||
      !identical(tools::md5sum(files), cached$files[files])) {
    stop("Constraint cache incomplete or changed")
  }
}

### Output
out <- file.path(args[3L], row$case_id, paste0("s", seconds, "_t", threads))
manifest <- list(
  design_row = row, data_md5 = tools::md5sum(data_path), config = config,
  wrapper_md5 = tools::md5sum("inst/code/dmg-server-fit.R")
)
mf <- file.path(out, "job-manifest.rds")
if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
  stop("Fit job manifest mismatch")
}
if (mode == "report" && !file.exists(mf)) {
  stop("Missing job; report mode never prepares")
}
if (dir.exists(out) &&
    length(list.files(out, all.files = TRUE, no.. = TRUE)) &&
    !file.exists(mf)) {
  stop("Nonempty job directory without wrapper manifest")
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
lock <- file.path(out, ".running-job")
if (!dir.create(lock, showWarnings = FALSE)) {
  stop("Fit job locked; inspect owner/process")
}

# ---- Run ---------------------------------------------------------------------

# Returns FALSE when a fit exists but the PC/GLIP pair is incomplete.
run <- function() {
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(
    list(pid = Sys.getpid(), started = Sys.time()),
    file.path(lock, "owner.rds")
  )
  # Write x once (atomically); afterwards only check it is unchanged.
  checked_save <- function(x, path) {
    if (file.exists(path)) {
      if (!identical(readRDS(path), x)) {
        stop("Saved job input/configuration changed")
      }
    } else {
      if (mode == "report") stop("Missing job input/configuration")
      saveRDS(x, paste0(path, ".tmp"))
      if (!file.rename(paste0(path, ".tmp"), path)) {
        stop("Job checkpoint failed")
      }
    }
  }
  checked_save(manifest, mf)
  input_path <- file.path(out, "input.rds")
  config_path <- file.path(out, "config.rds")
  checked_save(input, input_path)
  checked_save(config, config_path)
  result <- dmg_run_case(input_path, config_path, file.path(out, "result"), mode)
  if (!is.null(result$fit) && !result$fit$paired_complete) return(FALSE)
  TRUE
}
if (!run()) quit(status = 1L)
