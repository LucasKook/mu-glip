### Finite-sample DMG simulation (E2): prepare or replay one data case from the
### design's data.csv (graph, simulated series, oracle and raw F-test evidence).
### Never runs optimization.
### Usage:
###   Rscript inst/code/dmg-server-prepare.R <design_dir> <data_root> \
###     <data_id|row> [replay]
### An existing case is only re-checked; `replay` additionally regenerates it
### and requires an identical result (and recovers a missing checksum).

### CLI-ARGS
args <- commandArgs(trailingOnly = TRUE)
# args[1] design directory (with data.csv), args[2] data root,
# args[3] data ID or row number, args[4] optional literal "replay"
if (!length(args) %in% c(3L, 4L) || length(args) == 4L && args[4L] != "replay") {
  stop("Expected design directory, data root, data ID/row and optional replay")
}

devtools::load_all()
source("inst/code/dmg-evaluation.R")
source("inst/code/dmg-dgp.R")
source("inst/code/dmg-test-decisions.R")
source("inst/code/dmg-case-preparation.R")

# ---- Case configuration ------------------------------------------------------

table <- read.csv(file.path(args[1L], "data.csv"), stringsAsFactors = FALSE)
index <- if (grepl("^[0-9]+$", args[3L])) {
  as.integer(args[3L])
} else {
  match(args[3L], table$data_id)
}
if (is.na(index) || index < 1L || index > nrow(table)) {
  stop("Unknown data ID/row")
}
row <- table[index, ]
# Only the agreed test protocol is supported here.
stopifnot(
  row$test_lags == "1:10", row$dgp_lags %in% 1:4,
  row$test == "classical_linear_F", row$take_diff == "none",
  grepl("^[A-Za-z0-9_.-]+$", row$data_id)
)
config <- list(
  d = as.integer(row$d), n = as.integer(row$n),
  graph_seed = as.integer(row$graph_seed),
  data_seed = as.integer(row$data_seed),
  M1prob = row$M1prob, M2prob = row$M2prob,
  noise_sd = row$noise_sd,
  burnin = as.integer(row$burnin), test_lags = 1:10, alpha = .01,
  take_diff = row$take_diff, p_adjust_method = "none",
  max_size = as.integer(row$evidence_max_size)
)
# Large-radius panels have random coefficients scaled to the radius instead
# of the fixed coefficients (placed where those stand, after M2prob).
coefficients <- if ("dgp_radius" %in% names(row)) {
  list(dgp_radius = row$dgp_radius, coef_seed = as.integer(row$coef_seed),
       coef_low = row$coef_low, coef_high = row$coef_high)
} else {
  list(ar_own = row$ar_own, ar_coef = row$ar_coef, ar_conf = row$ar_conf,
       ar_lat = row$ar_lat)
}
k <- match("M2prob", names(config))
config <- c(config[seq_len(k)], coefficients, config[-seq_len(k)])
# VAR(p) designs, p > 1, split each observed effect over lags 1..p.
if (row$dgp_lags > 1L) {
  config$dgp_lag_weights <- as.numeric(strsplit(row$dgp_lag_weights, ",")[[1L]])
}
dmg_validate_case_config(config)

### Output
sources <- c(
  "inst/code/dmg-server-prepare.R", "inst/code/dmg-case-preparation.R",
  "inst/code/dmg-dgp.R", "inst/code/dmg-evaluation.R",
  "inst/code/dmg-test-decisions.R",
  list.files("R", pattern = "[.]R$", full.names = TRUE)
)
manifest <- list(
  config = config, design_row = row, source_md5 = tools::md5sum(sources),
  R_version = as.character(getRversion()), RNGkind = RNGkind(),
  package_versions = vapply(
    c("muglip", "comets", "glip", "Formula", "data.table"),
    function(p) as.character(utils::packageVersion(p)), ""
  )
)
out <- file.path(args[2L], row$data_id)
mf <- file.path(out, "manifest.rds")
# Refuse to mix outputs from different configurations or code.
if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
  stop("Data configuration/source mismatch")
}
if (dir.exists(out) &&
    length(list.files(out, all.files = TRUE, no.. = TRUE)) &&
    !file.exists(mf)) {
  stop("Nonempty data directory without manifest")
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
lock <- file.path(out, ".running")
if (!dir.create(lock, showWarnings = FALSE)) {
  stop("Data case locked; inspect owner/process")
}

# ---- Prepare / replay --------------------------------------------------------

# Use a function so lock cleanup also runs on a failed validation/replay.
run <- function() {
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(
    list(pid = Sys.getpid(), started = Sys.time()),
    file.path(lock, "owner.rds")
  )
  # Save via a temporary file and rename, so readers never see partial files.
  atomic <- function(x, path) {
    saveRDS(x, paste0(path, ".tmp"))
    if (!file.rename(paste0(path, ".tmp"), path)) {
      stop("Could not checkpoint data case")
    }
  }
  if (!file.exists(mf)) atomic(manifest, mf)
  target <- file.path(out, "case.rds")
  if (file.exists(target)) {
    validation_path <- file.path(out, "validation.rds")
    if (!file.exists(validation_path) && length(args) != 4L) {
      stop("Saved data checksum missing; use explicit replay to verify and recover it")
    }
    if (file.exists(validation_path) &&
        !identical(readRDS(validation_path)$data_md5, tools::md5sum(target))) {
      stop("Saved data checksum changed")
    }
    case <- readRDS(target)
    if (!identical(case$config, config)) {
      stop("Saved data configuration differs")
    }
    if (length(args) == 4L && !identical(case, dmg_prepare_case(config))) {
      stop("Data replay differs")
    }
  } else {
    case <- dmg_prepare_case(config)
    atomic(case, target)
  }
  # Check the saved evidence forms a complete, valid query bank.
  dmg_test_decisions(case$tests, colnames(case$data), .01, "none", config$max_size)
  saveRDS(
    list(
      data_md5 = tools::md5sum(target), n_rows = nrow(case$data),
      n_queries = nrow(case$tests), full_system_rho = case$full_system_rho
    ),
    file.path(out, "validation.rds")
  )
  capture.output(sessionInfo(), file = file.path(out, "session-info.txt"))
  cat(
    row$data_id, ":", nrow(case$data), "rows;", nrow(case$tests),
    "queries; rho", case$full_system_rho, "\n"
  )
}
run()
