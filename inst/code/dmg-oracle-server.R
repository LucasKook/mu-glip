### Oracle-corruption experiment (E1): run one server or local task
### Selects a single row of the design; never runs the grid implicitly.
### Run from repo root:
###   Rscript inst/code/dmg-oracle-server.R <design_dir> <work_root> \
###     <data|replay|prepare|fit|report> <id|row> [seconds threads]
### data/replay select data.csv rows; other modes select fits.csv rows and
### require explicit seconds (60 or 300) and threads.
### Prebuild work_root/fits/constraint-cache before parallel fitting tasks.

# ---- Helpers -----------------------------------------------------------------

# Run one task: prepare/replay an oracle bank (data, replay), or prepare,
# fit or report one paired PC/GLIP case via dmg_run_case(). Fit outputs go to
# work_root/fits/<case_id>/s<seconds>_t<threads>.
dmg_oracle_server <- function(design_dir, work_root, mode, selector,
                              seconds = NULL, threads = NULL,
                              optimizer = dmg_optim) {
  if (!mode %in% c("data", "replay", "prepare", "fit", "report")) {
    stop("Invalid mode")
  }
  if (!mode %in% c("data", "replay") &&
      (length(seconds) != 1L || !seconds %in% c(60, 300) ||
       length(threads) != 1L || !is.finite(threads) || threads < 1 ||
       threads != as.integer(threads))) {
    stop("Explicit seconds (60/300) and threads required")
  }

  # The saved design must equal the agreed grid for its graph IDs.
  fits <- read.csv(file.path(design_dir, "fits.csv"), stringsAsFactors = FALSE)
  data <- read.csv(file.path(design_dir, "data.csv"), stringsAsFactors = FALSE)
  expected <- dmg_oracle_design(sort(unique(fits$graph_id)))
  if (nrow(fits) != nrow(expected) ||
      !setequal(fits$case_id, expected$case_id) ||
      !isTRUE(all.equal(
        fits, expected[match(fits$case_id, expected$case_id), ],
        check.attributes = FALSE
      ))) {
    stop("Oracle fit design differs from agreed grid")
  }
  profile_fields <- c("profile", "alpha", "adjustment", "objective", "case_id")
  expected_data <- unique(expected[setdiff(names(expected), profile_fields)])
  if (nrow(data) != nrow(expected_data) || anyDuplicated(data$data_id) ||
      !isTRUE(all.equal(
        data, expected_data[match(data$data_id, expected_data$data_id), ],
        check.attributes = FALSE
      ))) {
    stop("Oracle data design differs from agreed grid")
  }

  # Select the row by ID or by 1-based row number.
  table <- if (mode %in% c("data", "replay")) data else fits
  key <- if (mode %in% c("data", "replay")) table$data_id else table$case_id
  index <- if (grepl("^[0-9]+$", selector)) {
    as.integer(selector)
  } else {
    match(selector, key)
  }
  if (is.na(index) || index < 1L || index > nrow(table)) {
    stop("Unknown oracle ID/row")
  }
  row <- table[index, ]
  bank_row <- data[match(row$data_id, data$data_id), ]
  data_root <- file.path(work_root, "data")
  if (mode %in% c("data", "replay")) {
    case <- dmg_oracle_prepare(bank_row, data_root, replay = mode == "replay")
    cat(row$data_id, ":", nrow(case$tests),
        "oracle decisions prepared; no optimization\n")
    return(invisible(case))
  }

  # Fitting modes read the validated oracle bank.
  data_dir <- file.path(data_root, row$data_id)
  path <- file.path(data_dir, "case.rds")
  validation <- file.path(data_dir, "validation.rds")
  if (!file.exists(path) || !file.exists(validation)) {
    stop("Prepare the oracle bank first")
  }
  data_md5 <- readRDS(validation)$case_md5
  if (!identical(data_md5, tools::md5sum(path))) {
    stop("Oracle data checksum changed")
  }
  case <- readRDS(path)
  if (!identical(case$design_row, bank_row)) {
    stop("Oracle data/design identity differs")
  }
  audit <- dmg_oracle_audit(case, bank_row)
  input <- list(
    tests = case$tests, graph = case$graph, oracle = case$oracle,
    corruption = case$corruption, corruption_summary = audit,
    data_id = row$data_id, data_md5 = data_md5
  )
  fit_root <- file.path(work_root, "fits")
  config <- list(
    V = case$V, alpha = row$alpha, adjustment = row$adjustment,
    objective = row$objective, max_size = as.integer(row$max_size),
    solver_args = list(
      TimeLimit = seconds, Threads = as.integer(threads),
      Seed = 1L, MIPGap = 0, MIPGapAbs = 0
    ),
    cache_dir = file.path(fit_root, "constraint-cache")
  )

  # Parallel fits only read a complete cache built for this optimizer source.
  if (mode == "fit") {
    cm <- file.path(config$cache_dir, "cache-manifest.rds")
    if (!file.exists(cm) ||
        dir.exists(file.path(config$cache_dir, ".building"))) {
      stop("Prebuild the constraint cache before parallel fitting")
    }
    cached <- readRDS(cm)
    identity <- list(
      optimizer_md5 = tools::md5sum("R/dmg_optim.R"),
      R_version = as.character(getRversion()),
      Matrix_version = as.character(packageVersion("Matrix"))
    )
    files <- file.path(config$cache_dir, paste0(
      c("lhs", "rhs", "dmin", "bmin", "lmin"),
      "dim", row$d, "max", row$max_size, c(".mtx", rep(".rds", 4))
    ))
    if (!identical(cached$identity, identity) ||
        !all(files %in% names(cached$files)) ||
        !identical(tools::md5sum(files), cached$files[files])) {
      stop("Constraint cache differs or is incomplete")
    }
  }

  # Budget/thread-specific job directory, guarded by a manifest and a lock.
  out <- file.path(fit_root, row$case_id, paste0("s", seconds, "_t", threads))
  mf <- file.path(out, "job-manifest.rds")
  manifest <- list(
    design_row = row, config = config, data_md5 = data_md5,
    wrapper_md5 = tools::md5sum("inst/code/dmg-oracle-server.R")
  )
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Oracle job manifest mismatch")
  }
  if (mode == "report" && !file.exists(mf)) {
    stop("Missing job; report never prepares")
  }
  if (dir.exists(out) &&
      length(list.files(out, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty oracle job without manifest")
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(out, ".running-job")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Oracle job locked; inspect owner/process")
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(
    list(pid = Sys.getpid(), started = Sys.time()),
    file.path(lock, "owner.rds")
  )

  # Save new inputs, or check that existing ones are unchanged.
  checked_save <- function(x, path) {
    if (file.exists(path)) {
      if (!identical(readRDS(path), x)) {
        stop("Saved oracle job input/configuration differs")
      }
    } else {
      if (mode == "report") stop("Missing oracle job input/configuration")
      dmg_save_case_rds(x, path)
    }
  }
  checked_save(manifest, mf)
  input_path <- file.path(out, "input.rds")
  config_path <- file.path(out, "config.rds")
  checked_save(input, input_path)
  checked_save(config, config_path)
  dmg_run_case(input_path, config_path, file.path(out, "result"), mode,
               optimizer)
}

# ---- Run task ----------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% c(4L, 6L)) {
    stop(
      "Expected design dir, work root, mode, ID/row and optional seconds/threads"
    )
  }
  devtools::load_all()
  for (f in c("dmg-corrupted-pval.R", "dmg-evaluation.R",
              "dmg-test-decisions.R", "dmg-paired-learning.R",
              "dmg-fit-case.R", "dmg-oracle-design.R", "dmg-oracle-data.R")) {
    source(file.path("inst/code", f))
  }
  z <- dmg_oracle_server(
    args[1L], # design directory
    args[2L], # work root (data/ and fits/ subdirectories)
    args[3L], # mode
    args[4L], # data_id/case_id or row number
    if (length(args) == 6L) as.numeric(args[5L]) else NULL, # time limit (s)
    if (length(args) == 6L) as.numeric(args[6L]) else NULL # Gurobi threads
  )
  # Exit nonzero unless the paired PC/GLIP fit is complete.
  if (!is.null(z$fit) && !z$fit$paired_complete) quit(status = 1L)
}
