### Beijing air quality: checkpoint the preprocessed daily inputs of every
### calendar window for both graph learners
### Usage: Rscript inst/code/beijing-daily-prepare.R [data_audit_dir]
###          [window_plan_dir] [output_dir] [variables]
### variables: comma-separated processes (default PM2.5,NO2,TEMP,WSPM; any of
### the ten candidates in beijing-daily-windows.R).
### Run from the repository root. Each window is preprocessed on its own (at
### least one observed hour per day, log pollutants, interior gaps of at most
### three days) and saved as windows/<window_id>.rds. Existing checkpoints are
### replayed and must be identical. No statistical tests or graph fits.

# ---- Helpers -----------------------------------------------------------------

# Validate the window plan against the agreed calendar schedule, preprocess and
# checkpoint each window, and return/write a per-window preparation summary.
beijing_prepare_windows <- function(data_dir, plan_dir, output_dir,
                                    vars = beijing_default_vars) {
  if (!is.character(vars) || length(vars) < 2L || anyDuplicated(vars) ||
      !all(vars %in% beijing_candidate_vars)) {
    stop("Variables must be distinct candidate processes")
  }
  paths <- c(
    file.path(data_dir, c("daily.csv", "counts.csv")),
    file.path(plan_dir, "windows.csv")
  )
  if (!all(file.exists(paths))) stop("Missing daily inputs or calendar window plan")
  daily <- read.csv(paths[1L], check.names = FALSE)
  counts <- read.csv(paths[2L], check.names = FALSE)
  plan <- read.csv(paths[3L], stringsAsFactors = FALSE)

  # The supplied plan must reproduce the agreed complete calendar schedule.
  expected <- beijing_daily_windows(as.Date(daily$date))
  expected$role <- beijing_window_role(expected$calendar_years)
  if (!all(names(expected) %in% names(plan))) stop("Incomplete window plan columns")
  plan$start_date <- as.Date(plan$start_date)
  plan$end_date <- as.Date(plan$end_date)
  if (!isTRUE(all.equal(plan[names(expected)], expected, check.attributes = FALSE))) {
    stop("Window plan differs from the agreed complete calendar schedule")
  }

  scripts <- file.path("inst/code", c(
    "beijing-daily-prepare.R", "beijing-daily-preprocess.R",
    "beijing-daily-windows.R"
  ))
  manifest <- list(
    version = 1L,
    stage = "Daily inputs for the agreed chronological windows",
    settings = list(
      vars = vars,
      min_hours = 1L, max_gap_days = 3L, log_pollutants = TRUE, test_lags = 1:7
    ),
    data_md5 = tools::md5sum(paths),
    source_md5 = tools::md5sum(scripts),
    R_version = as.character(getRversion())
  )
  manifest_path <- file.path(output_dir, "manifest.rds")
  # Refuse to mix outputs from different inputs, settings or source versions.
  if (file.exists(manifest_path) && !identical(readRDS(manifest_path), manifest)) {
    stop("Preparation configuration/source mismatch")
  }
  if (dir.exists(output_dir) &&
      length(list.files(output_dir, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(manifest_path)) {
    stop("Nonempty output directory without manifest")
  }
  dir.create(file.path(output_dir, "windows"), recursive = TRUE, showWarnings = FALSE)
  saveRDS(manifest, manifest_path)

  rows <- lapply(seq_len(nrow(plan)), function(i) {
    w <- plan[i, ]
    idx <- w$start_index:w$end_index
    prepared <- beijing_prepare_daily(
      daily[idx, ], counts[idx, ],
      min_hours = 1L, max_gap_days = 3L, log_pollutants = TRUE, vars = vars
    )
    stopifnot(
      nrow(prepared$data) == w$n_days,
      min(prepared$data$date) == w$start_date,
      max(prepared$data$date) == w$end_date,
      all(prepared$audit$date >= as.character(w$start_date)),
      all(prepared$audit$date <= as.character(w$end_date))
    )
    case <- list(version = 1L, window = w, V = vars, test_lags = 1:7, prepared = prepared)
    target <- file.path(output_dir, "windows", paste0(w$window_id, ".rds"))
    # Replay existing checkpoints; write new ones atomically.
    if (file.exists(target)) {
      if (!identical(readRDS(target), case)) {
        stop("Saved window replay differs: ", w$window_id)
      }
    } else {
      saveRDS(case, paste0(target, ".tmp"))
      if (!file.rename(paste0(target, ".tmp"), target)) stop("Could not checkpoint window")
    }
    data.frame(
      w,
      lagged_rows_if_complete = if (prepared$complete) w$n_days - 7L else NA_integer_,
      imputed_cells = sum(prepared$audit$imputed),
      unfilled_cells = sum(prepared$audit$missing_after_fill),
      ready = prepared$complete,
      checkpoint_md5 = unname(tools::md5sum(target))
    )
  })

  summary <- do.call(rbind, rows)
  write.csv(summary, file.path(output_dir, "preparation-summary.csv"), row.names = FALSE)
  capture.output(sessionInfo(), file = file.path(output_dir, "session-info.txt"))
  cat(
    "Prepared", nrow(summary), "windows;", sum(summary$ready), "complete;",
    sum(summary$imputed_cells), "filled cells across overlapping windows\n"
  )
  invisible(summary)
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  source("inst/code/beijing-daily-preprocess.R")
  source("inst/code/beijing-daily-windows.R")

  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 4L) {
    stop("Expected optional data audit, window plan, output directories and variables")
  }
  # Data audit directory with daily.csv and counts.csv
  data_dir <- if (length(args)) args[1L] else "inst/results/beijing-data-audit"
  # Calendar window plan directory with windows.csv
  plan_dir <- if (length(args) > 1L) args[2L] else "inst/results/beijing-daily-window-plan-v1"
  # Output directory for per-window checkpoints
  out <- if (length(args) > 2L) args[3L] else "inst/results/beijing-daily-inputs-v1"

  # Comma-separated processes
  vars <- if (length(args) > 3L) strsplit(args[4L], ",", fixed = TRUE)[[1L]] else beijing_default_vars
  beijing_prepare_windows(data_dir, plan_dir, out, vars)
}
