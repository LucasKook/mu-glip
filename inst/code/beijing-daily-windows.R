### Beijing air quality: chronological calendar windows for the stability
### application (one calendar year primary, two calendar years sensitivity)
### Usage: Rscript inst/code/beijing-daily-windows.R [data_audit_dir] [output_dir]
### Windows start on the first of each month; the end date is inclusive, one day
### before the calendar anniversary. Only complete windows are kept and leap
### days are retained.

# ---- Helpers -----------------------------------------------------------------

# Variables of the application: the default four processes, the nine candidate
# processes for the variable-subset analysis and the pollutants that are
# log-transformed. Excluded: RAIN (mostly zero), the categorical wind direction
# and SO2, whose 18-day gap leaves 29 of the 62 windows incomplete after the
# three-day interpolation; beijing_audit_vars keeps SO2 in the data audit.
beijing_default_vars <- c("PM2.5", "NO2", "TEMP", "WSPM")
beijing_candidate_vars <- c("PM2.5", "PM10", "NO2", "CO", "O3",
                            "TEMP", "PRES", "DEWP", "WSPM")
beijing_audit_vars <- c("PM2.5", "PM10", "SO2", "NO2", "CO", "O3",
                        "TEMP", "PRES", "DEWP", "WSPM")
beijing_log_vars <- c("PM2.5", "PM10", "SO2", "NO2", "CO", "O3")

# Alpha/weight profiles in their fixed order; `which` selects a subset (the
# variable-subset analysis uses the primary profile only).
beijing_profiles <- function(which = c("primary", "threshold", "weight")) {
  all <- data.frame(
    profile = c("primary", "threshold", "weight"),
    alpha = c(.01, .001, .01),
    objective = c("unit_mismatch", "unit_mismatch", "log_mismatch")
  )
  if (!length(which) || anyDuplicated(which) || !all(which %in% all$profile)) {
    stop("Unknown or duplicate profile")
  }
  out <- all[all$profile %in% which, ]
  rownames(out) <- NULL
  out
}

# Window role: one-calendar-year windows are the primary analysis, two-year
# windows the window-length sensitivity analysis.
beijing_window_role <- function(calendar_years) {
  ifelse(calendar_years == 1L, "primary", "sensitivity")
}

# Enumerate complete calendar windows of the given widths (in years) over a
# contiguous daily date vector. Returns one row per window with its ID, dates,
# 1-based indices into `dates` and length in days.
beijing_daily_windows <- function(dates, years = c(2L, 1L)) {
  dates <- as.Date(dates)
  if (!length(dates) || anyNA(dates) || any(diff(dates) != 1)) {
    stop("Expected contiguous unique daily dates")
  }
  if (!is.numeric(years) || !length(years) || any(!is.finite(years)) ||
      any(years < 1 | years != as.integer(years)) || anyDuplicated(years)) {
    stop("Invalid calendar-year widths")
  }
  first <- as.Date(format(dates[1L], "%Y-%m-01"))
  starts <- seq(first, dates[length(dates)], by = "month")
  starts <- starts[starts >= dates[1L]]
  plans <- lapply(years, function(y) {
    end_exclusive <- as.Date(sprintf(
      "%04d-%s",
      as.integer(format(starts, "%Y")) + y,
      format(starts, "%m-01")
    ))
    keep <- end_exclusive <= dates[length(dates)] + 1L
    if (!any(keep)) return(NULL)
    begin <- starts[keep]
    end <- end_exclusive[keep] - 1L
    data.frame(
      window_id = paste0(
        "years", y, "_", format(begin, "%Y%m%d"), "_", format(end, "%Y%m%d")
      ),
      calendar_years = rep(y, length(begin)),
      start_date = begin,
      end_date = end,
      start_index = match(begin, dates),
      end_index = match(end, dates),
      n_days = as.integer(end - begin) + 1L
    )
  })
  result <- do.call(rbind, plans)
  if (is.null(result) || !nrow(result)) {
    stop("No complete calendar windows fit the date range")
  }
  rownames(result) <- NULL
  result
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Expected optional data audit and output directories")
  # Data audit directory containing daily.csv
  data_dir <- if (length(args)) args[1L] else "inst/results/beijing-data-audit"
  # Output directory for the window plan
  out <- if (length(args) > 1L) args[2L] else "inst/results/beijing-daily-window-plan-v1"

  path <- file.path(data_dir, "daily.csv")
  dates <- as.Date(read.csv(path)$date)
  plan <- beijing_daily_windows(dates)
  plan$role <- beijing_window_role(plan$calendar_years)

  ### Output
  configuration <- list(
    stage = "Agreed chronological window schedule",
    primary_years = 1L,
    sensitivity_years = 2L,
    stride = "Calendar month, starting on day 1",
    endpoints = "Inclusive end, one day before calendar anniversary; complete windows only",
    source_md5 = tools::md5sum(c(path, "inst/code/beijing-daily-windows.R"))
  )
  config_path <- file.path(out, "configuration.rds")
  # Refuse to mix outputs from different settings or source versions.
  if (file.exists(config_path) && !identical(readRDS(config_path), configuration)) {
    stop("Window plan configuration/source mismatch")
  }
  if (dir.exists(out) &&
      length(list.files(out, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(config_path)) {
    stop("Nonempty output directory without configuration")
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(configuration, config_path)
  write.csv(plan, file.path(out, "windows.csv"), row.names = FALSE)
  capture.output(sessionInfo(), file = file.path(out, "session-info.txt"))
  window_counts <- function(x) c(windows = length(x), min = min(x), max = max(x))
  print(aggregate(n_days ~ role, plan, window_counts), row.names = FALSE)
}
