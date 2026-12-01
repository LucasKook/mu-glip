### Beijing air quality: daily preprocessing of the selected processes
### (default PM2.5, NO2, TEMP, WSPM), reusable inside each analysis window
### Usage: Rscript inst/code/beijing-daily-preprocess.R <audit_dir> <out_dir>
###          <min_hours> <max_gap_days> <log_pollutants:TRUE|FALSE>
### Days with fewer than min_hours observed hours are set missing; pollutants are
### optionally log-transformed; interior gaps of at most max_gap_days are filled
### linearly on the transformed scale. Interpolation never borrows values from
### outside the supplied window. The standalone CLI is an exploratory full-series
### run; the application applies beijing_prepare_daily() per window.

# ---- Helpers -----------------------------------------------------------------

# Preprocess daily means given matching per-day observed-hour counts. Returns the
# prepared data, a cell-level audit (coverage rejection, imputation, remaining
# missingness), a completeness flag and the settings used. vars selects the
# processes; with log_pollutants, those among PM2.5, PM10, SO2, NO2, CO and O3
# are log-transformed.
beijing_prepare_daily <- function(daily, counts, min_hours, max_gap_days,
                                  log_pollutants,
                                  vars = c("PM2.5", "NO2", "TEMP", "WSPM")) {
  if (!is.character(vars) || length(vars) < 2L || anyDuplicated(vars)) {
    stop("Select at least two distinct processes")
  }
  if (!all(c("date", vars) %in% names(daily)) ||
      !all(c("date", vars) %in% names(counts))) {
    stop("Missing selected columns")
  }
  dates <- as.Date(daily$date)
  if (!length(dates) || anyNA(dates) || any(diff(dates) != 1) ||
      !identical(dates, as.Date(counts$date))) {
    stop("Expected matching contiguous daily dates")
  }
  if (length(min_hours) != 1L || !is.finite(min_hours) || min_hours < 1 ||
      min_hours > 24 || min_hours != as.integer(min_hours) ||
      length(max_gap_days) != 1L || !is.finite(max_gap_days) ||
      max_gap_days < 0 || max_gap_days != as.integer(max_gap_days) ||
      length(log_pollutants) != 1L || !is.logical(log_pollutants) ||
      is.na(log_pollutants)) {
    stop("Invalid preprocessing settings")
  }
  x <- as.matrix(daily[vars])
  n <- as.matrix(counts[vars])
  if (!is.numeric(x) || any(is.infinite(x)) || !is.numeric(n) || anyNA(n) ||
      any(n < 0 | n > 24 | n != as.integer(n)) ||
      any((n == 0) != is.na(x))) {
    stop("Invalid means or observation counts")
  }

  # Drop daily means based on too few observed hours.
  rejected <- n < min_hours
  x[rejected] <- NA_real_
  if (log_pollutants) {
    pollutants <- which(vars %in% c("PM2.5", "PM10", "SO2", "NO2", "CO", "O3"))
    if (any(x[, pollutants, drop = FALSE] <= 0, na.rm = TRUE)) {
      stop("Log pollutants must be positive")
    }
    x[, pollutants] <- log(x[, pollutants, drop = FALSE])
  }
  before <- x

  # Fill short interior gaps linearly between the bounding observed days; gaps
  # touching either window boundary stay missing.
  for (j in seq_along(vars)) {
    runs <- rle(is.na(x[, j]))
    ends <- cumsum(runs$lengths)
    for (k in which(runs$values & runs$lengths <= max_gap_days)) {
      end <- ends[k]
      start <- end - runs$lengths[k] + 1L
      if (start == 1L || end == nrow(x)) next
      x[start:end, j] <- stats::approx(
        c(start - 1L, end + 1L),
        x[c(start - 1L, end + 1L), j],
        xout = start:end
      )$y
    }
  }

  cells <- expand.grid(
    date = as.character(dates), variable = vars, stringsAsFactors = FALSE
  )
  cells$observed_hours <- as.vector(n)
  cells$coverage_rejected <- as.vector(rejected)
  cells$missing_before_fill <- as.vector(is.na(before))
  cells$imputed <- as.vector(is.na(before) & !is.na(x))
  cells$missing_after_fill <- as.vector(is.na(x))
  list(
    data = data.frame(date = dates, x, check.names = FALSE),
    audit = cells,
    complete = !anyNA(x),
    settings = list(
      vars = vars,
      log_vars = vars[vars %in% c("PM2.5", "PM10", "SO2", "NO2", "CO", "O3")],
      min_hours = min_hours,
      max_gap_days = max_gap_days,
      log_pollutants = log_pollutants,
      interpolation =
        "Linear on transformed scale; interior gaps only, within supplied window"
    )
  )
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  # 1 audit_dir      directory with daily.csv and counts.csv from the data audit
  # 2 out_dir        output directory (must be new or hold a matching config)
  # 3 min_hours      minimum observed hours for a daily mean to be kept
  # 4 max_gap_days   longest interior gap (days) to interpolate
  # 5 log_pollutants TRUE/FALSE: log-transform PM2.5 and NO2
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 5L || !args[5L] %in% c("TRUE", "FALSE")) {
    stop(paste0(
      "Usage: Rscript inst/code/beijing-daily-preprocess.R <audit_dir> ",
      "<out_dir> <min_hours> <max_gap_days> <TRUE|FALSE>"
    ))
  }
  paths <- file.path(args[1L], c("daily.csv", "counts.csv"))
  prepared <- beijing_prepare_daily(
    read.csv(paths[1L], check.names = FALSE),
    read.csv(paths[2L], check.names = FALSE),
    as.numeric(args[3L]),
    as.numeric(args[4L]),
    as.logical(args[5L])
  )

  ### Output
  configuration <- list(
    stage = "Full-series daily preprocessing (diagnostic command line)",
    settings = prepared$settings,
    source_md5 = tools::md5sum(paths),
    script_md5 = tools::md5sum("inst/code/beijing-daily-preprocess.R")
  )
  out <- args[2L]
  config_path <- file.path(out, "configuration.rds")
  # Refuse to mix outputs from different settings or source versions.
  if (file.exists(config_path) && !identical(readRDS(config_path), configuration)) {
    stop("Output configuration/source mismatch; use a separate output directory")
  }
  if (dir.exists(out) &&
      length(list.files(out, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(config_path)) {
    stop("Nonempty output directory lacks configuration")
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(configuration, config_path)
  write.csv(prepared$data, file.path(out, "daily-prepared.csv"), row.names = FALSE)
  write.csv(prepared$audit, file.path(out, "cell-audit.csv"), row.names = FALSE)
  saveRDS(prepared, file.path(out, "prepared.rds"))
  capture.output(sessionInfo(), file = file.path(out, "session-info.txt"))
  cat(
    "Daily dates:", nrow(prepared$data),
    "; filled cells:", sum(prepared$audit$imputed),
    "; unfilled cells:", sum(prepared$audit$missing_after_fill), "\n"
  )
}
