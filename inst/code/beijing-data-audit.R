### Beijing air quality (Tiantan): data acquisition and descriptive
### missingness audit for ten processes (PM2.5, PM10, SO2, NO2, CO, O3, TEMP,
### PRES, DEWP, WSPM; the default analysis uses PM2.5, NO2, TEMP and WSPM)
### Usage: Rscript inst/code/beijing-data-audit.R [data_dir] [output_dir]
### Downloads the official UCI archive (md5-checked) if absent. No
### interpolation, transformations or graph learning. All timestamps encode
### the supplied local calendar in UTC, which avoids daylight-saving arithmetic.

### Args
# The audited processes (as beijing_audit_vars in beijing-daily-windows.R).
beijing_vars <- c("PM2.5", "PM10", "SO2", "NO2", "CO", "O3",
                  "TEMP", "PRES", "DEWP", "WSPM")
beijing_url <- paste0(
  "https://archive.ics.uci.edu/static/public/501/",
  "beijing+multi+site+air+quality+data.zip"
)
beijing_md5 <- "99b984f58bdf4feffd0769d30888721f"

# ---- Helpers -----------------------------------------------------------------

# Read the Tiantan station CSV and return hourly timestamps plus the selected
# variables. Rejects missing columns, other stations, gaps or duplicated hours.
beijing_read <- function(path) {
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  needed <- c("year", "month", "day", "hour", "station", beijing_vars)
  if (!all(needed %in% names(x))) stop("Missing required columns")
  if (anyNA(x[needed[1:5]]) || any(x$hour < 0 | x$hour > 23) ||
      any(x$station != "Tiantan")) {
    stop("Invalid Tiantan calendar/station")
  }
  stamp <- sprintf("%04d-%02d-%02d %02d:00:00", x$year, x$month, x$day, x$hour)
  time <- as.POSIXct(stamp, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  if (anyNA(time) ||
      any(format(time, "%Y-%m-%d %H:%M:%S", tz = "UTC") != stamp) ||
      anyDuplicated(time) || any(diff(as.numeric(time)) != 3600)) {
    stop("Timestamps must be unique, ordered and hourly without gaps")
  }
  is_infinite <- function(z) any(is.infinite(z))
  if (!all(vapply(x[beijing_vars], is.numeric, logical(1))) ||
      any(vapply(x[beijing_vars], is_infinite, logical(1)))) {
    stop("Non-numeric or infinite measurements")
  }
  data.frame(time = time, x[beijing_vars], check.names = FALSE)
}

# Length of the longest run of TRUE values in a logical vector (0 if none).
beijing_longest <- function(flag) {
  runs <- rle(flag)
  if (!any(runs$values)) return(0L)
  max(runs$lengths[runs$values])
}

# Descriptive summaries of the hourly series: per-variable hourly missingness,
# daily means (missing hours omitted) with observed-hour counts, joint daily
# coverage at several minimum-hour thresholds, and monthly missing counts.
beijing_summarize <- function(x) {
  dates <- as.Date(x$time, tz = "UTC")
  groups <- split(seq_len(nrow(x)), dates)
  daily <- data.frame(date = as.Date(names(groups)), row.names = NULL)
  counts <- daily
  hourly <- do.call(rbind, lapply(beijing_vars, function(v) {
    z <- x[[v]]
    data.frame(
      variable = v, hours = length(z), missing = sum(is.na(z)),
      missing_fraction = mean(is.na(z)),
      longest_missing_hours = beijing_longest(is.na(z)),
      nonpositive_observed = sum(z <= 0, na.rm = TRUE),
      minimum = if (all(is.na(z))) NA_real_ else min(z, na.rm = TRUE),
      maximum = if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE)
    )
  }))
  for (v in beijing_vars) {
    daily[[v]] <- vapply(groups, function(i) {
      z <- x[[v]][i]
      if (all(is.na(z))) NA_real_ else mean(z, na.rm = TRUE)
    }, numeric(1))
    counts[[v]] <- vapply(groups, function(i) sum(!is.na(x[[v]][i])), integer(1))
  }
  thresholds <- do.call(rbind, lapply(c(1L, 18L, 24L), function(k) {
    available <- as.matrix(counts[beijing_vars]) >= k
    joint <- rowSums(available) == length(beijing_vars)
    data.frame(
      min_hours_per_variable = k, days = nrow(counts),
      joint_available_days = sum(joint), unavailable_days = sum(!joint),
      longest_joint_available_days = beijing_longest(joint),
      longest_joint_unavailable_days = beijing_longest(!joint)
    )
  }))
  month_rows <- split(seq_len(nrow(x)), format(x$time, "%Y-%m"))
  monthly <- do.call(rbind, lapply(month_rows, function(i) {
    data.frame(
      month = format(x$time[i[1L]], "%Y-%m"), variable = beijing_vars,
      hours = length(i),
      missing = vapply(x[i, beijing_vars], function(z) sum(is.na(z)), integer(1)),
      row.names = NULL
    )
  }))
  list(
    hourly = hourly, daily = daily, counts = counts, thresholds = thresholds,
    monthly = monthly
  )
}

# Acquire and verify the archive, extract the Tiantan station file, and write
# the hourly data, summaries, data dictionary and provenance to output_dir.
beijing_audit <- function(data_dir = "inst/data/beijing-air",
                          output_dir = "inst/results/beijing-data-audit") {
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  archive <- file.path(data_dir, "uci-501.zip")
  if (!file.exists(archive)) {
    part <- paste0(archive, ".part")
    download.file(beijing_url, part, mode = "wb", quiet = FALSE)
    if (unname(tools::md5sum(part)) != beijing_md5) {
      stop("Downloaded archive checksum mismatch")
    }
    if (!file.rename(part, archive)) stop("Could not finalize download")
  }
  if (unname(tools::md5sum(archive)) != beijing_md5) {
    stop("Archive checksum mismatch")
  }

  # Extract only the nested official data archive and the chosen station.
  nested <- "PRSA2017_Data_20130301-20170228.zip"
  unzip(archive, files = nested, exdir = data_dir, overwrite = TRUE)
  nested_path <- file.path(data_dir, nested)
  members <- unzip(nested_path, list = TRUE)$Name
  member <- members[
    grepl("(^|/)PRSA_Data_Tiantan_20130301-20170228[.]csv$", members)
  ]
  if (length(member) != 1L || grepl("(^/|[.][.])", member)) {
    stop("Unexpected station archive")
  }
  unzip(nested_path, files = member, exdir = data_dir, overwrite = TRUE)
  raw_path <- file.path(data_dir, member)
  x <- beijing_read(raw_path)
  expected <- seq(
    as.POSIXct("2013-03-01", tz = "UTC"),
    as.POSIXct("2017-02-28 23:00:00", tz = "UTC"),
    by = "hour"
  )
  stopifnot(identical(x$time, expected), nrow(x) == 35064L)
  z <- beijing_summarize(x)

  # Write the hourly data, summaries, dictionary and provenance.
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  # Daily means are audit candidates with counts, not an analysis-ready series.
  write.csv(x, file.path(output_dir, "tiantan-four-hourly.csv"), row.names = FALSE)
  for (nm in names(z)) {
    write.csv(z[[nm]], file.path(output_dir, paste0(nm, ".csv")), row.names = FALSE)
  }
  dictionary <- data.frame(
    variable = beijing_vars,
    description = c(
      "PM2.5 concentration", "PM10 concentration", "SO2 concentration",
      "NO2 concentration", "CO concentration", "O3 concentration", "Temperature",
      "Pressure", "Dew point temperature", "Wind speed"
    ),
    units = c(rep("ug/m^3", 6), "degree Celsius", "hPa", "degree Celsius", "m/s")
  )
  write.csv(dictionary, file.path(output_dir, "data-dictionary.csv"), row.names = FALSE)
  provenance <- list(
    version = 1L, station = "Tiantan", variables = beijing_vars,
    url = beijing_url, doi = "10.24432/C5RK5G", license = "CC BY 4.0",
    citation = paste(
      "Chen, S. (2017). Beijing Multi-Site Air Quality [Dataset].",
      "UCI Machine Learning Repository."
    ),
    hashes = tools::md5sum(c(archive, nested_path, raw_path)),
    calendar = "Supplied local date/hour labels encoded in UTC; no timezone conversion",
    preprocessing = "None; daily means omit missing hours and are accompanied by counts",
    script_md5 = tools::md5sum("inst/code/beijing-data-audit.R")
  )
  saveRDS(provenance, file.path(output_dir, "provenance.rds"))
  capture.output(str(provenance), file = file.path(output_dir, "provenance.txt"))
  capture.output(sessionInfo(), file = file.path(output_dir, "session-info.txt"))
  print(z$hourly, row.names = FALSE)
  print(z$thresholds, row.names = FALSE)
  invisible(z)
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  # Optional positional arguments: [data_dir] [output_dir]
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) {
    stop("Usage: Rscript inst/code/beijing-data-audit.R [data_dir] [output_dir]")
  }
  do.call(beijing_audit, as.list(args))
}
