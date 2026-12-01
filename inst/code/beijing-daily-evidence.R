### Beijing air quality: shared raw F-test evidence for every prepared calendar
### window (full ordered query bank, max_size = 2, lags 1:7) over the prepared
### windows' processes
### Usage: Rscript inst/code/beijing-daily-evidence.R <prepared_input_dir>
###          <output_dir>
### Classical linear-regression F-tests without sample splitting or p-value
### adjustment. Both thresholds (.01 primary, .001 sensitivity) reuse the same
### raw p-values. Saved windows are validated and reused. No graph fitting.

# ---- Helpers -----------------------------------------------------------------

# Compute (or validate saved) raw test evidence for all 62 prepared windows and
# return/write a per-window summary with rejection counts at both thresholds.
beijing_daily_evidence <- function(input_dir, output_dir) {
  summary_path <- file.path(input_dir, "preparation-summary.csv")
  plan <- read.csv(summary_path, stringsAsFactors = FALSE)
  if (nrow(plan) != 62L || anyDuplicated(plan$window_id) || !all(plan$ready)) {
    stop("Expected all 62 complete approved windows")
  }
  inputs <- file.path(input_dir, "windows", paste0(plan$window_id, ".rds"))
  if (!all(file.exists(inputs)) ||
      !identical(unname(tools::md5sum(inputs)), plan$checkpoint_md5)) {
    stop("Prepared checkpoint hashes differ from the preparation summary")
  }
  # Processes of the prepared windows (all windows must agree).
  V <- unique(lapply(inputs, function(f) {
    x <- readRDS(f)
    if (is.null(x$V)) c("PM2.5", "NO2", "TEMP", "WSPM") else x$V
  }))
  if (length(V) != 1L) stop("Prepared windows disagree on their processes")
  V <- V[[1L]]
  sources <- c(
    "inst/code/beijing-daily-evidence.R", "inst/code/dmg-evaluation.R",
    "inst/code/dmg-test-decisions.R",
    list.files("R", pattern = "[.]R$", full.names = TRUE)
  )
  manifest <- list(
    stage = "Raw Beijing test evidence; no graph fits",
    settings = list(
      V = V, test_lags = 1:7, max_size = 2L,
      test = "arima", sample_split = FALSE, regression = "lrm", take_diff = "none",
      p_adjust_method = "none", window_scope = "One full prepared calendar window"
    ),
    input_md5 = tools::md5sum(c(summary_path, inputs)),
    source_md5 = tools::md5sum(sources),
    R_version = as.character(getRversion()),
    packages = vapply(
      c("muglip", "comets", "glip", "Formula", "data.table"),
      function(p) as.character(utils::packageVersion(p)), ""
    )
  )
  manifest_path <- file.path(output_dir, "manifest.rds")
  # Refuse to mix outputs from different inputs, settings or source versions.
  if (file.exists(manifest_path) && !identical(readRDS(manifest_path), manifest)) {
    stop("Evidence manifest mismatch")
  }
  if (dir.exists(output_dir) &&
      length(list.files(output_dir, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(manifest_path)) {
    stop("Nonempty output directory without manifest")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Writer lock: a second concurrent run stops instead of interleaving output.
  lock <- file.path(output_dir, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Evidence output is locked; inspect its owner")
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(list(pid = Sys.getpid(), started = Sys.time()), file.path(lock, "owner.rds"))
  saveRDS(manifest, manifest_path)

  rows <- lapply(seq_along(inputs), function(i) {
    x <- readRDS(inputs[i])
    data <- x$prepared$data
    if (!identical(names(data), c("date", V)) || !identical(x$test_lags, 1:7) ||
        !isTRUE(x$prepared$complete) || any(!is.finite(as.matrix(data[V]))) ||
        !identical(x$window$window_id, plan$window_id[i]) ||
        nrow(data) != plan$n_days[i] || any(diff(as.Date(data$date)) != 1)) {
      stop("Invalid prepared window: ", plan$window_id[i])
    }
    target <- file.path(output_dir, paste0(plan$window_id[i], ".rds"))
    if (file.exists(target)) {
      result <- readRDS(target)
      if (!identical(result$window, x$window) || !identical(result$V, V) ||
          !identical(result$input_md5, unname(tools::md5sum(inputs[i])))) {
        stop("Saved evidence input mismatch")
      }
    } else {
      # One full-window test per query; alpha here does not affect raw p-values.
      tests <- learn_dmg(data[V],
        lags = 1:7, max_size = 2L, test = "arima",
        window_size = nrow(data), type = "disjoint", parallel = FALSE,
        p.adjust.method = "none", alpha = .01,
        test_args = list(sample_split = FALSE, regression = "lrm"),
        take_diff = "none", return_tests_only = TRUE
      )
      result <- list(
        window = x$window, V = V, tests = tests,
        input_md5 = unname(tools::md5sum(inputs[i]))
      )
      # Validate full ordered bank before saving. Alpha does not alter raw tests.
      dmg_test_decisions(result$tests, V, .01, "none")
      saveRDS(result, paste0(target, ".tmp"))
      if (!file.rename(paste0(target, ".tmp"), target)) stop("Checkpoint rename failed")
    }
    primary <- dmg_test_decisions(result$tests, V, .01, "none")
    sensitivity <- dmg_test_decisions(result$tests, V, .001, "none")
    cat(i, "/", length(inputs), plan$window_id[i], "complete\n")
    data.frame(
      window_id = plan$window_id[i],
      role = plan$role[i],
      n_days = nrow(data),
      regression_rows = nrow(data) - 7L,
      n_queries = nrow(primary),
      rejected_0p01 = sum(primary$reject_noncausality),
      rejected_0p001 = sum(sensitivity$reject_noncausality),
      evidence_md5 = unname(tools::md5sum(target))
    )
  })

  summary <- do.call(rbind, rows)
  write.csv(summary, file.path(output_dir, "evidence-summary.csv"), row.names = FALSE)
  capture.output(sessionInfo(), file = file.path(output_dir, "session-info.txt"))
  invisible(summary)
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  # 1 prepared_input_dir  output of beijing-daily-prepare.R
  # 2 output_dir          evidence output directory
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Expected prepared input directory and output directory")
  devtools::load_all()
  source("inst/code/dmg-evaluation.R")
  source("inst/code/dmg-test-decisions.R")
  beijing_daily_evidence(args[1L], args[2L])
}
