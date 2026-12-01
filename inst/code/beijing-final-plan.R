### Beijing air quality: build the paired PC/GLIP application plan from saved
### raw evidence (62 windows x 3 alpha/weight profiles = 186 cases; or the
### selected profiles only)
### Usage: Rscript inst/code/beijing-final-plan.R <evidence_dir> <plan_dir>
###          <60|300> <threads> [profiles]
### profiles: comma-separated subset of primary,threshold,weight (default all).
### Writes plan.csv, one fit configuration per case under configs/ and a
### manifest. Profiles: constant/.01 primary, constant/.001 threshold
### sensitivity, log/.01 weight sensitivity. Never fits graphs.

# ---- Helpers -----------------------------------------------------------------

# Validate the saved evidence against the agreed window schedule, then write the
# per-case fit configurations and plan.csv. Returns the plan invisibly.
beijing_final_plan <- function(evidence_dir, output_dir, seconds, threads,
                               profile_names = c("primary", "threshold", "weight")) {
  if (length(seconds) != 1L || !seconds %in% c(60, 300) ||
      length(threads) != 1L || !is.finite(threads) || threads < 1 ||
      threads != as.integer(threads)) {
    stop("Explicit 60/300 second cap and positive integer threads required")
  }
  schedule <- beijing_daily_windows(
    seq(as.Date("2013-03-01"), as.Date("2017-02-28"), by = "day")
  )
  schedule$role <- beijing_window_role(schedule$calendar_years)

  # Saved evidence must cover exactly the agreed schedule, with matching hashes.
  summary_path <- file.path(evidence_dir, "evidence-summary.csv")
  summary <- read.csv(summary_path, stringsAsFactors = FALSE)
  if (nrow(summary) != 62L || anyDuplicated(summary$window_id) ||
      !setequal(summary$window_id, schedule$window_id)) {
    stop("Expected agreed 62-window evidence schedule")
  }
  summary <- summary[match(schedule$window_id, summary$window_id), ]
  paths <- file.path(evidence_dir, paste0(schedule$window_id, ".rds"))
  if (!all(file.exists(paths)) ||
      !identical(unname(tools::md5sum(paths)), summary$evidence_md5)) {
    stop("Evidence checksum differs from summary")
  }
  V <- readRDS(paths[1L])$V
  if (!is.character(V) || length(V) != 4L || !all(V %in% beijing_candidate_vars)) {
    stop("Evidence must cover four candidate processes")
  }
  for (i in seq_along(paths)) {
    x <- readRDS(paths[i])
    w <- x$window
    if (!identical(x$V, V) || !is.data.frame(w) || nrow(w) != 1L ||
        !all(names(schedule) %in% names(w)) ||
        !isTRUE(all.equal(w[names(schedule)], schedule[i, ], check.attributes = FALSE)) ||
        summary$role[i] != schedule$role[i] ||
        summary$n_days[i] != schedule$n_days[i] ||
        summary$regression_rows[i] != schedule$n_days[i] - 7L ||
        summary$n_queries[i] != 48L) {
      stop("Evidence window identity or row coverage differs")
    }
    dmg_test_decisions(x$tests, V, .01, "none", max_size = 2L)
  }

  profiles <- beijing_profiles(profile_names)
  sources <- c(
    "inst/code/beijing-final-plan.R", "inst/code/beijing-daily-windows.R",
    "inst/code/dmg-run-plan.R", "inst/code/dmg-fit-case.R",
    "inst/code/dmg-paired-learning.R", "inst/code/dmg-test-decisions.R",
    "inst/code/dmg-evaluation.R",
    list.files("R", pattern = "[.]R$", full.names = TRUE)
  )
  manifest <- list(
    stage = "Agreed Beijing final application plan; no graph fits",
    schedule = schedule,
    profiles = profiles,
    V = V,
    seconds = seconds,
    threads = as.integer(threads),
    input_md5 = tools::md5sum(c(summary_path, paths)),
    source_md5 = tools::md5sum(sources),
    R_version = as.character(getRversion())
  )
  manifest_path <- file.path(output_dir, "manifest.rds")
  # Refuse to mix outputs from different inputs, settings or source versions.
  if (file.exists(manifest_path) && !identical(readRDS(manifest_path), manifest)) {
    stop("Application plan manifest mismatch")
  }
  if (dir.exists(output_dir) &&
      length(list.files(output_dir, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(manifest_path)) {
    stop("Nonempty application plan without manifest")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Writer lock: a second concurrent run stops instead of interleaving output.
  lock <- file.path(output_dir, ".planning")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Application plan locked")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(list(pid = Sys.getpid(), started = Sys.time()), file.path(lock, "owner.rds"))
  saveRDS(manifest, manifest_path)
  dir.create(file.path(output_dir, "configs"), showWarnings = FALSE)

  # One case per window x profile; saved configurations must not change.
  rows <- list()
  for (i in seq_len(nrow(schedule))) {
    for (j in seq_len(nrow(profiles))) {
      id <- paste(
        schedule$window_id[i], profiles$profile[j],
        paste0("s", seconds, "_t", threads),
        sep = "_"
      )
      config <- list(
        V = V,
        alpha = profiles$alpha[j],
        adjustment = "none",
        objective = profiles$objective[j],
        max_size = 2L,
        solver_args = list(
          TimeLimit = seconds, Threads = as.integer(threads), Seed = 1L,
          MIPGap = 0, MIPGapAbs = 0
        ),
        cache_dir = file.path(output_dir, "constraint-cache")
      )
      config_path <- file.path(output_dir, "configs", paste0(id, ".rds"))
      if (file.exists(config_path) && !identical(readRDS(config_path), config)) {
        stop("Saved application config differs")
      }
      if (!file.exists(config_path)) saveRDS(config, config_path)
      rows[[length(rows) + 1L]] <- cbind(
        data.frame(case_id = id, input_path = paths[i], config_path = config_path),
        schedule[i, ], profiles[j, ],
        seconds = seconds, threads = as.integer(threads)
      )
    }
  }
  plan <- do.call(rbind, rows)
  rownames(plan) <- NULL
  write.csv(plan, file.path(output_dir, "plan.csv"), row.names = FALSE)
  invisible(plan)
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  # 1 evidence_dir  output of beijing-daily-evidence.R
  # 2 plan_dir      new (or matching) plan output directory
  # 3 seconds       Gurobi time limit per fit: 60 or 300
  # 4 threads       Gurobi threads per fit
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% 4:5) stop("Expected evidence dir, plan dir, seconds, threads [profiles]")
  for (f in c("beijing-daily-windows.R", "dmg-evaluation.R", "dmg-test-decisions.R")) {
    source(file.path("inst/code", f))
  }
  profile_names <- if (length(args) == 5L) {
    strsplit(args[5L], ",", fixed = TRUE)[[1L]]
  } else {
    c("primary", "threshold", "weight")
  }
  plan <- beijing_final_plan(
    args[1L], args[2L], as.numeric(args[3L]), as.numeric(args[4L]), profile_names
  )
  cat("Prepared", nrow(plan), "paired fits; no experiments launched\n")
}
