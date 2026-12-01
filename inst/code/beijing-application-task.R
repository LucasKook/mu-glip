### Beijing air quality: run one explicitly selected case of the application
### plan (one task; no grid or scheduler submission)
### Usage: Rscript inst/code/beijing-application-task.R <plan_dir> <run_dir>
###          <prepare|fit|report> <case_id|row>
### Revalidates the plan, configuration, evidence checksum and (for fit) the
### prebuilt constraint cache, then delegates to dmg_run_case(). Exits with
### status 1 if a fit leaves the PC/GLIP pair incomplete.

# ---- Helpers -----------------------------------------------------------------

# Validate the selected plan row against the agreed schedule/profiles and its
# inputs, then run dmg_run_case() in the requested mode for that case.
beijing_application_task <- function(plan_dir, run_dir, mode, selector,
                                     optimizer = dmg_optim) {
  if (length(mode) != 1L || !mode %in% c("prepare", "fit", "report")) {
    stop("Select prepare, fit or report")
  }
  plan <- read.csv(file.path(plan_dir, "plan.csv"), stringsAsFactors = FALSE)
  plan_manifest <- readRDS(file.path(plan_dir, "manifest.rds"))
  schedule <- beijing_daily_windows(
    seq(as.Date("2013-03-01"), as.Date("2017-02-28"), by = "day")
  )
  schedule$role <- beijing_window_role(schedule$calendar_years)
  # The plan's profiles (all three, or a subset) and processes.
  profiles <- beijing_profiles(plan_manifest$profiles$profile)
  V <- if (is.null(plan_manifest$V)) beijing_default_vars else plan_manifest$V
  if (!identical(plan_manifest$schedule, schedule) ||
      !identical(plan_manifest$profiles, profiles) ||
      nrow(plan) != nrow(schedule) * nrow(profiles) || anyDuplicated(plan$case_id) ||
      !plan_manifest$seconds %in% c(60, 300) || plan_manifest$threads < 1 ||
      plan_manifest$threads != as.integer(plan_manifest$threads)) {
    stop("Invalid application plan")
  }

  # The plan must be exactly the window x profile grid at the planned budget.
  expected <- do.call(rbind, lapply(seq_len(nrow(schedule)), function(i) {
    cbind(schedule[rep(i, nrow(profiles)), ], profiles)
  }))
  expected$case_id <- paste(
    expected$window_id, expected$profile,
    paste0("s", plan_manifest$seconds, "_t", plan_manifest$threads),
    sep = "_"
  )
  plan$start_date <- as.Date(plan$start_date)
  plan$end_date <- as.Date(plan$end_date)
  if (!setequal(plan$case_id, expected$case_id) ||
      !isTRUE(all.equal(
        plan[names(expected)],
        expected[match(plan$case_id, expected$case_id), ],
        check.attributes = FALSE
      )) ||
      any(plan$seconds != plan_manifest$seconds) ||
      any(plan$threads != plan_manifest$threads)) {
    stop("Application grid/profile differs")
  }

  # Select the case by numeric row or by case ID.
  if (length(selector) != 1L || is.na(selector)) stop("Select exactly one case ID/row")
  index <- if (grepl("^[0-9]+$", selector)) {
    as.integer(selector)
  } else {
    match(selector, plan$case_id)
  }
  if (is.na(index) || index < 1L || index > nrow(plan)) {
    stop("Unknown application case ID/row")
  }
  p <- plan[index, ]
  config <- readRDS(p$config_path)
  wanted <- list(
    V = V,
    alpha = p$alpha,
    adjustment = "none",
    objective = p$objective,
    max_size = 2L,
    solver_args = list(
      TimeLimit = plan_manifest$seconds,
      Threads = as.integer(plan_manifest$threads),
      Seed = 1L, MIPGap = 0, MIPGapAbs = 0
    ),
    cache_dir = file.path(plan_dir, "constraint-cache")
  )
  if (!identical(config, wanted)) stop("Application configuration changed")
  if (!p$input_path %in% names(plan_manifest$input_md5) ||
      !identical(
        unname(tools::md5sum(p$input_path)),
        unname(plan_manifest$input_md5[p$input_path])
      )) {
    stop("Application evidence checksum changed")
  }
  input <- readRDS(p$input_path)
  w <- schedule[match(p$window_id, schedule$window_id), ]
  if (!identical(input$V, config$V) ||
      !isTRUE(all.equal(input$window, w, check.attributes = FALSE))) {
    stop("Application evidence window differs")
  }
  dmg_test_decisions(input$tests, config$V, p$alpha, "none", 2L)

  # A shared cache is immutable while workers fit. Preparation and reporting do
  # not need it; model construction must finish before fitting tasks start.
  if (mode == "fit") {
    cache <- config$cache_dir
    cache_manifest_path <- file.path(cache, "cache-manifest.rds")
    if (!file.exists(cache_manifest_path) ||
        dir.exists(file.path(cache, ".building"))) {
      stop("Prebuild application cache before fitting")
    }
    cache_manifest <- readRDS(cache_manifest_path)
    identity <- list(
      optimizer_md5 = tools::md5sum("R/dmg_optim.R"),
      R_version = as.character(getRversion()),
      Matrix_version = as.character(packageVersion("Matrix"))
    )
    files <- file.path(cache, paste0(
      c("lhs", "rhs", "dmin", "bmin", "lmin"), "dim4max2",
      c(".mtx", rep(".rds", 4))
    ))
    if (!identical(cache_manifest$identity, identity) ||
        !all(files %in% names(cache_manifest$files)) ||
        !identical(tools::md5sum(files), cache_manifest$files[files])) {
      stop("Application cache incomplete or changed")
    }
  }
  dmg_run_case(
    p$input_path, p$config_path, file.path(run_dir, "cases", p$case_id),
    mode, optimizer
  )
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  # 1 plan_dir  output of beijing-final-plan.R
  # 2 run_dir   root for per-case fit outputs (cases/<case_id>/)
  # 3 mode      prepare, fit or report
  # 4 selector  case ID or 1-based row of plan.csv
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 4L) stop("Expected plan directory, run directory, mode, case ID/row")
  devtools::load_all()
  for (f in c(
    "beijing-daily-windows.R", "dmg-evaluation.R", "dmg-test-decisions.R",
    "dmg-paired-learning.R", "dmg-fit-case.R"
  )) {
    source(file.path("inst/code", f))
  }
  result <- beijing_application_task(args[1L], args[2L], args[3L], args[4L])
  if (!is.null(result$fit) && !result$fit$paired_complete) quit(status = 1L)
}
