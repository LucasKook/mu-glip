### Enumerate all planned matched 60s/300s budget pairs for one experiment.
### No data generation, fitting or job submission.
###
### Usage:
###   Rscript inst/code/dmg-budget-pair-plan.R <experiment> <design_dir> \
###     <root60> <root300> <threads> <out_dir>
### experiment is simulation, oracle or beijing. Simulation/oracle roots are
### fit roots (oracle: work_root/fits). Beijing roots are run roots, and
### design_dir is the 60s application plan.

# ---- Helpers -----------------------------------------------------------------

# Check the design against the agreed grid and write pairs.csv (one row per
# scientific case, with the 60s and 300s task IDs and fit paths) plus
# manifest.rds to output_dir. Returns the pairs invisibly.
dmg_budget_pair_plan <- function(experiment, design_dir, root60, root300,
                                 threads, output_dir) {
  if (length(experiment) != 1L ||
      !experiment %in% c("simulation", "oracle", "beijing")) {
    stop("Unknown experiment")
  }
  if (length(threads) != 1L || !is.finite(threads) || threads < 1 ||
      threads != as.integer(threads)) {
    stop("Explicit positive integer threads required")
  }

  if (experiment == "beijing") {
    path <- file.path(design_dir, "plan.csv")
    design <- read.csv(path, stringsAsFactors = FALSE)
    mfpath <- file.path(design_dir, "manifest.rds")
    pm <- readRDS(mfpath)

    # Rebuild the agreed 62 windows x 3 profiles at 60s.
    schedule <- beijing_daily_windows(
      seq(as.Date("2013-03-01"), as.Date("2017-02-28"), by = "day")
    )
    schedule$role <- beijing_window_role(schedule$calendar_years)
    # The plan's profiles: all three, or a subset (variable-subset analysis).
    profiles <- beijing_profiles(pm$profiles$profile)
    expected <- do.call(rbind, lapply(seq_len(nrow(schedule)), function(i) {
      cbind(schedule[rep(i, nrow(profiles)), ], profiles)
    }))
    expected$case_id <- paste(expected$window_id, expected$profile,
                              paste0("s60_t", threads), sep = "_")
    design$start_date <- as.Date(design$start_date)
    design$end_date <- as.Date(design$end_date)

    baseline_matches <- identical(pm$schedule, schedule) &&
      identical(pm$profiles, profiles) && pm$seconds == 60 &&
      pm$threads == threads && !any(design$seconds != 60) &&
      !any(design$threads != threads)
    if (!baseline_matches || nrow(design) != nrow(expected) ||
        anyDuplicated(design$case_id) ||
        !setequal(design$case_id, expected$case_id) ||
        !isTRUE(all.equal(
          design[names(expected)],
          expected[match(design$case_id, expected$case_id), ],
          check.attributes = FALSE
        ))) {
      stop("Beijing baseline plan differs from agreed grid/resources")
    }

    task60 <- design$case_id
    task300 <- paste(design$window_id, design$profile,
                     paste0("s300_t", threads), sep = "_")
    # Stable scientific identity is independent of resource profile.
    design$case_id <- paste(design$window_id, design$profile, sep = "_")
    design$input_path <- NULL
    design$config_path <- NULL
    design$seconds <- NULL
    design$threads <- NULL
    pairs <- design
    pairs$task_60 <- task60
    pairs$task_300 <- task300
    pairs$fit_60 <- file.path(root60, "cases", task60, "fit.rds")
    pairs$fit_300 <- file.path(root300, "cases", task300, "fit.rds")
    dependencies <- c(path, mfpath)
  } else {
    path <- file.path(design_dir, "fits.csv")
    design <- read.csv(path, stringsAsFactors = FALSE)
    factory <- if (experiment == "simulation") {
      dmg_simulation_design
    } else {
      dmg_oracle_design
    }
    # A VAR(2) simulation design carries its DGP in a dgp column.
    expected <- if ("dgp" %in% names(design)) {
      factory(sort(unique(design$graph_id)), dgp = unique(design$dgp),
              bid = if ("panel_bid" %in% names(design)) unique(design$panel_bid),
              radius = if ("panel_radius" %in% names(design)) unique(design$panel_radius),
              scope = if ("panel_scope" %in% names(design)) unique(design$panel_scope),
              profile = if ("panel_profile" %in% names(design)) unique(design$panel_profile))
    } else {
      factory(sort(unique(design$graph_id)))
    }
    if (nrow(design) != nrow(expected) || anyDuplicated(design$case_id) ||
        !setequal(design$case_id, expected$case_id) ||
        !isTRUE(all.equal(
          design,
          expected[match(design$case_id, expected$case_id), ],
          check.attributes = FALSE
        ))) {
      stop("Simulation/oracle design differs from agreed grid")
    }
    pairs <- design
    pairs$task_300 <- pairs$case_id
    pairs$task_60 <- pairs$case_id
    pairs$fit_60 <- file.path(root60, pairs$case_id, paste0("s60_t", threads),
                              "result", "fit.rds")
    pairs$fit_300 <- file.path(root300, pairs$case_id,
                               paste0("s300_t", threads), "result", "fit.rds")
    dependencies <- path
  }
  pairs$experiment <- experiment
  pairs$threads <- as.integer(threads)

  ### Output
  sources <- c(
    "inst/code/dmg-budget-pair-plan.R", "inst/code/dmg-simulation-design.R",
    "inst/code/dmg-oracle-design.R", "inst/code/beijing-daily-windows.R"
  )
  manifest <- list(
    stage = "Budget pair enumeration only; no experiments launched",
    experiment = experiment,
    root60 = root60,
    root300 = root300,
    threads = as.integer(threads),
    input_md5 = tools::md5sum(dependencies),
    source_md5 = tools::md5sum(sources)
  )
  mf <- file.path(output_dir, "manifest.rds")
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Budget pair plan manifest differs")
  }
  if (dir.exists(output_dir) &&
      length(list.files(output_dir, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty budget pair directory without manifest")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(output_dir, ".planning")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Budget pair plan locked")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(manifest, mf)
  write.csv(pairs, file.path(output_dir, "pairs.csv"), row.names = FALSE)
  invisible(pairs)
}

# ---- Main --------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 6L) {
    stop("Expected experiment, design dir, root60, root300, threads, output dir")
  }
  experiment <- args[1L] # simulation, oracle or beijing
  design_dir <- args[2L] # design directory (Beijing: 60s application plan)
  root60 <- args[3L] # 60s fit/run root
  root300 <- args[4L] # 300s fit/run root
  threads <- as.numeric(args[5L]) # Gurobi threads per fit
  output_dir <- args[6L] # new or matching pair-plan directory

  for (f in c("dmg-simulation-design.R", "dmg-oracle-design.R",
              "beijing-daily-windows.R")) {
    source(file.path("inst/code", f))
  }
  p <- dmg_budget_pair_plan(experiment, design_dir, root60, root300, threads,
                            output_dir)
  cat(nrow(p), "budget pairs prepared; no experiments launched\n")
}
