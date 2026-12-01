### Collect the fits selected by the adaptive 60s/300s budget policy and
### summarise them per experiment (simulation, oracle or Beijing).
### Read-only: no fitting. Baseline and per-cap analyses remain separate; the
### selected results are one policy, not independent cap replications.
###
### Usage:
###   Rscript inst/code/dmg-selected-results.R <pairs_dir> <output_dir>
### pairs_dir is the output of dmg-budget-pair-plan.R. Exits with status 1
### unless every case has a final selected fit.

# ---- Helpers -----------------------------------------------------------------

# Check the pair plan against the agreed grid, apply the budget policy, audit
# every checkpoint and write coverage/method rows plus experiment summaries to
# output_dir. Returns coverage, methods and summaries invisibly.
dmg_selected_results <- function(pairs_dir, output_dir) {
  pp <- file.path(pairs_dir, "pairs.csv")
  pairs <- read.csv(pp, stringsAsFactors = FALSE)
  pm <- readRDS(file.path(pairs_dir, "manifest.rds"))
  experiment <- pm$experiment
  if (!experiment %in% c("simulation", "oracle", "beijing") ||
      any(pairs$experiment != experiment) || any(pairs$threads != pm$threads) ||
      anyDuplicated(pairs$case_id)) {
    stop("Invalid experiment pair plan")
  }

  # The plan must cover the agreed grid exactly, with the expected fit paths.
  if (experiment != "beijing") {
    factory <- if (experiment == "oracle") {
      dmg_oracle_design
    } else {
      dmg_simulation_design
    }
    expected <- if ("dgp" %in% names(pairs)) {
      factory(sort(unique(pairs$graph_id)), dgp = unique(pairs$dgp),
              bid = if ("panel_bid" %in% names(pairs)) unique(pairs$panel_bid),
              radius = if ("panel_radius" %in% names(pairs)) unique(pairs$panel_radius),
              scope = if ("panel_scope" %in% names(pairs)) unique(pairs$panel_scope),
              profile = if ("panel_profile" %in% names(pairs)) unique(pairs$panel_profile))
    } else {
      factory(sort(unique(pairs$graph_id)))
    }
    if (nrow(pairs) != nrow(expected) ||
        !setequal(pairs$case_id, expected$case_id)) {
      stop("Incomplete or changed scientific grid")
    }
    grid_matches <- isTRUE(all.equal(
      pairs[names(expected)],
      expected[match(pairs$case_id, expected$case_id), ],
      check.attributes = FALSE
    ))
    if (!grid_matches) stop("Incomplete or changed scientific grid")
    for (cap in c(60, 300)) {
      path <- file.path(pm[[paste0("root", cap)]], pairs$case_id,
                        paste0("s", cap, "_t", pm$threads), "result", "fit.rds")
      if (!identical(pairs[[paste0("fit_", cap)]], path)) {
        stop("Changed budget checkpoint paths")
      }
    }
  } else {
    schedule <- beijing_daily_windows(
      seq(as.Date("2013-03-01"), as.Date("2017-02-28"), by = "day")
    )
    schedule$role <- beijing_window_role(schedule$calendar_years)
    # The pairs' profiles: all three, or a subset (variable-subset analysis).
    profiles <- beijing_profiles(intersect(c("primary", "threshold", "weight"),
                                           unique(pairs$profile)))
    expected <- do.call(rbind, lapply(1:62, function(i) {
      cbind(schedule[rep(i, nrow(profiles)), ], profiles)
    }))
    expected$case_id <- paste(expected$window_id, expected$profile, sep = "_")
    pairs$start_date <- as.Date(pairs$start_date)
    pairs$end_date <- as.Date(pairs$end_date)
    if (nrow(pairs) != nrow(expected) || !setequal(pairs$case_id, expected$case_id)) {
      stop("Changed Beijing scientific grid")
    }
    grid_matches <- isTRUE(all.equal(
      pairs[names(expected)],
      expected[match(pairs$case_id, expected$case_id), ],
      check.attributes = FALSE
    ))
    if (!grid_matches) stop("Changed Beijing scientific grid")
    for (cap in c(60, 300)) {
      task <- paste(pairs$window_id, pairs$profile,
                    paste0("s", cap, "_t", pm$threads), sep = "_")
      fit_path <- file.path(pm[[paste0("root", cap)]], "cases", task, "fit.rds")
      if (!identical(pairs[[paste0("task_", cap)]], task) ||
          !identical(pairs[[paste0("fit_", cap)]], fit_path)) {
        stop("Changed Beijing budget paths")
      }
    }
  }

  ### Output
  sources <- file.path("inst/code", c(
    "dmg-selected-results.R", "dmg-budget-policy.R", "dmg-server-analysis.R",
    "dmg-fit-case.R", "dmg-evaluation.R", "dmg-paired-learning.R",
    "dmg-test-decisions.R", "dmg-oracle-analysis.R", "dmg-oracle-data.R",
    "dmg-corrupted-pval.R", "dmg-simulation-design.R", "dmg-oracle-design.R",
    "beijing-daily-windows.R", "beijing-stability-analysis.R"
  ))
  manifest <- list(
    stage = "Adaptive60/300 policy analysis; not independent cap replications",
    input_md5 = tools::md5sum(c(pp, file.path(pairs_dir, "manifest.rds"))),
    source_md5 = tools::md5sum(
      c(sources, list.files("R", pattern = "[.]R$", full.names = TRUE))
    )
  )
  mf <- file.path(output_dir, "manifest.rds")
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Selected analysis manifest differs")
  }
  if (dir.exists(output_dir) &&
      length(list.files(output_dir, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty selected analysis without manifest")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(output_dir, ".collecting")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Selected analysis locked")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(manifest, mf)

  # No stale successful final analysis may survive an audit error.
  outputs <- c(
    "coverage.csv", "methods.csv", "paired-summary.csv", "edge_presence.csv",
    "edge_persistence.csv", "chronological_changes.csv",
    "method_disagreement.csv", "graphs.rds", "provenance.rds"
  )
  unlink(file.path(output_dir, outputs))

  decisions <- dmg_budget_policy(pp, file.path(output_dir, "policy"))
  coverage <- decisions
  coverage$selected_fit <- NA_character_
  coverage$runtime_300 <- NA_real_
  coverage$runtime_60 <- NA_real_
  coverage$lock_present_300 <- FALSE
  coverage$lock_present_60 <- FALSE

  rows <- list()
  graphs <- list()
  signatures <- character()

  # Check that an audited checkpoint matches its planned case, and record the
  # signature of its fitting sources/environment in `signatures`.
  validate <- function(z) {
    if (z$state == "MISSING") return(invisible(NULL))
    config <- z$manifest$config
    input <- readRDS(names(z$manifest$input_md5))
    if (config$alpha != p$alpha || config$objective != p$objective ||
        config$adjustment != "none" ||
        config$solver_args$Threads != p$threads ||
        config$solver_args$Seed != 1L) {
      stop("Checkpoint differs from planned profile/resources")
    }
    if (experiment == "beijing") {
      # The fit's processes must be those of its evidence (default four, or a
      # subset of the variable-subset analysis).
      if (!identical(config$V, input$V) || length(config$V) != 4L ||
          !all(config$V %in% beijing_candidate_vars) || config$max_size != 2L) {
        stop("Beijing checkpoint window differs")
      }
      window_matches <- isTRUE(all.equal(
        input$window, p[names(input$window)], check.attributes = FALSE
      ))
      if (!window_matches) stop("Beijing checkpoint window differs")
    } else {
      if (input$data_id != p$data_id || is.null(input$graph) ||
          config$max_size != p$max_size || length(config$V) != p$d) {
        stop("Checkpoint data/graph identity differs")
      }
      # Input/config live in the job directory; result/manifest points there.
      job <- readRDS(file.path(dirname(names(z$manifest$input_md5)),
                               "job-manifest.rds"))
      design_matches <- isTRUE(all.equal(
        job$design_row, p[names(job$design_row)], check.attributes = FALSE
      ))
      if (!design_matches || !identical(job$config, config) ||
          !identical(input$data_md5, job$data_md5)) {
        stop("Job/scientific identity differs")
      }
      if (experiment == "oracle") dmg_oracle_input_audit(input, p)
    }
    environment_fields <- c("source_md5", "package_versions", "R_version")
    signatures <<- c(signatures,
                     dmg_analysis_hash(z$manifest[environment_fields]))
    invisible(NULL)
  }

  for (i in seq_len(nrow(pairs))) {
    p <- pairs[i, ]
    a <- dmg_budget_audit(p$fit_60, 60)
    b <- dmg_budget_audit(p$fit_300, 300)
    for (cap in c(60, 300)) {
      z <- if (cap == 60) a else b
      if (!is.null(z$metrics)) {
        coverage[[paste0("runtime_", cap)]][i] <-
          z$metrics$runtime[z$metrics$method == "GLIP"]
      }
      run_dir <- dirname(p[[paste0("fit_", cap)]])
      coverage[[paste0("lock_present_", cap)]][i] <-
        dir.exists(file.path(run_dir, ".running"))
    }
    validate(a)
    validate(b)

    chosen <- if (decisions$final_available[i]) {
      if (decisions$selected_seconds[i] == 60) a else b
    } else {
      NULL
    }
    # PC is invariant across matching caps and remains usable when GLIP
    # escalation is pending or has failed. A pending 60s incumbent is not a
    # final GLIP result.
    source <- if (!is.null(chosen)) {
      chosen
    } else if (a$state != "MISSING") {
      a
    } else {
      NULL
    }
    if (is.null(source)) next
    input <- readRDS(names(source$manifest$input_md5))
    reference <- if (experiment == "beijing") NULL else input$graph
    metrics <- dmg_case_summary(source$fit, reference)

    # Row 2 is GLIP: blank it when no final GLIP fit is selected.
    if (is.null(chosen)) {
      metrics$available[2] <- FALSE
      metrics$paired_complete <- FALSE
      numeric_fields <- c("loss", "shd", "sep", "objval", "objbound",
                          "absolute_gap", "mipgap", "runtime")
      metrics[2, numeric_fields] <- NA_real_
      logical_fields <- c(
        "separation_exact_recovery", "structural_exact_recovery",
        "certified_unit_optimal", "certified_objective_optimal"
      )
      metrics[2, logical_fields] <- NA
      metrics$status[2] <- decisions$action[i]
    } else {
      coverage$selected_fit[i] <- if (decisions$selected_seconds[i] == 60) {
        p$fit_60
      } else {
        p$fit_300
      }
      metrics$certified_objective_optimal[2] <- chosen$certified
      metrics$certified_unit_optimal[2] <-
        if (source$fit$objective == "unit_mismatch") chosen$certified else NA
      metrics$absolute_gap[2] <- chosen$gap
    }

    # Prefix plan columns that clash with metric columns.
    meta <- p[rep(1L, 2L), ]
    rownames(meta) <- NULL
    clashes <- names(meta) %in% names(metrics)
    names(meta)[clashes] <- paste0("plan_", names(meta)[clashes])
    rows[[length(rows) + 1L]] <- cbind(
      meta,
      budget_profile = "adaptive_60_300",
      selected_seconds = decisions$selected_seconds[i],
      metrics
    )
    graphs[[p$case_id]] <- list(
      PC = source$fit$prepared$pc,
      GLIP = if (is.null(chosen)) NULL else chosen$fit$glip
    )
  }

  methods <- if (length(rows)) {
    do.call(rbind, rows)
  } else {
    data.frame(
      case_id = character(), method = character(), available = logical(),
      shd = numeric(), sep = numeric(),
      separation_exact_recovery = logical(),
      structural_exact_recovery = logical()
    )
  }
  write.csv(coverage, file.path(output_dir, "coverage.csv"), row.names = FALSE)
  write.csv(methods, file.path(output_dir, "methods.csv"), row.names = FALSE)
  # Selected PC/GLIP graphs by case, for comparisons with further methods.
  saveRDS(graphs, file.path(output_dir, "graphs.rds"))
  if (length(unique(signatures)) > 1L) {
    stop("Mixed fitting sources/environments; no selected summaries produced")
  }

  if (experiment == "beijing") {
    plan <- pairs
    plan$seconds <- "adaptive_60_300"
    summaries <- beijing_stability_summary(plan, graphs)
    for (name in c("edge_presence", "edge_persistence",
                   "chronological_changes", "method_disagreement")) {
      write.csv(summaries[[name]],
                file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
    }
  } else {
    # Paired summaries per design cell, with selected-budget counts.
    fields <- c(
      "scope", "d", "M2prob",
      if (experiment == "simulation") "n" else c("regime", "rate"),
      "profile", "alpha", "objective", "max_size"
    )
    groups <- split(seq_len(nrow(pairs)),
                    interaction(pairs[fields], drop = TRUE))
    summaries <- do.call(rbind, lapply(groups, function(index) {
      cell_pairs <- pairs[index, ]
      cell_methods <- methods[methods$case_id %in% cell_pairs$case_id, ,
                              drop = FALSE]
      cell <- dmg_paired_cell(cell_pairs, cell_methods)
      meta <- cell_pairs[rep(1L, nrow(cell)), fields, drop = FALSE]
      rownames(meta) <- NULL
      cell_decisions <- decisions[index, ]
      cbind(
        meta,
        budget_profile = "adaptive_60_300",
        selected_60 = sum(cell_decisions$selected_seconds == 60, na.rm = TRUE),
        selected_300 = sum(cell_decisions$selected_seconds == 300, na.rm = TRUE),
        unresolved = sum(!cell_decisions$final_available),
        cell
      )
    }))
    rownames(summaries) <- NULL
    write.csv(summaries, file.path(output_dir, "paired-summary.csv"),
              row.names = FALSE)
  }

  files <- file.path(output_dir, outputs)
  files <- files[file.exists(files)]
  saveRDS(
    list(
      analyzer = manifest,
      fit_sources = unique(signatures),
      outputs_md5 = tools::md5sum(files)
    ),
    file.path(output_dir, "provenance.rds")
  )
  cat(sum(decisions$final_available), "/", nrow(pairs),
      "policy-selected paired results; no fitting performed\n")
  invisible(list(coverage = coverage, methods = methods, summaries = summaries))
}

# ---- Main --------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Expected pairs directory and output directory")
  pairs_dir <- args[1L] # output of dmg-budget-pair-plan.R
  output_dir <- args[2L] # selected-results directory

  devtools::load_all()
  for (f in c("dmg-corrupted-pval.R", "dmg-evaluation.R",
              "dmg-test-decisions.R", "dmg-paired-learning.R",
              "dmg-fit-case.R", "dmg-budget-policy.R",
              "dmg-server-analysis.R", "dmg-simulation-design.R",
              "dmg-oracle-design.R", "dmg-oracle-data.R",
              "dmg-oracle-analysis.R", "beijing-daily-windows.R",
              "beijing-stability-analysis.R")) {
    source(file.path("inst/code", f))
  }
  z <- dmg_selected_results(pairs_dir, output_dir)
  if (any(!z$coverage$final_available)) quit(status = 1L)
}
