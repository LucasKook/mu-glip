### Checkpoint one explicitly configured paired PC/GLIP fit.
### Usage:
###   Rscript inst/code/dmg-fit-case.R <input.rds> <config.rds> <out_dir> \
###     <prepare|fit|report>
### Input RDS: list(tests = <raw complete query bank>,
###                 graph = <optional simulation truth>).
### Config RDS: V, alpha, adjustment, objective, solver_args, cache_dir (all
### required); optional max_size selects restricted conditioning (default
### length(V) - 2). There are no grid or application defaults.
### Modes: prepare saves the PC checkpoint; fit also solves GLIP once (saved
### fits, including failures, are never re-solved); report never fits.
### The truth is used only for post-fit evaluation, never as a solver start.

# ---- Helpers -----------------------------------------------------------------

# Save an RDS atomically via a temporary file and rename.
dmg_save_case_rds <- function(object, path) {
  saveRDS(object, paste0(path, ".tmp"))
  if (!file.rename(paste0(path, ".tmp"), path)) {
    stop("Could not save checkpoint: ", path)
  }
}

# Scoring target for a reference graph: its separation bank and, for full
# learning, its largest full oracle representative (SHD target). Restricted
# banks keep only the separation bank; NULL reference gives an empty target.
dmg_reference_target <- function(reference, V, max_size) {
  full_learning <- max_size == length(V) - 2L
  truth <- truth_bank <- NULL
  if (!is.null(reference)) {
    reference <- dmg_metric_graph(reference, V)
    truth_bank <- dmg_pair_bank(reference, max_size)
    if (full_learning) {
      truth <- dmg_pair_plain(
        dmg_oracle_learn(truth_bank, V, alpha = .5, potential_step = TRUE)
      )
      maximal_bank <- dmg_pair_bank(truth, max_size)
      if (dmg_separation_distance(maximal_bank, truth_bank)$count != 0L) {
        stop("Reference maximalization changed separation model")
      }
    }
  }
  list(truth = truth, truth_bank = truth_bank, full_learning = full_learning)
}

# SHD (full learning only) and SEP of graph G against a reference target; NA
# when the reference is unknown. `bank` is G's own separation bank.
dmg_target_scores <- function(G, target, max_size,
                              bank = dmg_pair_bank(G, max_size)) {
  shd <- sep <- NA_real_
  if (!is.null(target$truth_bank)) {
    # The target-including restricted bank can lack a greatest weak
    # representative, so SHD is only defined for full learning.
    if (target$full_learning) shd <- dmg_shd_components(G, target$truth)$total
    sep <- dmg_separation_distance(bank, target$truth_bank)$fraction
  }
  list(shd = shd, sep = sep)
}

# One summary row per method (PC, GLIP): reconciled loss, SHD/SEP to the
# optional reference, and solver status/bounds/gaps/failure for GLIP.
dmg_case_summary <- function(fit, reference = NULL) {
  V <- fit$prepared$V
  alpha <- fit$prepared$decision_config$alpha
  max_size <- fit$prepared$decision_config$max_size
  if (is.null(max_size)) max_size <- length(V) - 2L
  target <- dmg_reference_target(reference, V, max_size)
  full_learning <- target$full_learning
  truth_bank <- target$truth_bank
  if (!identical(isTRUE(fit$paired_complete), !is.null(fit$glip))) {
    stop("Inconsistent paired coverage")
  }

  graphs <- list(PC = fit$prepared$pc, GLIP = fit$glip)
  rows <- lapply(names(graphs), function(method) {
    G <- graphs[[method]]
    available <- !is.null(G)
    loss <- shd <- sep <- NA_real_
    if (available) {
      bank <- dmg_pair_bank(G, max_size)
      loss <- dmg_pair_loss(bank, fit$prepared$decisions, alpha, fit$objective)
      recorded <- if (method == "PC") {
        if (is.null(fit$pc_loss)) fit$prepared$pc_loss else fit$pc_loss
      } else {
        fit$glip_loss
      }
      if (abs(loss - recorded) > 1e-5) {
        stop("Saved graph loss differs from checkpoint")
      }
      if (method == "GLIP" && abs(loss - fit$solver$objval) > 1e-5) {
        stop("Saved objective differs")
      }
      scores <- dmg_target_scores(G, target, max_size, bank)
      shd <- scores$shd
      sep <- scores$sep
    }

    # Solver fields are reported for GLIP only.
    get <- function(k, default = NA_real_) {
      z <- fit$solver[[k]]
      if (method == "GLIP" && length(z) == 1L) z else default
    }
    has_failure <- method == "GLIP" && !is.null(fit$failure)
    data.frame(
      method = method,
      available = available,
      paired_complete = fit$paired_complete,
      reference_known = !is.null(truth_bank),
      n_queries = nrow(fit$prepared$decisions),
      max_size = max_size,
      learning_scope = if (full_learning) "full" else "weak",
      shd_target = if (full_learning) {
        "largest_full_oracle"
      } else {
        "not_defined_for_restricted_bank"
      },
      alpha = alpha,
      adjustment = fit$prepared$decision_config$adjustment,
      objective = fit$objective,
      loss = loss,
      shd = shd,
      sep = sep,
      separation_exact_recovery = if (is.na(sep)) NA else sep == 0,
      structural_exact_recovery = if (is.na(shd)) NA else shd == 0,
      status = if (method == "PC") "COMPLETED" else get("status", "ERROR"),
      objval = get("objval"),
      objbound = get("objbound"),
      absolute_gap = get("absolute_gap"),
      mipgap = get("mipgap"),
      runtime = get("runtime"),
      certified_unit_optimal = get("certified_unit_optimal", NA),
      certified_objective_optimal = get("certified_objective_optimal", NA),
      failure_stage = if (has_failure) fit$failure$stage else NA_character_,
      failure_message = if (has_failure) fit$failure$message else NA_character_
    )
  })
  do.call(rbind, rows)
}

# ---- Case driver -------------------------------------------------------------

# Validate inputs and configuration, guard the output directory by manifest and
# writer lock, then prepare/fit/report one case from its checkpoints.
dmg_run_case <- function(input_path, config_path, output_dir, mode,
                         optimizer = dmg_optim) {
  if (length(mode) != 1L || !mode %in% c("prepare", "fit", "report")) {
    stop("Select prepare, fit or report")
  }
  input <- readRDS(input_path)
  config <- readRDS(config_path)
  required <- c("V", "alpha", "adjustment", "objective", "solver_args",
                "cache_dir")
  if (!is.list(config) || anyDuplicated(names(config)) ||
      !all(required %in% names(config)) ||
      any(!names(config) %in% c(required, "max_size"))) {
    stop(
      "Supply V, alpha, adjustment, objective, solver_args, cache_dir ",
      "and optional max_size"
    )
  }
  max_size <- if (is.null(config$max_size)) {
    length(config$V) - 2L
  } else {
    config$max_size
  }
  if (!is.list(input) || is.null(input$tests)) {
    stop("Input must contain raw tests")
  }
  dmg_pair_weights(input$tests, config$objective)
  if (!is.list(config$solver_args) ||
      !all(c("TimeLimit", "Threads", "Seed") %in% names(config$solver_args))) {
    stop("Explicit TimeLimit, Threads and Seed required")
  }
  if (any(c("LogFile", "OutputFlag", "LogToConsole") %in%
          names(config$solver_args))) {
    stop("Driver owns file/console logging settings")
  }
  # Validate raw evidence and the decision rule before creating any output.
  dmg_test_decisions(
    input$tests, config$V, config$alpha, config$adjustment, max_size
  )

  # Manifest guard: changed configuration, inputs or sources need a new root.
  sources <- c(
    file.path("inst/code", c(
      "dmg-fit-case.R", "dmg-paired-learning.R",
      "dmg-test-decisions.R", "dmg-evaluation.R"
    )),
    list.files("R", pattern = "[.]R$", full.names = TRUE)
  )
  manifest <- list(
    version = 1L,
    config = config,
    input_md5 = tools::md5sum(input_path),
    source_md5 = tools::md5sum(sources),
    package_versions = vapply(
      c("muglip", "comets", "glip", "gurobi"),
      function(p) as.character(utils::packageVersion(p)), ""
    ),
    R_version = as.character(getRversion())
  )
  mf <- file.path(output_dir, "manifest.rds")
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Case configuration/source mismatch")
  }
  if (dir.exists(output_dir) &&
      length(list.files(output_dir, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty case directory without manifest")
  }
  if (mode == "report" && !file.exists(file.path(output_dir, "fit.rds"))) {
    stop("No fit checkpoint; report mode never fits")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Atomic directory creation avoids concurrent writers. Never infer a live job
  # from an orphaned lock: inspect owner/process evidence before manual recovery.
  lock <- file.path(output_dir, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Case output locked; inspect .running/owner.rds")
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(
    list(pid = Sys.getpid(), started = as.character(Sys.time()), mode = mode),
    file.path(lock, "owner.rds")
  )
  if (!file.exists(mf)) dmg_save_case_rds(manifest, mf)

  # PC checkpoint: reuse only if it was built from identical decisions.
  prepared_path <- file.path(output_dir, "pc-prepared.rds")
  fit_path <- file.path(output_dir, "fit.rds")
  if (mode == "report" && !file.exists(prepared_path)) {
    stop("Missing PC checkpoint")
  }
  if (file.exists(prepared_path)) {
    prepared <- readRDS(prepared_path)
    expected <- dmg_test_decisions(
      input$tests, config$V, config$alpha, config$adjustment, max_size
    )
    if (!identical(prepared$decisions, expected)) {
      stop("PC checkpoint evidence differs")
    }
  } else {
    prepared <- dmg_prepare_pair(
      input$tests, config$V, config$alpha, config$adjustment, max_size
    )
    dmg_save_case_rds(prepared, prepared_path)
  }
  if (mode == "prepare") {
    return(invisible(list(prepared = TRUE, solved = file.exists(fit_path))))
  }

  # Fit checkpoint: saved fits (successful or failed) are never re-solved.
  if (file.exists(fit_path)) {
    fit <- readRDS(fit_path)
    if (!identical(fit$prepared, prepared)) {
      stop("Fit and PC checkpoints differ")
    }
  } else {
    solver_args <- c(config$solver_args, list(
      OutputFlag = 1L,
      LogToConsole = 0L,
      LogFile = file.path(output_dir, "gurobi.log")
    ))
    fit <- dmg_solve_pair(
      prepared, solver_args, config$cache_dir, config$objective, optimizer
    )
    dmg_save_case_rds(fit, fit_path)
  }

  # Truth is used only for post-fit evaluation, never as solver input/start.
  summary <- dmg_case_summary(fit, reference = input$graph)
  write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)
  capture.output(
    sessionInfo(),
    file = file.path(output_dir, "session-info.txt")
  )
  print(summary, row.names = FALSE)
  invisible(list(fit = fit, summary = summary))
}

# ---- CLI ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  devtools::load_all()
  source("inst/code/dmg-evaluation.R")
  source("inst/code/dmg-test-decisions.R")
  source("inst/code/dmg-paired-learning.R")

  ### CLI-ARGS
  # input.rds, config.rds, out_dir, mode (prepare|fit|report)
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 4L) {
    stop("Expected input.rds config.rds out_dir prepare|fit|report")
  }

  result <- do.call(dmg_run_case, as.list(args))
  # Nonzero exit when a fit was attempted but the pair is incomplete.
  if (!is.null(result$fit) && !result$fit$paired_complete) quit(status = 1L)
}
