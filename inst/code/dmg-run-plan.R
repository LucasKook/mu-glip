### Sequential execution of an explicit case plan through dmg-fit-case.R.
### Usage:
###   Rscript inst/code/dmg-run-plan.R <plan.csv> <out_dir> <prepare|fit|report>
### The plan CSV requires columns case_id, input_path, config_path; any extra
### metadata columns are retained (prefixed plan_ in metrics.csv). There are no
### grid or scientific defaults. Every planned case stays in coverage.csv,
### including untouched, failed and invalid cases; missing fits are never
### zero-filled. fit/report exit nonzero unless all planned pairs are complete.

# ---- Helpers -----------------------------------------------------------------

# Validate plan columns, case IDs and input paths; return rows sorted by ID.
dmg_validate_plan <- function(plan) {
  required <- c("case_id", "input_path", "config_path")
  if (!is.data.frame(plan) || !nrow(plan) || anyDuplicated(names(plan)) ||
      !all(required %in% names(plan)) || anyNA(plan[required])) {
    stop("Invalid case plan columns")
  }
  if (any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", plan$case_id)) ||
      anyDuplicated(plan$case_id)) {
    stop("Case IDs must be unique safe directory names")
  }
  reserved <- c("run_status", "run_message", "pc_saved", "fit_saved",
                "paired_complete")
  if (any(reserved %in% names(plan))) {
    stop("Plan uses reserved coverage columns")
  }
  paths <- c(plan$input_path, plan$config_path)
  if (any(!nzchar(paths)) || !all(file.exists(paths))) {
    stop("Every planned input/configuration must exist")
  }
  plan[order(plan$case_id), , drop = FALSE]
}

# ---- Plan driver -------------------------------------------------------------

# Run every planned case in stable case-ID order, writing coverage.csv and
# metrics.csv atomically after each case.
dmg_run_plan <- function(plan_path, output_dir, mode, optimizer = dmg_optim) {
  if (length(mode) != 1L || !mode %in% c("prepare", "fit", "report")) {
    stop("Select prepare, fit or report")
  }
  plan <- dmg_validate_plan(read.csv(
    plan_path,
    stringsAsFactors = FALSE, check.names = FALSE,
    colClasses = c(
      case_id = "character", input_path = "character",
      config_path = "character"
    )
  ))
  rownames(plan) <- NULL

  # Manifest guard: changed plan, inputs or sources need a new output root.
  source_paths <- c(
    file.path("inst/code", c(
      "dmg-run-plan.R", "dmg-fit-case.R", "dmg-paired-learning.R",
      "dmg-test-decisions.R", "dmg-evaluation.R"
    )),
    list.files("R", pattern = "[.]R$", full.names = TRUE)
  )
  manifest <- list(
    version = 1L,
    plan = plan,
    input_md5 = tools::md5sum(unique(c(plan$input_path, plan$config_path))),
    source_md5 = tools::md5sum(source_paths),
    R_version = as.character(getRversion()),
    package_versions = vapply(
      c("muglip", "comets", "glip", "gurobi"),
      function(p) as.character(utils::packageVersion(p)), ""
    )
  )
  mf <- file.path(output_dir, "manifest.rds")
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Plan configuration/source/input mismatch")
  }
  if (dir.exists(output_dir) &&
      length(list.files(output_dir, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty plan output without manifest")
  }
  if (mode == "report" && !file.exists(mf)) {
    stop("No existing plan; report mode never prepares or fits")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Plan-level writer lock; an orphaned lock is not evidence of a live job.
  lock <- file.path(output_dir, ".running-plan")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Plan output locked; inspect owner/process before recovery")
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(
    list(pid = Sys.getpid(), mode = mode, started = as.character(Sys.time())),
    file.path(lock, "owner.rds")
  )
  if (!file.exists(mf)) dmg_save_case_rds(manifest, mf)

  # Coverage starts with every planned case marked NOT_RUN.
  case_dirs <- file.path(output_dir, "cases", plan$case_id)
  coverage <- plan
  coverage$run_status <- "NOT_RUN"
  coverage$run_message <- NA_character_
  coverage$pc_saved <- file.exists(file.path(case_dirs, "pc-prepared.rds"))
  coverage$fit_saved <- file.exists(file.path(case_dirs, "fit.rds"))
  coverage$paired_complete <- NA
  metrics <- list()

  # Atomically rewrite coverage.csv and metrics.csv from the current state.
  write_state <- function() {
    write_atomic <- function(x, name) {
      path <- file.path(output_dir, name)
      write.csv(x, paste0(path, ".tmp"), row.names = FALSE)
      if (!file.rename(paste0(path, ".tmp"), path)) {
        stop("Could not save plan state")
      }
    }
    write_atomic(coverage, "coverage.csv")
    table <- if (length(metrics)) {
      do.call(rbind, metrics)
    } else {
      data.frame(case_id = character(), method = character())
    }
    write_atomic(table, "metrics.csv")
  }
  write_state()

  for (i in seq_len(nrow(plan))) {
    console <- character()
    attempt <- tryCatch(
      {
        console <- capture.output(
          value <- dmg_run_case(
            plan$input_path[i], plan$config_path[i],
            case_dirs[i], mode, optimizer
          )
        )
        list(value = value)
      },
      error = function(e) list(error = conditionMessage(e))
    )
    coverage$pc_saved[i] <- file.exists(
      file.path(case_dirs[i], "pc-prepared.rds")
    )
    coverage$fit_saved[i] <- file.exists(file.path(case_dirs[i], "fit.rds"))

    if (!is.null(attempt$error)) {
      coverage$run_status[i] <- "ERROR"
      coverage$run_message[i] <- attempt$error
      coverage$paired_complete[i] <- FALSE
    } else if (mode == "prepare") {
      coverage$run_status[i] <- "PREPARED"
    } else {
      value <- attempt$value
      coverage$paired_complete[i] <- value$fit$paired_complete
      coverage$run_status[i] <- if (value$fit$paired_complete) {
        "COMPLETE"
      } else {
        "INCOMPLETE"
      }
      if (!is.null(value$fit$failure)) {
        coverage$run_message[i] <- value$fit$failure$message
      }
      # Repeat plan metadata (prefixed plan_) for each method row.
      meta_cols <- setdiff(names(plan), c("case_id", "input_path", "config_path"))
      meta <- plan[i, meta_cols, drop = FALSE]
      names(meta) <- paste0("plan_", names(meta))
      n_methods <- nrow(value$summary)
      meta <- meta[rep.int(1L, n_methods), , drop = FALSE]
      rownames(meta) <- NULL
      metrics[[plan$case_id[i]]] <- cbind(
        data.frame(case_id = rep(plan$case_id[i], n_methods)),
        meta,
        value$summary
      )
    }

    if (length(console)) {
      writeLines(console, file.path(case_dirs[i], paste0(mode, "-console.txt")))
    }
    write_state()
    cat(sprintf(
      "[%d/%d] %s: %s\n",
      i, nrow(plan), plan$case_id[i], coverage$run_status[i]
    ))
    flush.console()
  }

  capture.output(
    sessionInfo(),
    file = file.path(output_dir, "session-info.txt")
  )
  success <- if (mode == "prepare") {
    all(coverage$run_status == "PREPARED")
  } else {
    all(coverage$run_status == "COMPLETE")
  }
  invisible(list(
    coverage = coverage,
    metrics = if (length(metrics)) do.call(rbind, metrics) else NULL,
    success = success
  ))
}

# ---- CLI ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  devtools::load_all()
  for (f in c("dmg-evaluation.R", "dmg-test-decisions.R",
              "dmg-paired-learning.R", "dmg-fit-case.R")) {
    source(file.path("inst/code", f))
  }

  ### CLI-ARGS
  # plan.csv, output_dir, mode (prepare|fit|report)
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) {
    stop("Expected plan.csv output_dir prepare|fit|report")
  }

  result <- do.call(dmg_run_plan, as.list(args))
  if (!result$success) quit(status = 1L)
}
