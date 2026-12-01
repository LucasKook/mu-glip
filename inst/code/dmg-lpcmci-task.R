### LPCMCI competitor (E2 simulations, E3 Beijing): learn one summary DMG with
### lpcmci_dmg_learn() for one data set and one alpha.
### Usage:
###   Rscript inst/code/dmg-lpcmci-task.R simulation <design_dir> <data_root> \
###     <out_root> <seconds> <task_id|row|list>
###   Rscript inst/code/dmg-lpcmci-task.R beijing <plan_dir> <inputs_dir> \
###     <out_root> <seconds> <task_id|row|list>
### Tasks are the unique (data set, alpha) pairs of the design (simulation:
### data_id of the full-learning panel only; Beijing: window_id of the
### one-year primary windows only). tau_max is the largest F-test lag (E2: 10,
### E3: 7). <seconds> limits each LPCMCI run (300, as GLIP's longest budget);
### a run that reaches it is saved with status TIME_LIMIT and no graph, and is
### not retried. `list` prints all task IDs. Finished tasks are not
### recomputed; a result made by other code, data or limit is rejected.
### Needs Python with tigramite (LPCMCI_PYTHON, else python3).

# ---- Helpers -----------------------------------------------------------------

# All (data set, alpha) tasks with their input file and tau_max.
dmg_lpcmci_tasks <- function(experiment, design_dir, data_dir) {
  if (experiment == "simulation") {
    fits <- read.csv(file.path(design_dir, "fits.csv"), stringsAsFactors = FALSE)
    # LPCMCI is compared in the full-learning panel only: on the d = 8, 10
    # graphs of the restricted panel it gave no output within the time limit in
    # about 20% of runs.
    fits <- fits[fits$scope == "full", ]
    data <- read.csv(file.path(design_dir, "data.csv"), stringsAsFactors = FALSE)
    tasks <- unique(fits[c("data_id", "alpha")])
    lags <- data$test_lags[match(tasks$data_id, data$data_id)]
    tasks$tau_max <- vapply(lags, function(x) max(eval(parse(text = x))), 0)
    tasks$input_path <- file.path(data_dir, tasks$data_id, "case.rds")
  } else if (experiment == "beijing") {
    plan <- read.csv(file.path(design_dir, "plan.csv"), stringsAsFactors = FALSE)
    # LPCMCI is compared on the primary (one-year) windows only.
    plan <- plan[plan$role == "primary", ]
    tasks <- unique(plan[c("window_id", "alpha")])
    names(tasks)[1L] <- "data_id"
    tasks$tau_max <- 7
    tasks$input_path <- file.path(data_dir, "windows", paste0(tasks$data_id, ".rds"))
  } else {
    stop("Experiment must be simulation or beijing")
  }
  tasks$task_id <- paste0(tasks$data_id, "_alpha", tasks$alpha)
  tasks <- tasks[order(tasks$task_id), ]
  rownames(tasks) <- NULL
  tasks
}

# Observed series of one input: simulated case data or a prepared window.
dmg_lpcmci_data <- function(experiment, input_path, task) {
  input <- readRDS(input_path)
  if (experiment == "simulation") {
    validation <- readRDS(file.path(dirname(input_path), "validation.rds"))
    if (!identical(validation$data_md5, tools::md5sum(input_path))) {
      stop("Prepared data checksum changed")
    }
    if (max(input$config$test_lags) != task$tau_max) {
      stop("tau_max differs from the F-test lags")
    }
    return(input$data)
  }
  if (input$window$window_id != task$data_id || max(input$test_lags) != task$tau_max) {
    stop("Window input differs from task")
  }
  # The window's processes (older inputs: the default four).
  V <- if (is.null(input$V)) c("PM2.5", "NO2", "TEMP", "WSPM") else input$V
  input$prepared$data[V]
}

# Run (or verify) one task and save result.rds in out_root/<task_id>.
dmg_lpcmci_task <- function(experiment, design_dir, data_dir, out_root,
                            time_limit, selector) {
  tasks <- dmg_lpcmci_tasks(experiment, design_dir, data_dir)
  index <- if (grepl("^[0-9]+$", selector)) {
    as.integer(selector)
  } else {
    match(selector, tasks$task_id)
  }
  if (is.na(index) || index < 1L || index > nrow(tasks)) stop("Unknown task ID/row")
  task <- tasks[index, ]

  out <- file.path(out_root, task$task_id)
  result_path <- file.path(out, "result.rds")
  sources <- c("R/lpcmci-for-dmg-learning.R", "inst/code/dmg-lpcmci-task.R")
  manifest <- list(
    task = task[c("task_id", "data_id", "alpha", "tau_max")],
    time_limit = time_limit,
    input_md5 = unname(tools::md5sum(task$input_path)),
    source_md5 = tools::md5sum(sources),
    R_version = as.character(getRversion())
  )
  if (file.exists(result_path)) {
    saved <- readRDS(result_path)
    if (!identical(saved$manifest, manifest)) {
      stop("Saved LPCMCI result was made by other code, data or time limit")
    }
    cat(task$task_id, ": already done\n")
    return(invisible(saved))
  }

  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(out, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Task locked; inspect owner/process")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(list(pid = Sys.getpid(), started = Sys.time()), file.path(lock, "owner.rds"))

  data <- dmg_lpcmci_data(experiment, task$input_path, task)
  fit <- lpcmci_dmg_learn(data, tau_max = task$tau_max, alpha = task$alpha,
                          time_limit = time_limit)
  result <- list(manifest = manifest, fit = fit)
  saveRDS(result, paste0(result_path, ".tmp"))
  if (!file.rename(paste0(result_path, ".tmp"), result_path)) {
    stop("Could not save LPCMCI result")
  }
  cat(task$task_id, ":", fit$status, "after", round(fit$runtime, 1), "s\n")
  invisible(result)
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  experiment <- args[1L] # simulation or beijing
  if (!length(args) || !experiment %in% c("simulation", "beijing") ||
      length(args) != 6L) {
    stop("Expected <simulation|beijing> <design_or_plan_dir> ",
         "<data_root_or_inputs_dir> <out_root> <seconds> <task_id|row|list>")
  }
  design_dir <- args[2L] # E2 design directory or E3 60 s plan directory
  data_dir <- args[3L] # E2 data root or E3 preparation/inputs directory
  out_root <- args[4L] # one subdirectory per task
  time_limit <- as.numeric(args[5L]) # seconds per LPCMCI run
  selector <- args[6L] # task ID, row number or "list"

  devtools::load_all(quiet = TRUE)
  if (selector == "list") {
    writeLines(dmg_lpcmci_tasks(experiment, design_dir, data_dir)$task_id)
  } else {
    dmg_lpcmci_task(experiment, design_dir, data_dir, out_root, time_limit, selector)
  }
}
