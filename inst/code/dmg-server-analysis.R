### Finite-sample DMG simulation (E2): read-only paired PC/GLIP analysis of one
### explicit server budget/thread profile (s<seconds>_t<threads> fit leaves).
### Writes coverage.csv (every planned case, incl. missing/failed fits),
### methods.csv, paired-summary.csv (GLIP-minus-PC means, Monte Carlo SE and
### wins/ties/losses per cell) and analysis-provenance.rds.
### Usage:
###   Rscript inst/code/dmg-server-analysis.R <design_dir> <fit_root> \
###     <out_dir> <seconds> <threads>
### When sourcing, first source the evaluation, decision, paired-learning,
### fit-case and design helpers. Weak-learning cells report only SEP metrics;
### SHD is undefined for restricted banks. Exits 1 unless all cases complete.

# ---- Helpers -----------------------------------------------------------------

# md5 hash of an R object (serialized with RDS version 2).
dmg_analysis_hash <- function(x) {
  path <- tempfile("dmg-analysis-hash-")
  on.exit(unlink(path))
  saveRDS(x, path, version = 2)
  unname(tools::md5sum(path))
}

# Paired summaries of `method` minus `reference` (default GLIP minus PC) for
# one design cell, one row per metric. Only cases with both methods available
# are paired; failures are not filled. Column names use the lower-case method
# names, e.g. glip_mean, mean_delta_glip_minus_pc, glip_wins.
dmg_paired_cell <- function(planned, metrics, method = "GLIP", reference = "PC") {
  if (anyDuplicated(planned$graph_id)) {
    stop("One realization per graph required within a cell")
  }
  fields <- c("shd", "sep", "separation_exact_recovery", "structural_exact_recovery")
  if (planned$scope[1L] == "weak") {
    fields <- c("sep", "separation_exact_recovery")
  }
  if (nrow(metrics) && anyDuplicated(paste(metrics$case_id, metrics$method))) {
    stop("Duplicate method rows")
  }
  m <- tolower(method)
  r <- tolower(reference)
  rows <- lapply(fields, function(metric) {
    ref <- metrics[metrics$method == reference & metrics$available, , drop = FALSE]
    new <- metrics[metrics$method == method & metrics$available, , drop = FALSE]
    ids <- planned$case_id[
      planned$case_id %in% intersect(ref$case_id, new$case_id)
    ]
    ref_value <- ref[[metric]][match(ids, ref$case_id)]
    new_value <- new[[metric]][match(ids, new$case_id)]
    if (length(ids) && any(!is.finite(ref_value) | !is.finite(new_value))) {
      stop("Non-finite paired metric")
    }
    delta <- as.numeric(new_value) - as.numeric(ref_value)
    higher <- metric %in% c(
      "separation_exact_recovery", "structural_exact_recovery"
    )
    # Positive means `method` is better, whatever the metric's direction.
    favorable <- if (higher) delta else -delta
    row <- data.frame(
      metric = metric,
      preference = if (higher) "higher" else "lower",
      planned_graphs = nrow(planned),
      complete_pairs = length(ids),
      ref_available = nrow(ref),
      new_available = nrow(new),
      ref_mean = if (length(ids)) mean(ref_value) else NA_real_,
      new_mean = if (length(ids)) mean(new_value) else NA_real_,
      mean_delta = if (length(ids)) mean(delta) else NA_real_,
      paired_mcse = if (length(ids) > 1L) {
        sd(delta) / sqrt(length(ids))
      } else {
        NA_real_
      },
      wins = sum(favorable > 0),
      ties = sum(favorable == 0),
      losses = sum(favorable < 0)
    )
    names(row) <- c(
      "metric", "preference", "planned_graphs", "complete_pairs",
      paste0(r, "_available"), paste0(m, "_available"),
      paste0(r, "_mean"), paste0(m, "_mean"),
      paste0("mean_delta_", m, "_minus_", r), "paired_mcse",
      paste0(m, "_wins"), "ties", paste0(m, "_losses")
    )
    row
  })
  do.call(rbind, rows)
}

# Validate every planned fit of one seconds/threads profile against the design
# and its saved configuration/evidence, then write coverage, method metrics and
# per-cell paired summaries to out_dir. design_factory, group_fields,
# input_audit (optional one-row numeric evidence summary per input) and
# extra_sources let other experiments reuse this analysis.
dmg_server_analysis <- function(design_dir, fit_root, out_dir, seconds, threads,
    design_factory = dmg_simulation_design,
    group_fields = c(
      "scope", "d", "n", "M2prob", "profile", "alpha", "objective", "max_size"
    ),
    input_audit = NULL, extra_sources = character()) {
  if (length(seconds) != 1L || !seconds %in% c(60, 300) ||
      length(threads) != 1L || !is.finite(threads) || threads < 1 ||
      threads != as.integer(threads)) {
    stop("Invalid resources")
  }

  # The design table must match the agreed protocol for its graph IDs.
  design_path <- file.path(design_dir, "fits.csv")
  design <- read.csv(design_path, stringsAsFactors = FALSE)
  # A VAR(2) simulation design carries its DGP in a dgp column.
  factory <- if ("dgp" %in% names(design)) {
    function(ids) design_factory(ids, dgp = unique(design$dgp),
                                 bid = if ("panel_bid" %in% names(design)) unique(design$panel_bid),
                                 radius = if ("panel_radius" %in% names(design)) unique(design$panel_radius),
                                 scope = if ("panel_scope" %in% names(design)) unique(design$panel_scope),
              profile = if ("panel_profile" %in% names(design)) unique(design$panel_profile))
  } else {
    design_factory
  }
  required <- names(factory(1L))
  if (!all(required %in% names(design)) || anyDuplicated(design$case_id)) {
    stop("Invalid design table")
  }
  ids <- sort(unique(design$graph_id))
  expected <- factory(ids)
  if (nrow(design) != nrow(expected) ||
      !setequal(design$case_id, expected$case_id)) {
    stop("Design omits or adds agreed planned cases")
  }
  expected <- expected[match(design$case_id, expected$case_id), names(expected)]
  if (nrow(design) != nrow(expected) ||
      !isTRUE(all.equal(design[required], expected, check.attributes = FALSE))) {
    stop("Design differs from agreed protocol")
  }
  if (any(!group_fields %in% names(design))) {
    stop("Unknown analysis grouping fields")
  }

  # ---- Output guard ----
  sources <- unique(c(
    extra_sources, "inst/code/dmg-server-analysis.R",
    "inst/code/dmg-simulation-design.R", "inst/code/dmg-fit-case.R",
    "inst/code/dmg-paired-learning.R", "inst/code/dmg-test-decisions.R",
    "inst/code/dmg-evaluation.R",
    list.files("R", pattern = "[.]R$", full.names = TRUE)
  ))
  manifest <- list(
    stage = "Read-only paired analysis; partial coverage stays explicit",
    design_md5 = tools::md5sum(design_path), fit_root = fit_root,
    seconds = seconds, threads = threads,
    source_md5 = tools::md5sum(sources),
    R_version = as.character(getRversion()),
    group_fields = group_fields, has_input_audit = !is.null(input_audit),
    package_versions = vapply(
      c("muglip", "comets", "glip", "Matrix"),
      function(p) as.character(utils::packageVersion(p)), ""
    )
  )
  mf <- file.path(out_dir, "manifest.rds")
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Analysis configuration/source mismatch")
  }
  if (dir.exists(out_dir) &&
      length(list.files(out_dir, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty analysis root without manifest")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(out_dir, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Analysis locked; inspect owner/process")
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(
    list(pid = Sys.getpid(), started = Sys.time()),
    file.path(lock, "owner.rds")
  )
  if (!file.exists(mf)) dmg_save_case_rds(manifest, mf)

  # ---- Coverage and method metrics ----
  coverage <- design
  coverage$seconds <- seconds
  coverage$threads <- threads
  coverage$status <- "NOT_RUN"
  coverage$message <- NA_character_
  coverage$lock_present <- FALSE
  coverage$fit_md5 <- coverage$fit_source_id <- NA_character_
  rows <- list()
  for (i in seq_len(nrow(design))) {
    row <- design[i, ]
    job_dir <- file.path(fit_root, row$case_id, paste0("s", seconds, "_t", threads))
    result_dir <- file.path(job_dir, "result")
    fit_path <- file.path(result_dir, "fit.rds")
    coverage$lock_present[i] <- dir.exists(file.path(job_dir, ".running-job")) ||
      dir.exists(file.path(result_dir, ".running"))
    if (!file.exists(fit_path)) {
      if (file.exists(file.path(result_dir, "pc-prepared.rds"))) {
        coverage$status[i] <- "PREPARED"
      } else if (dir.exists(job_dir)) {
        coverage$status[i] <- "FIT_MISSING"
      }
      next
    }
    # Any inconsistency marks the case INVALID instead of aborting the analysis.
    attempt <- tryCatch({
      job <- readRDS(file.path(job_dir, "job-manifest.rds"))
      fm <- readRDS(file.path(result_dir, "manifest.rds"))
      input_path <- file.path(job_dir, "input.rds")
      config_path <- file.path(job_dir, "config.rds")
      input <- readRDS(input_path)
      config <- readRDS(config_path)
      if (!isTRUE(all.equal(job$design_row, row, check.attributes = FALSE)) ||
          !identical(config, job$config) || !identical(config, fm$config)) {
        stop("Job/configuration differs")
      }
      if (!identical(unname(tools::md5sum(input_path)), unname(fm$input_md5))) {
        stop("Input checksum changed")
      }
      if (!identical(input$data_md5, job$data_md5) ||
          input$data_id != row$data_id || is.null(input$graph)) {
        stop("Reference/data identity missing or changed")
      }
      audit <- if (is.null(input_audit)) NULL else input_audit(input, row)
      if (!is.null(audit) &&
          (!is.data.frame(audit) || nrow(audit) != 1L ||
           anyDuplicated(names(audit)) ||
           !all(vapply(audit, is.numeric, logical(1))))) {
        stop("Invalid input-audit summary")
      }
      if (config$alpha != row$alpha || config$adjustment != row$adjustment ||
          config$objective != row$objective ||
          config$max_size != row$max_size ||
          config$solver_args$TimeLimit != seconds ||
          config$solver_args$Threads != threads ||
          config$solver_args$Seed != 1L) {
        stop("Fit differs from planned profile/resources")
      }
      fit <- readRDS(fit_path)
      # Recompute decisions from the saved raw evidence.
      decision <- dmg_test_decisions(
        input$tests, config$V, config$alpha, config$adjustment, config$max_size
      )
      if (!identical(fit$prepared$decisions, decision) ||
          fit$objective != config$objective ||
          !identical(fit$solver_args[names(config$solver_args)],
                     config$solver_args)) {
        stop("Fit evidence/configuration differs")
      }
      metrics <- dmg_case_summary(fit, input$graph)
      if (!identical(metrics$method, c("PC", "GLIP"))) {
        stop("Incomplete method rows")
      }
      list(
        metrics = metrics, audit = audit,
        source_id = dmg_analysis_hash(
          fm[c("source_md5", "package_versions", "R_version")]
        ),
        complete = isTRUE(fit$paired_complete), failure = fit$failure
      )
    }, error = function(e) list(error = conditionMessage(e)))
    coverage$fit_md5[i] <- unname(tools::md5sum(fit_path))
    if (!is.null(attempt$error)) {
      coverage$status[i] <- "INVALID"
      coverage$message[i] <- attempt$error
      next
    }
    coverage$fit_source_id[i] <- attempt$source_id
    coverage$status[i] <- if (attempt$complete) "COMPLETE" else "FAILED"
    if (!is.null(attempt$failure)) {
      coverage$message[i] <- attempt$failure$message
    }
    # Repeat plan metadata (and any evidence audit) for each method row.
    meta <- row[rep(1L, nrow(attempt$metrics)), , drop = FALSE]
    rownames(meta) <- NULL
    if (!is.null(attempt$audit)) {
      names(attempt$audit) <- paste0("evidence_", names(attempt$audit))
      for (name in names(attempt$audit)) {
        if (!name %in% names(coverage)) coverage[[name]] <- NA_real_
        coverage[[name]][i] <- attempt$audit[[name]]
      }
      extra <- attempt$audit[rep(1L, nrow(meta)), , drop = FALSE]
      rownames(extra) <- NULL
      meta <- cbind(meta, extra)
    }
    # Prefix plan columns that clash with metric columns.
    clash <- names(meta) %in% names(attempt$metrics)
    names(meta)[clash] <- paste0("plan_", names(meta)[clash])
    rows[[length(rows) + 1L]] <- cbind(meta, attempt$metrics)
  }
  metrics <- if (length(rows)) {
    do.call(rbind, rows)
  } else {
    data.frame(
      case_id = character(), method = character(), available = logical(),
      shd = numeric(), sep = numeric(),
      separation_exact_recovery = logical(),
      structural_exact_recovery = logical()
    )
  }
  write.csv(coverage, file.path(out_dir, "coverage.csv"), row.names = FALSE)
  write.csv(metrics, file.path(out_dir, "methods.csv"), row.names = FALSE)

  # Never pool fits produced by different code or environments.
  signatures <- unique(na.omit(coverage$fit_source_id))
  if (length(signatures) > 1L) {
    unlink(file.path(out_dir, c("paired-summary.csv", "analysis-provenance.rds")))
    stop("Mixed fitting sources/environments; inspect coverage before pooling")
  }

  # ---- Paired summaries per cell ----
  groups <- group_fields
  cells <- split(seq_len(nrow(design)), interaction(design[groups], drop = TRUE))
  paired <- do.call(rbind, lapply(cells, function(index) {
    plan <- design[index, ]
    cell <- dmg_paired_cell(
      plan, metrics[metrics$case_id %in% plan$case_id, , drop = FALSE]
    )
    meta <- plan[rep(1L, nrow(cell)), groups, drop = FALSE]
    rownames(meta) <- NULL
    cbind(meta, seconds = seconds, threads = threads, cell)
  }))
  rownames(paired) <- NULL
  write.csv(paired, file.path(out_dir, "paired-summary.csv"), row.names = FALSE)
  saveRDS(
    list(
      analyzer = manifest, fit_sources = signatures,
      fit_md5 = coverage[c("case_id", "fit_md5")],
      csv_md5 = tools::md5sum(file.path(
        out_dir, c("coverage.csv", "methods.csv", "paired-summary.csv")
      ))
    ),
    file.path(out_dir, "analysis-provenance.rds")
  )
  cat(
    sum(coverage$status == "COMPLETE"), "/", nrow(coverage),
    "paired cases complete;", nrow(paired), "stratified paired summaries\n"
  )
  invisible(list(coverage = coverage, methods = metrics, paired = paired))
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {

  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  # design dir, fit root, output dir, seconds (60/300), threads
  if (length(args) != 5L) {
    stop("Expected design dir, fit root, output dir, seconds and threads")
  }
  devtools::load_all()
  for (f in c(
    "dmg-evaluation.R", "dmg-test-decisions.R", "dmg-paired-learning.R",
    "dmg-fit-case.R", "dmg-simulation-design.R"
  )) {
    source(file.path("inst/code", f))
  }
  result <- dmg_server_analysis(
    args[1L], args[2L], args[3L], as.numeric(args[4L]), as.numeric(args[5L])
  )
  if (any(result$coverage$status != "COMPLETE")) quit(status = 1L)
}
