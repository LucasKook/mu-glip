### Solver-budget policy: record the final fit of each case from its 60s and
### 300s checkpoint paths. Each case is solved once with its final limit:
### full learning at 300s (USE_300), weak learning (restricted query bank) at
### 60s (FINAL_60, or KEEP_60 if certified). Earlier two-step runs (60s first,
### then 300s for uncertified full-learning fits) are read the same way: a
### certified 60s fit is kept (KEEP_60), as a 300s solve would stop at the same
### certified optimum. Failed or missing fits are reported, never recovered.
### Read-only: uses optimization evidence only and never reads truth, SHD or
### recovery SEP.
###
### Usage:
###   Rscript inst/code/dmg-budget-policy.R <pairs.csv> <output_dir>
### pairs.csv has columns case_id, fit_60, fit_300 (paths to existing or
### expected fit.rds checkpoints). Exits with status 1 unless every case has
### a final selected fit.

# ---- Helpers -----------------------------------------------------------------

# Audit one fit checkpoint for a given time limit. Returns its state
# (MISSING/FAILED/COMPLETE), whether the GLIP incumbent is certified optimal,
# and, when complete, the loss, lower bound and absolute gap.
dmg_budget_audit <- function(path, seconds) {
  if (!file.exists(path)) return(list(state = "MISSING", certified = FALSE))
  fit <- readRDS(path)
  mf <- readRDS(file.path(dirname(path), "manifest.rds"))
  config <- mf$config

  # Provenance and configuration must match the requested budget.
  if (is.null(mf$source_md5) || !length(mf$source_md5) ||
      is.null(mf$package_versions) || !length(mf$package_versions) ||
      length(mf$R_version) != 1L) {
    stop("Missing fitting provenance")
  }
  if (is.null(config) || config$solver_args$TimeLimit != seconds ||
      !identical(fit$solver_args[names(config$solver_args)],
                 config$solver_args) ||
      fit$objective != config$objective) {
    stop("Budget checkpoint configuration differs")
  }

  # The raw evidence must be unchanged and reproduce the saved decisions.
  input_path <- names(mf$input_md5)
  if (length(input_path) != 1L || !file.exists(input_path) ||
      !identical(tools::md5sum(input_path), mf$input_md5)) {
    stop("Budget evidence checksum differs")
  }
  input <- readRDS(input_path)
  cap <- if (is.null(config$max_size)) length(config$V) - 2L else config$max_size
  decisions <- dmg_test_decisions(
    input$tests, config$V, config$alpha, config$adjustment, cap
  )
  if (!identical(fit$prepared$decisions, decisions) ||
      !identical(fit$prepared$V, config$V)) {
    stop("Budget evidence/decision identity differs")
  }

  metrics <- dmg_case_summary(fit) # Deliberately omit simulation reference.
  if (!isTRUE(fit$paired_complete)) {
    return(list(
      state = "FAILED", certified = FALSE, fit = fit, manifest = mf,
      metrics = metrics, md5 = unname(tools::md5sum(path))
    ))
  }

  # GLIP starts from PC, so its incumbent can never be worse.
  loss <- metrics$loss[metrics$method == "GLIP"]
  if (loss > metrics$loss[metrics$method == "PC"] + 1e-5) {
    stop("Budget incumbent worse than its feasible PC start")
  }

  # Unit-mismatch losses are integers, so a rounded-up bound certifies them.
  bound <- fit$solver$objbound
  if (length(bound) != 1L || !is.finite(bound)) {
    bound <- NA_real_
    certified <- FALSE
  } else {
    if (bound > loss + 1e-5) stop("Budget lower bound exceeds incumbent")
    certified <- if (fit$objective == "unit_mismatch") {
      ceiling(bound - 1e-5) == loss
    } else {
      abs(loss - bound) <= 1e-5
    }
  }
  list(
    state = "COMPLETE", certified = certified, fit = fit, manifest = mf,
    metrics = metrics, loss = loss, bound = bound,
    gap = if (is.na(bound)) NA_real_ else max(0, loss - bound),
    md5 = unname(tools::md5sum(path))
  )
}

# Apply the escalation rule to one 60s/300s pair. Returns a one-row data frame
# with the action, the selected budget and the audit evidence of both fits.
dmg_budget_decision <- function(path60, path300) {
  a <- dmg_budget_audit(path60, 60)
  b <- dmg_budget_audit(path300, 300)

  # Both fits must share evidence, PC start, resources and environment.
  matched <- NA
  if (a$state != "MISSING" && b$state != "MISSING") {
    shared_args <- function(x) {
      x$solver_args[!names(x$solver_args) %in% c("TimeLimit", "LogFile")]
    }
    source_fields <- c("source_md5", "package_versions", "R_version")
    if (!identical(a$fit$prepared, b$fit$prepared) ||
        a$fit$objective != b$fit$objective ||
        !identical(shared_args(a$fit), shared_args(b$fit)) ||
        !identical(unname(a$manifest$input_md5),
                   unname(b$manifest$input_md5)) ||
        !identical(a$manifest[source_fields], b$manifest[source_fields])) {
      stop("Unmatched budget evidence, starts, resources or fitting environments")
    }
    matched <- TRUE
  }

  # Weak learning (restricted query bank) has a single 60 s budget: an
  # uncertified feasible 60 s fit is final and is never rerun at 300 s.
  weak <- a$state == "COMPLETE" && any(a$metrics$learning_scope == "weak")
  action <- if (a$state == "COMPLETE" && a$certified) {
    "KEEP_60"
  } else if (weak) {
    "FINAL_60"
  } else if (b$state == "COMPLETE") {
    "USE_300"
  } else if (b$state == "FAILED") {
    "RECOVER_300"
  } else if (a$state == "FAILED") {
    "RECOVER_60"
  } else if (a$state == "COMPLETE") {
    # Two-step runs only: uncertified full-learning 60 s fit, 300 s pending.
    "NEEDS_300"
  } else {
    "NOT_RUN"
  }
  selected <- if (action %in% c("KEEP_60", "FINAL_60")) {
    60
  } else if (action == "USE_300") {
    300
  } else {
    NA_real_
  }

  field_or <- function(x, k, default = NA_real_) {
    if (is.null(x[[k]])) default else x[[k]]
  }
  both_complete <- a$state == "COMPLETE" && b$state == "COMPLETE"
  data.frame(
    action = action,
    selected_seconds = selected,
    final_available = !is.na(selected),
    escalation_required = a$state == "COMPLETE" && !a$certified && !weak,
    state_60 = a$state,
    state_300 = b$state,
    matched = matched,
    certified_60 = a$certified,
    certified_300 = b$certified,
    loss_60 = field_or(a, "loss"),
    loss_300 = field_or(b, "loss"),
    bound_60 = field_or(a, "bound"),
    bound_300 = field_or(b, "bound"),
    absolute_gap_60 = field_or(a, "gap"),
    absolute_gap_300 = field_or(b, "gap"),
    delta_loss_300_minus_60 = if (both_complete) b$loss - a$loss else NA_real_,
    fit_60_md5 = field_or(a, "md5", NA_character_),
    fit_300_md5 = field_or(b, "md5", NA_character_)
  )
}

# Decide every pair of an explicit plan and write decisions.csv plus
# provenance.rds to output_dir. Any invalid checkpoint aborts and is listed
# in invalid.csv instead.
dmg_budget_policy <- function(pairs_path, output_dir) {
  pairs <- read.csv(pairs_path, stringsAsFactors = FALSE)
  plan_fields <- c("case_id", "fit_60", "fit_300")
  if (!nrow(pairs) || !all(plan_fields %in% names(pairs)) ||
      anyNA(pairs[plan_fields]) || anyDuplicated(pairs$case_id) ||
      any(!nzchar(pairs$fit_60) | !nzchar(pairs$fit_300))) {
    stop("Invalid explicit budget-pair plan")
  }

  # Output roots are tied to the plan and the code that analyses it.
  sources <- c(
    "inst/code/dmg-budget-policy.R", "inst/code/dmg-fit-case.R",
    "inst/code/dmg-paired-learning.R", "inst/code/dmg-test-decisions.R",
    "inst/code/dmg-evaluation.R",
    list.files("R", pattern = "[.]R$", full.names = TRUE)
  )
  manifest <- list(
    rule = paste0(
      "Keep certified 60; require matched 300 for feasible uncertified 60; ",
      "no automatic recovery"
    ),
    pairs_md5 = tools::md5sum(pairs_path),
    source_md5 = tools::md5sum(sources)
  )
  mf <- file.path(output_dir, "manifest.rds")
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Budget policy manifest differs")
  }
  if (dir.exists(output_dir) &&
      length(list.files(output_dir, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty policy output without manifest")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(output_dir, ".collecting")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Budget policy output locked")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  saveRDS(manifest, mf)

  # Collect every audit error before failing, rather than stopping at the first.
  rows <- lapply(seq_len(nrow(pairs)), function(i) {
    decision <- tryCatch(
      dmg_budget_decision(pairs$fit_60[i], pairs$fit_300[i]),
      error = function(e) e
    )
    if (inherits(decision, "error")) {
      return(list(index = i, message = conditionMessage(decision)))
    }
    cbind(pairs[i, , drop = FALSE], decision)
  })
  invalid <- vapply(rows, function(z) is.list(z) && !is.data.frame(z), FALSE)

  # Never leave a stale successful selection after an audit failure.
  if (any(invalid)) {
    unlink(file.path(output_dir, c("decisions.csv", "provenance.rds")))
    errors <- do.call(rbind, lapply(rows[invalid], function(z) {
      data.frame(case_id = pairs$case_id[z$index], message = z$message)
    }))
    write.csv(errors, file.path(output_dir, "invalid.csv"), row.names = FALSE)
    stop("Invalid budget checkpoints; see invalid.csv")
  }
  unlink(file.path(output_dir, "invalid.csv"))

  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  write.csv(result, file.path(output_dir, "decisions.csv"), row.names = FALSE)
  saveRDS(
    list(
      analyzer = manifest,
      result_md5 = tools::md5sum(file.path(output_dir, "decisions.csv"))
    ),
    file.path(output_dir, "provenance.rds")
  )
  invisible(result)
}

# ---- Main --------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) {
    stop("Expected explicit budget-pair CSV and output directory")
  }
  pairs_path <- args[1L] # explicit budget-pair CSV
  output_dir <- args[2L] # policy output directory

  devtools::load_all()
  for (f in c("dmg-evaluation.R", "dmg-test-decisions.R",
              "dmg-paired-learning.R", "dmg-fit-case.R")) {
    source(file.path("inst/code", f))
  }

  result <- dmg_budget_policy(pairs_path, output_dir)
  print(table(result$action))
  if (any(!result$final_available)) quit(status = 1L)
}
