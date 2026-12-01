### Add the LPCMCI competitor to the selected PC/GLIP results (read-only).
### Usage:
###   Rscript inst/code/dmg-lpcmci-analysis.R simulation <design_dir> \
###     <data_root> <lpcmci_root> <selected_dir> <out_dir>
###   Rscript inst/code/dmg-lpcmci-analysis.R beijing <pairs_dir> \
###     <lpcmci_root> <selected_dir> <out_dir>
### selected_dir is the output of dmg-selected-results.R. LPCMCI depends only
### on the data and alpha, so the log-weight profile reuses the alpha .01 fit.
### E2 (full-learning panel only) writes coverage.csv, methods.csv (PC, GLIP,
### LPCMCI) and paired summaries GLIP-minus-LPCMCI and PC-minus-LPCMCI per
### design cell; LPCMCI is scored like PC/GLIP (SHD to the largest full oracle
### element and full-bank separation error). The restricted panel (d = 5, 8,
### 10) is left out: LPCMCI gave no output within the time limit in about 20%
### of the d = 8, 10 runs.
### E3 writes the chronological stability summaries for all three methods on
### the primary (one-year) windows; LPCMCI is not run on two-year windows.
### Missing LPCMCI results and runs stopped by the time limit stay missing
### (never filled; status in coverage.csv); exits with status 1 unless every
### planned case has an LPCMCI result (completed or TIME_LIMIT).

# ---- Helpers -----------------------------------------------------------------

# Read every LPCMCI result, keyed by task ID (<data_id>_alpha<alpha>).
dmg_lpcmci_results <- function(lpcmci_root) {
  paths <- Sys.glob(file.path(lpcmci_root, "*", "result.rds"))
  results <- lapply(paths, readRDS)
  names(results) <- basename(dirname(paths))
  results
}

# One LPCMCI metric row per planned E2 case; NA metrics when missing.
dmg_lpcmci_case_metrics <- function(row, results, data_root) {
  task_id <- paste0(row$data_id, "_alpha", row$alpha)
  result <- results[[task_id]]
  empty <- data.frame(
    case_id = row$case_id, method = "LPCMCI", available = FALSE,
    shd = NA_real_, sep = NA_real_, separation_exact_recovery = NA,
    structural_exact_recovery = NA, lpcmci_task = task_id,
    lpcmci_status = "MISSING", lpcmci_runtime = NA_real_,
    marks_circle = NA_real_, marks_conflict = NA_real_
  )
  if (is.null(result)) return(empty)
  empty$lpcmci_status <- result$fit$status
  empty$lpcmci_runtime <- result$fit$runtime
  if (result$fit$status != "COMPLETED") return(empty)

  case_path <- file.path(data_root, row$data_id, "case.rds")
  if (!identical(result$manifest$input_md5, unname(tools::md5sum(case_path)))) {
    stop("LPCMCI result was learned from other data: ", task_id)
  }
  case <- readRDS(case_path)
  V <- colnames(case$data)
  target <- dmg_reference_target(case$graph, V, row$max_size)
  G <- dmg_metric_graph(result$fit$graph, V)
  scores <- dmg_target_scores(G, target, row$max_size)
  empty$available <- TRUE
  empty$shd <- scores$shd
  empty$sep <- scores$sep
  empty$separation_exact_recovery <- scores$sep == 0
  empty$structural_exact_recovery <- if (is.na(scores$shd)) NA else scores$shd == 0
  empty$marks_circle <- result$fit$marks[["o->"]]
  empty$marks_conflict <- result$fit$marks[["x->"]]
  empty
}

# E2: LPCMCI metrics for every planned case, joined with the selected PC/GLIP
# rows, and paired summaries per design cell.
dmg_lpcmci_simulation <- function(design_dir, data_root, lpcmci_root,
                                  selected_dir, out_dir) {
  design <- read.csv(file.path(design_dir, "fits.csv"), stringsAsFactors = FALSE)
  design <- design[design$scope == "full", ]
  selected <- read.csv(file.path(selected_dir, "methods.csv"), stringsAsFactors = FALSE)
  results <- dmg_lpcmci_results(lpcmci_root)

  lpcmci <- do.call(rbind, lapply(seq_len(nrow(design)), function(i) {
    dmg_lpcmci_case_metrics(design[i, ], results, data_root)
  }))
  core <- c(
    "case_id", "method", "available", "shd", "sep",
    "separation_exact_recovery", "structural_exact_recovery"
  )
  metrics <- rbind(selected[core], lpcmci[core])

  coverage <- cbind(design, lpcmci[setdiff(names(lpcmci), c(core[-1L], "case_id"))])
  coverage$lpcmci_available <- lpcmci$available
  coverage$lpcmci_done <- lpcmci$lpcmci_status != "MISSING"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(coverage, file.path(out_dir, "coverage.csv"), row.names = FALSE)
  write.csv(metrics, file.path(out_dir, "methods.csv"), row.names = FALSE)

  # Paired summaries against LPCMCI, one file per comparison.
  groups <- c("scope", "d", "n", "M2prob", "profile", "alpha", "objective", "max_size")
  cells <- split(seq_len(nrow(design)), interaction(design[groups], drop = TRUE))
  for (method in c("GLIP", "PC")) {
    paired <- do.call(rbind, lapply(cells, function(index) {
      plan <- design[index, ]
      cell <- dmg_paired_cell(
        plan, metrics[metrics$case_id %in% plan$case_id, , drop = FALSE],
        method = method, reference = "LPCMCI"
      )
      meta <- plan[rep(1L, nrow(cell)), groups, drop = FALSE]
      cbind(meta, cell)
    }))
    rownames(paired) <- NULL
    file <- paste0("paired-", tolower(method), "-vs-lpcmci.csv")
    write.csv(paired, file.path(out_dir, file), row.names = FALSE)
  }
  invisible(list(coverage = coverage, methods = metrics))
}

# E3: three-method chronological stability summaries from the selected PC/GLIP
# graphs and the LPCMCI graphs.
dmg_lpcmci_beijing <- function(pairs_dir, lpcmci_root, selected_dir, out_dir) {
  plan <- read.csv(file.path(pairs_dir, "pairs.csv"), stringsAsFactors = FALSE)
  plan <- plan[plan$role == "primary", ]
  plan$seconds <- "adaptive_60_300"
  graphs <- readRDS(file.path(selected_dir, "graphs.rds"))[plan$case_id]
  names(graphs) <- plan$case_id
  results <- dmg_lpcmci_results(lpcmci_root)
  status <- setNames(rep("MISSING", nrow(plan)), plan$case_id)

  for (id in plan$case_id) {
    p <- plan[plan$case_id == id, ]
    result <- results[[paste0(p$window_id, "_alpha", p$alpha)]]
    if (is.null(graphs[[id]])) graphs[[id]] <- list()
    graphs[[id]]$LPCMCI <- if (is.null(result)) NULL else result$fit$graph
    status[id] <- if (is.null(result)) "MISSING" else result$fit$status
  }
  summaries <- beijing_stability_summary(
    plan, graphs, methods = c("PC", "GLIP", "LPCMCI")
  )
  summaries$coverage$lpcmci_status <- unname(status[summaries$coverage$case_id])
  summaries$coverage$lpcmci_done <- summaries$coverage$lpcmci_status != "MISSING"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (name in names(summaries)) {
    write.csv(summaries[[name]], file.path(out_dir, paste0(name, ".csv")),
              row.names = FALSE)
  }
  invisible(summaries)
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  experiment <- args[1L] # simulation or beijing

  devtools::load_all(quiet = TRUE)
  for (f in c("dmg-evaluation.R", "dmg-test-decisions.R",
              "dmg-paired-learning.R", "dmg-fit-case.R",
              "dmg-simulation-design.R", "dmg-server-analysis.R",
              "beijing-stability-analysis.R")) {
    source(file.path("inst/code", f))
  }

  if (identical(experiment, "simulation") && length(args) == 6L) {
    out <- dmg_lpcmci_simulation(args[2L], args[3L], args[4L], args[5L], args[6L])
    complete <- all(out$coverage$lpcmci_done)
  } else if (identical(experiment, "beijing") && length(args) == 5L) {
    out <- dmg_lpcmci_beijing(args[2L], args[3L], args[4L], args[5L])
    complete <- all(out$coverage$lpcmci_done)
  } else {
    stop("Expected simulation <design_dir> <data_root> <lpcmci_root> ",
         "<selected_dir> <out_dir>, or beijing <pairs_dir> <lpcmci_root> ",
         "<selected_dir> <out_dir>")
  }
  cat("LPCMCI analysis written;", if (complete) "complete" else "INCOMPLETE",
      "LPCMCI coverage\n")
  if (!complete) quit(status = 1L)
}
