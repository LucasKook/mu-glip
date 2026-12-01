### Export traceable E1/E2 recovery tables (CSV and LaTeX longtable) from
### audited selected-result outputs of dmg-selected-results.R.
### No graph fitting. Smoke fragments are never inserted into methods reports.
###
### Usage:
###   Rscript inst/code/dmg-recovery-table-export.R <analysis_dir> \
###     <new_out_dir> <smoke|final>
### Final mode requires complete agreed 50-graph coverage.

# ---- Helpers -----------------------------------------------------------------

# Verify the selected-result provenance and summary invariants, then write
# all-cells.csv, recovery-table.tex and manifest.rds to a new output_dir.
# Returns the full summary and the displayed rows invisibly.
dmg_recovery_table_export <- function(analysis_dir, output_dir, mode) {
  if (length(mode) != 1L || !mode %in% c("smoke", "final")) {
    stop("Explicit smoke or final mode required")
  }
  if (file.exists(output_dir) || dir.exists(output_dir)) {
    stop("Use a new export directory")
  }

  # Inputs must be exactly the registered selected-result outputs.
  provenance_path <- file.path(analysis_dir, "provenance.rds")
  provenance <- readRDS(provenance_path)
  if (is.null(provenance$outputs_md5) || is.null(provenance$analyzer$input_md5)) {
    stop("Expected selected-result provenance")
  }
  # Outputs copied from the server keep their checksums but not their paths:
  # DMG_PATH_MAP="<server prefix>=<local prefix>" maps the recorded paths.
  path_map <- Sys.getenv("DMG_PATH_MAP")
  if (nzchar(path_map)) {
    parts <- strsplit(path_map, "=", fixed = TRUE)[[1]]
    if (length(parts) != 2L) stop("DMG_PATH_MAP must be <from>=<to>")
    remap <- function(h) {
      names(h) <- ifelse(startsWith(names(h), parts[1]),
                         paste0(parts[2], substring(names(h), nchar(parts[1]) + 1L)),
                         names(h))
      h
    }
    provenance$outputs_md5 <- remap(provenance$outputs_md5)
    provenance$analyzer$input_md5 <- remap(provenance$analyzer$input_md5)
  }
  for (hashes in list(provenance$outputs_md5, provenance$analyzer$input_md5)) {
    if (!length(hashes) || !all(file.exists(names(hashes))) ||
        !identical(tools::md5sum(names(hashes)), hashes)) {
      stop("Selected analysis/input checksums differ")
    }
  }
  cp <- file.path(analysis_dir, "coverage.csv")
  sp <- file.path(analysis_dir, "paired-summary.csv")
  if (!all(c(cp, sp) %in% names(provenance$outputs_md5))) {
    stop("Coverage/summary not registered in provenance")
  }
  coverage <- read.csv(cp, stringsAsFactors = FALSE)
  summary <- read.csv(sp, stringsAsFactors = FALSE)

  # Weak learning has no SHD target, so SHD-based rows must not appear.
  required <- c(
    "scope", "d", "M2prob", "profile", "alpha", "objective", "metric",
    "planned_graphs", "complete_pairs", "selected_60", "selected_300",
    "unresolved", "pc_mean", "glip_mean", "mean_delta_glip_minus_pc",
    "paired_mcse", "glip_wins", "ties", "glip_losses"
  )
  if (!nrow(summary) || !all(required %in% names(summary)) ||
      anyNA(summary[c("scope", "metric")]) ||
      any(summary$scope == "weak" &
            summary$metric %in% c("shd", "structural_exact_recovery"))) {
    stop("Invalid recovery table or undefined weak metric")
  }
  experiment <- if ("regime" %in% names(summary)) "E1" else "E2"
  # Planned fits of the complete design: E1 6,300; E2 4,500 (VAR(1)); a
  # separate VAR(p) panel (dgp column) has 150 fits per dimension and design
  # (50 graphs x 3 sample sizes): 900 for full learning (d = 3..5) in both
  # designs, 450 for a sparse latent panel, 1,800 for a weak panel (d = 3..8).
  var2 <- "dgp" %in% names(coverage) && length(unique(coverage$dgp)) == 1L &&
    unique(coverage$dgp) %in% c("var1", "var2", "var3", "var4")
  planned_fits <- if (experiment == "E1") {
    6300L
  } else if (var2) {
    150L * length(unique(coverage$d)) * length(unique(coverage$M2prob))
  } else {
    4500L
  }

  # Pair, budget and win/tie/loss counts must reconcile.
  if (any(summary$complete_pairs != summary$selected_60 + summary$selected_300) ||
      any(summary$planned_graphs != summary$complete_pairs + summary$unresolved) ||
      any(summary$glip_wins + summary$ties + summary$glip_losses !=
            summary$complete_pairs)) {
    stop("Coverage or win/tie/loss counts do not reconcile")
  }
  if (mode == "final" &&
      (!all(coverage$final_available) ||
         nrow(coverage) != planned_fits ||
         any(summary$planned_graphs != 50L | summary$complete_pairs != 50L))) {
    stop("Final tables require complete agreed 50-graph experiment coverage")
  }

  # Means need one complete pair, Monte Carlo SE two.
  numeric_fields <- c("pc_mean", "glip_mean", "mean_delta_glip_minus_pc")
  no_pairs <- summary$complete_pairs == 0
  has_pairs <- summary$complete_pairs > 0
  if (any(!is.na(as.matrix(summary[no_pairs, numeric_fields, drop = FALSE]))) ||
      any(!is.na(summary$paired_mcse[summary$complete_pairs < 2]))) {
    stop("Undefined summaries must remain NA")
  }
  if (any(!is.finite(as.matrix(summary[has_pairs, numeric_fields,
                                       drop = FALSE]))) ||
      any(!is.finite(summary$paired_mcse[summary$complete_pairs > 1]))) {
    stop("Non-finite complete-pair summaries")
  }

  ### Output
  dir.create(output_dir, recursive = TRUE)
  write.csv(summary, file.path(output_dir, "all-cells.csv"), row.names = FALSE)
  display <- summary[summary$complete_pairs > 0, , drop = FALSE]

  # Preserve all cells in CSV. Smoke TeX suppresses zero-pair rows with an
  # explicit count and omission statement; final mode requires every planned
  # cell complete.

  # Escape LaTeX special characters character by character.
  tex <- function(x) {
    x <- as.character(x)
    escape_char <- function(c) {
      switch(c,
        "\\" = "\\textbackslash{}", "_" = "\\_", "%" = "\\%", "&" = "\\&",
        "#" = "\\#", "{" = "\\{", "}" = "\\}", "$" = "\\$",
        c
      )
    }
    vapply(strsplit(x, "", fixed = TRUE), function(chars) {
      paste0(vapply(chars, escape_char, ""), collapse = "")
    }, "")
  }
  # Format numbers to three decimals, with "--" for undefined values.
  num <- function(x) ifelse(is.na(x), "--", formatC(x, digits = 3, format = "f"))
  # Describe the design stratum of one summary row.
  label <- function(p) {
    paste(
      p$scope, paste0("d=", p$d), paste0("bid=", p$M2prob),
      if (experiment == "E1") {
        paste(p$regime, paste0("r=", p$rate))
      } else {
        paste0("n=", p$n)
      },
      p$profile, paste0("alpha=", p$alpha),
      sep = "; "
    )
  }

  title <- if (mode == "smoke") {
    "SMOKE CHECK ONLY: incomplete exploratory evidence"
  } else {
    "Final audited adaptive-budget recovery"
  }
  lines <- c(
    "% Generated by dmg-recovery-table-export.R; requires longtable and booktabs.",
    paste0("\\noindent\\textbf{", title, ".} "),
    paste0(
      nrow(display), " metric rows shown from ", nrow(summary),
      " planned rows; ", nrow(summary) - nrow(display),
      " zero-pair rows retained in \\texttt{all-cells.csv}."
    ),
    " Differences are GLIP minus $\\mu$-FCI. W/T/L uses the metric-specific favorable direction.",
    paste0(
      " G is the planned graph count. Monte Carlo SE is undefined below two ",
      "complete pairs. Budget counts are selected 60s/300s/unresolved."
    ),
    "\\begingroup\\scriptsize\\setlength{\\tabcolsep}{3pt}",
    "\\begin{longtable}{p{.27\\linewidth}lrrrrrrl}",
    "\\toprule Stratum & Metric & $m/G$ & $\\mu$-FCI & GLIP & Delta & MCSE & W/T/L & Budget \\\\",
    "\\midrule\\endhead"
  )
  metric_labels <- c(
    shd = "SHD",
    sep = "SEP",
    separation_exact_recovery = "Sep.exact",
    structural_exact_recovery = "Struct.exact"
  )
  for (i in seq_len(nrow(display))) {
    p <- display[i, ]
    cells <- c(
      tex(label(p)),
      unname(metric_labels[p$metric]),
      paste0(p$complete_pairs, "/", p$planned_graphs),
      num(p$pc_mean),
      num(p$glip_mean),
      num(p$mean_delta_glip_minus_pc),
      num(p$paired_mcse),
      paste(p$glip_wins, p$ties, p$glip_losses, sep = "/"),
      paste(p$selected_60, p$selected_300, p$unresolved, sep = "/")
    )
    lines <- c(lines, paste0(paste(cells, collapse = " & "), " \\\\"))
  }
  lines <- c(lines, "\\bottomrule\\end{longtable}\\endgroup")
  writeLines(lines, file.path(output_dir, "recovery-table.tex"))

  saveRDS(
    list(
      scope = title,
      experiment = experiment,
      mode = mode,
      input_md5 = tools::md5sum(c(provenance_path, cp, sp)),
      source_md5 = tools::md5sum("inst/code/dmg-recovery-table-export.R"),
      shown_rows = nrow(display),
      planned_rows = nrow(summary),
      output_md5 = tools::md5sum(
        file.path(output_dir, c("all-cells.csv", "recovery-table.tex"))
      )
    ),
    file.path(output_dir, "manifest.rds")
  )
  cat(experiment, mode, ":", nrow(display), "informative rows exported;",
      nrow(summary), "planned rows retained\n")
  invisible(list(summary = summary, display = display))
}

# ---- Main --------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) {
    stop("Expected selected analysis directory, new output directory and smoke/final mode")
  }
  analysis_dir <- args[1L] # selected-results directory
  output_dir <- args[2L] # new export directory
  mode <- args[3L] # smoke or final
  dmg_recovery_table_export(analysis_dir, output_dir, mode)
}
