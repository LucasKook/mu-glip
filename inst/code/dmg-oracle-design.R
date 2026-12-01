### Oracle-corruption experiment (E1): enumerate the agreed design grid
### Writes data.csv (one row per corrupted oracle bank) and fits.csv (one row
### per bank; constant weights, alpha .01); no cases are optimized here.
### Run from repo root:
###   Rscript inst/code/dmg-oracle-design.R <design_dir> [number_of_graphs]
### Graph and corruption seeds follow the legacy dmg-corrupted-pval.R mapping,
### so archived evidence can be audited exactly.

# ---- Helpers -----------------------------------------------------------------

# Full design table of paired fits for the selected graph IDs (subset of 1:50):
# d x bidirected density x graph x regime x rate x profile, sorted by case_id.
dmg_oracle_design <- function(graph_ids = 1:50) {
  if (!length(graph_ids) || anyNA(graph_ids) || anyDuplicated(graph_ids) ||
      any(graph_ids != as.integer(graph_ids) |
          graph_ids < 1 | graph_ids > 50)) {
    stop("Select graph IDs in 1:50")
  }
  data <- expand.grid(
    d = 3:5, M2prob = c(0, .3), graph_id = sort(graph_ids),
    regime = c("fp", "fn", "mixed"),
    rate = c(0, .05, .10, .15, .20, .25, .30),
    stringsAsFactors = FALSE
  )
  data$scope <- "full"
  data$max_size <- data$d - 2L
  data$M1prob <- .3
  data$rep <- 1L
  data$graph_seed <- 10000L + 1000L * data$d + data$graph_id
  data$error_seed <- 90000L + 1000L * data$graph_id + 1L
  # Legacy IDs and RNG mapping, so archived evidence can be audited exactly.
  data$data_id <- with(data, paste0(
    "d", d, "_bid", M2prob, "_s", graph_id, "_r1_", regime, "_p", rate
  ))

  # One profile: constant weights, alpha .01. The oracle p-values are 0/1
  # labels, so neither a threshold nor a log-weight sensitivity is informative.
  profiles <- data.frame(
    profile = "primary", alpha = .01, adjustment = "none",
    objective = "unit_mismatch"
  )
  fits <- merge(data, profiles, by = NULL)
  fits$case_id <- paste(fits$data_id, fits$profile, sep = "_")
  fits <- fits[order(fits$case_id), ]
  rownames(fits) <- NULL
  fits
}

# ---- Write design ------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% c(1L, 2L)) {
    stop("Expected design directory and optional graph count")
  }
  out <- args[1L] # design directory
  count <- if (length(args) == 2L) as.numeric(args[2L]) else 50L # graphs
  if (!is.finite(count) || count < 1 || count > 50 ||
      count != as.integer(count)) {
    stop("Invalid graph count")
  }

  fits <- dmg_oracle_design(seq_len(count))
  # One row per oracle bank: drop the profile-specific columns.
  profile_fields <- c("profile", "alpha", "adjustment", "objective", "case_id")
  data <- unique(fits[setdiff(names(fits), profile_fields)])
  data <- data[order(data$data_id), ]
  rownames(data) <- NULL

  ### Output
  manifest <- list(
    stage = if (count == 50L) {
      "Server final design; not executed"
    } else {
      "Development subset"
    },
    graph_ids = seq_len(count),
    source_md5 = tools::md5sum("inst/code/dmg-oracle-design.R"),
    RNG_mapping = paste0(
      "Legacy graph=10000+1000*d+graph_id; ",
      "corruption=90000+1000*graph_id+1"
    ),
    evidence = paste0(
      "Binary oracle decisions, nested flips; ",
      "one corruption realization per graph"
    ),
    profiles = "Constant weights, alpha .01 only (binary oracle labels)"
  )
  # Refuse to overwrite a design written by other code or configuration.
  mf <- file.path(out, "manifest.rds")
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Design source/configuration mismatch")
  }
  if (dir.exists(out) &&
      length(list.files(out, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty design directory without manifest")
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(manifest, mf)
  write.csv(fits, file.path(out, "fits.csv"), row.names = FALSE)
  write.csv(data, file.path(out, "data.csv"), row.names = FALSE)
  cat(nrow(fits), "planned paired fits from", nrow(data),
      "oracle banks; no solves run\n")
}
