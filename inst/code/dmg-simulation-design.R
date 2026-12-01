### Finite-sample DMG simulation (E2): enumerate the planned server cases
### (full and weak learning x n x bidirected design x graph x profile).
### Writes fits.csv (one row per paired PC/GLIP fit), data.csv (one row per
### unique graph/data/evidence case) and manifest.rds; generates no data and
### starts no solver.
### Usage:
###   Rscript inst/code/dmg-simulation-design.R <output_dir> [number_of_graphs] [var1|var2|var3|var4] [bid] [radius]
### number_of_graphs defaults to 50; smaller counts are development subsets.
### var1 (default): VAR(1) data, full and weak learning, three profiles.
### var2: VAR(2) data with each observed effect split equally over lags 1 and 2,
### full learning and the primary profile only.
### var3, var4: VAR(3)/VAR(4) data, each observed effect split equally over
### lags 1-3 or 1-4; otherwise as var2.
### bid (e.g. 0.1): a separate latent panel with this bidirected probability
### only, full learning and the primary profile, for any VAR order ("-" for none
### when a radius follows).
### radius (e.g. 0.99): a large-radius VAR(p) panel (any dgp; for p > 1 each
### effect split equally over lags 1..p, companion scaled to the radius): random
### coefficients (magnitude U[.2, .8], positive own lags, random signs
### otherwise; seed 700000 + graph ID, shared across n) on the latent-augmented
### graph, scaled to this spectral radius; both designs, full learning, primary
### profile; data IDs end in _r<radius>. A sixth argument "weak" gives the
### weak-learning version (|Z| <= 1, d = 3..8, primary profile). With a bid (e.g. "var2 0.1 0.95") the
### partially observed design uses that bidirected probability instead of .3
### (the fully observed design is kept).

# ---- Helpers -----------------------------------------------------------------

# Lag order p of a design's VAR(p) data-generating process.
dmg_dgp_order <- function(dgp) {
  match(dgp, c("var1", "var2", "var3", "var4"))
}

# Planned fit table for the selected graph IDs (subset of 1:50), sorted by
# case_id. Each graph has one data realization shared across n, profiles and
# the d5 full/weak scopes. dgp = "var2"/"var3"/"var4" gives the VAR(p) panel
# (full learning, primary profile) with dgp and dgp_lag_weights columns;
# "var1" is unchanged. bid gives a separate latent panel with that bidirected
# probability only (full learning, primary profile, dgp and panel_bid columns).
dmg_simulation_design <- function(graph_ids = 1:50,
                                  dgp = c("var1", "var2", "var3", "var4"),
                                  bid = NULL, radius = NULL, scope = NULL,
                                  profile = NULL) {
  dgp <- match.arg(dgp)
  # profile (large-radius panels only): run this profile instead of the
  # primary one (e.g. "weight", the log-weight sensitivity); adds a
  # panel_profile column. NULL keeps the primary profile and no column.
  if (!is.null(profile) && (is.null(radius) || length(profile) != 1L ||
                            !profile %in% c("primary", "alpha", "weight"))) {
    stop("profile must be one of primary, alpha, weight, for a large-radius panel")
  }
  # scope = "weak" (large-radius panels only): weak learning (|Z| <= 1) for
  # d = 3..8 instead of full learning; evidence with |Z| <= 1 only.
  if (!is.null(scope) && (!identical(scope, "weak") || is.null(radius))) {
    stop("scope must be \"weak\", for a large-radius panel")
  }
  if (!is.null(radius) && (length(radius) != 1L || !is.finite(radius) ||
                           radius <= 0 || radius >= 1)) {
    stop("radius must be one value in (0, 1)")
  }
  if (!is.null(bid) && (length(bid) != 1L || !is.finite(bid) || bid <= 0 ||
                        bid >= 1 || bid == .3)) {
    stop("bid must be one probability in (0, 1) other than .3")
  }
  if (!length(graph_ids) || anyNA(graph_ids) || anyDuplicated(graph_ids) ||
      any(graph_ids != as.integer(graph_ids) | graph_ids < 1 | graph_ids > 50)) {
    stop("Select unique graph IDs in 1:50")
  }
  base <- if (is.null(scope)) {
    rbind(
      data.frame(scope = "full", d = 3:5, max_size = (3:5) - 2L),
      data.frame(scope = "weak", d = c(5L, 8L), max_size = 1L)
    )
  } else {
    data.frame(scope = "weak", d = 3:8, max_size = 1L)
  }
  grid <- merge(
    base,
    expand.grid(
      # A sparse latent panel (bid) is latent-only; a large-radius panel with
      # bid keeps the fully observed design and uses bid for the latent one.
      n = c(400L, 1600L, 6400L),
      M2prob = if (is.null(bid)) c(0, .3) else if (is.null(radius)) bid else c(0, bid),
      graph_id = sort(graph_ids)
    ),
    by = NULL
  )
  grid$graph_seed <- 10000L + 1000L * grid$graph_id + 1L
  grid$data_seed <- 600000L + grid$graph_id
  grid$M1prob <- .3
  grid$data_id <- with(grid, paste0(
    "d", d, "_bid", ifelse(M2prob == 0, "0", sub(".", "p", format(M2prob), fixed = TRUE)),
    "_g", sprintf("%02d", graph_id), "_n", n,
    if (!is.null(radius)) paste0("_r", sub(".", "p", format(radius), fixed = TRUE))
  ))
  # Full and weak d5 share generated data/full evidence. Larger dimensions need
  # only restricted evidence. A fit selects its own complete conditioning bank.
  grid$evidence_max_size <- if (is.null(scope)) ifelse(grid$d <= 5L, grid$d - 2L, 1L) else 1L
  profiles <- data.frame(
    profile = c("primary", "alpha", "weight"),
    alpha = c(.01, .001, .01),
    objective = c("unit_mismatch", "unit_mismatch", "log_mismatch"),
    adjustment = "none"
  )
  if (dgp != "var1" || !is.null(bid) || !is.null(radius)) {
    grid <- grid[grid$scope == if (is.null(scope)) "full" else scope, ]
    profiles <- profiles[profiles$profile == if (is.null(profile)) "primary" else profile, ]
  }
  result <- merge(grid, profiles, by = NULL)
  if (dgp != "var1" || !is.null(bid) || !is.null(radius)) {
    # Each observed effect is split equally over lags 1..p (17 digits, so the
    # weights read back as exactly 1/p).
    # (VAR(1) needs no weights; a lone "1" would read back from CSV as a number.)
    p <- dmg_dgp_order(dgp)
    result$dgp <- dgp
    if (p > 1L) {
      result$dgp_lag_weights <- paste(format(rep(1 / p, p), digits = 17),
                                      collapse = ",")
    }
  }
  if (!is.null(bid)) result$panel_bid <- bid
  if (!is.null(radius)) result$panel_radius <- radius
  if (!is.null(scope)) result$panel_scope <- scope
  if (!is.null(profile)) result$panel_profile <- profile
  result$case_id <- with(result, paste(scope, data_id, profile, sep = "_"))
  result <- result[order(result$case_id), ]
  rownames(result) <- NULL
  result
}

if (sys.nframe() == 0L) {

  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) || length(args) > 7L) {
    stop("Expected output directory, optional graph count, dgp, bid, radius, scope and profile")
  }
  out <- args[1L] # output directory for the design tables
  count <- if (length(args) >= 2L) as.numeric(args[2L]) else 50L # graphs
  dgp <- if (length(args) >= 3L) args[3L] else "var1" # var1, var2, var3 or var4
  bid <- if (length(args) >= 4L && args[4L] != "-") as.numeric(args[4L]) else NULL # sparse latent panel
  radius <- if (length(args) >= 5L && args[5L] != "-") as.numeric(args[5L]) else NULL # large-radius panel
  scope <- if (length(args) >= 6L && args[6L] != "-") args[6L] else NULL # "weak": weak-learning radius panel
  profile <- if (length(args) == 7L) args[7L] else NULL # large-radius panel: profile instead of primary
  if (length(count) != 1L || !is.finite(count) || count < 1 || count > 50 ||
      count != as.integer(count)) {
    stop("Graph count must be an integer in 1:50")
  }

  # ---- Design tables ---------------------------------------------------------

  design <- dmg_simulation_design(seq_len(count), dgp, bid, radius, scope, profile)
  data <- unique(design[intersect(c(
    "data_id", "d", "n", "M1prob", "M2prob", "graph_id", "graph_seed",
    "data_seed", "evidence_max_size", "dgp_lag_weights"
  ), names(design))])
  data <- data[order(data$data_id), ]
  # Gaussian VAR DGP and classical F-test settings shared by all cases.
  if (is.null(radius)) {
    data$ar_own <- data$ar_coef <- data$ar_conf <- .2
    data$ar_lat <- .9
    data$noise_sd <- .3
  } else {
    # Large-radius panel: random coefficients scaled to the radius, standard
    # normal innovations, exact stationary start.
    data$dgp_radius <- radius
    data$coef_seed <- 700000L + data$graph_id
    data$coef_low <- .2
    data$coef_high <- .8
    data$noise_sd <- 1
  }
  data$burnin <- 200L
  data$test_lags <- "1:10"
  data$dgp_lags <- dmg_dgp_order(dgp)
  data$take_diff <- "none"
  data$test <- "classical_linear_F"

  ### Output
  manifest <- list(
    stage = if (count == 50L) {
      "Server final design; not executed"
    } else {
      "Local development subset"
    },
    graph_ids = seq_len(count),
    dgp = dgp,
    bid = bid,
    radius = radius,
    scope = scope,
    source_md5 = tools::md5sum("inst/code/dmg-simulation-design.R"),
    R_version = as.character(getRversion()),
    pairing = paste(
      "Graph/data seeds shared across n, profiles, methods and d5 full/weak;",
      "no nested data replications"
    ),
    budget_policy = paste(
      "60s first pass; feasible uncertified fits are rerun at 300s;",
      "resource settings explicit at execution"
    )
  )
  if (!is.null(profile)) manifest$profile <- profile
  mf <- file.path(out, "manifest.rds")
  # Refuse to overwrite a design created with other settings or code.
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Design manifest mismatch")
  }
  if (dir.exists(out) &&
      length(list.files(out, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty design output without manifest")
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(manifest, mf)
  write.csv(design, file.path(out, "fits.csv"), row.names = FALSE)
  write.csv(data, file.path(out, "data.csv"), row.names = FALSE)
  cat(
    nrow(design), "planned paired fits from", nrow(data),
    "unique data/evidence cases; no experiments run\n"
  )
}
