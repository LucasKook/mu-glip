### Prepare one replayable finite-sample DMG case without optimization:
### random graph, simulated data, full augmented VAR(1) coefficients, brute
### mu-separation oracle and the complete full-series F-test table.
### Usage:
###   Rscript inst/code/dmg-case-preparation.R <configuration.rds> <output_dir>
### All scientific settings are required in the supplied configuration RDS;
### graph and data seeds are separate. The DGP is dgp() from
### inst/code/dmg-dgp.R (DGP lag fixed at 1), which callers source first.
### Reruns replay and check an existing case and reject changed
### configuration or sources.

# ---- Helpers -----------------------------------------------------------------

# Check that the configuration holds exactly the required settings (plus an
# optional max_size) with valid values; returns it invisibly. A large-radius
# configuration (dgp_radius) has coef_seed, coef_low and coef_high instead of
# the fixed coefficients ar_own, ar_coef, ar_conf and ar_lat.
dmg_validate_case_config <- function(config) {
  radius_settings <- c("dgp_radius", "coef_seed", "coef_low", "coef_high")
  fixed_settings <- c("ar_own", "ar_coef", "ar_conf", "ar_lat")
  is_radius <- is.list(config) && "dgp_radius" %in% names(config)
  required <- c(
    "d", "n", "graph_seed", "data_seed", "M1prob", "M2prob",
    if (is_radius) radius_settings else fixed_settings, "noise_sd", "burnin",
    "test_lags", "alpha", "take_diff", "p_adjust_method"
  )
  if (!is.list(config) || anyDuplicated(names(config)) ||
      !all(required %in% names(config)) ||
      any(!names(config) %in% c(required, "max_size", "dgp_lag_weights"))) {
    stop(
      "Supply exactly the required case settings: ",
      paste(required, collapse = ", ")
    )
  }
  for (setting in c("d", "n", "graph_seed", "data_seed", "burnin",
                    if (is_radius) "coef_seed")) {
    value <- config[[setting]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 1 || value > .Machine$integer.max ||
        value != as.integer(value)) {
      stop("Invalid integer setting: ", setting)
    }
  }
  if (config$d < 2L) stop("Need at least two processes")
  if (!is.null(config$max_size) &&
      (length(config$max_size) != 1L || !is.numeric(config$max_size) ||
       !is.finite(config$max_size) || config$max_size < 0 ||
       config$max_size > config$d - 2L ||
       config$max_size != as.integer(config$max_size))) {
    stop("Invalid max_size")
  }
  numeric_settings <- c("M1prob", "M2prob", "noise_sd", "alpha",
                        if (is_radius) c("dgp_radius", "coef_low", "coef_high")
                        else fixed_settings)
  for (setting in numeric_settings) {
    value <- config[[setting]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
      stop("Invalid numeric setting: ", setting)
    }
  }
  if (is_radius && (config$dgp_radius <= 0 || config$dgp_radius >= 1 ||
                    config$coef_low <= 0 || config$coef_high < config$coef_low)) {
    stop("Invalid radius or coefficient range")
  }
  # Optional VAR(p) data-generating process: one weight per lag 1..p on the
  # observed effects (absent: VAR(1)).
  w <- config$dgp_lag_weights
  if (!is.null(w) && (!is.numeric(w) || !length(w) || any(!is.finite(w)) ||
                      any(w < 0) || sum(w) <= 0)) {
    stop("Invalid DGP lag weights")
  }
  # Large-radius VAR(p) panels split each effect equally over lags 1..p.
  if (is_radius && !is.null(w) &&
      (length(w) > 4L || any(abs(w - 1 / length(w)) > 1e-12))) {
    stop("Large-radius lag weights must be 1/p for p in 1:4")
  }
  probs <- c(config$M1prob, config$M2prob)
  if (any(probs < 0 | probs > 1) || config$noise_sd <= 0 ||
      config$alpha <= 0 || config$alpha >= 1) {
    stop("Invalid probability or noise")
  }
  lags <- config$test_lags
  if (!is.numeric(lags) || !length(lags) || any(!is.finite(lags)) ||
      any(lags < 1 | lags != as.integer(lags)) || anyDuplicated(lags)) {
    stop("Invalid test lags")
  }
  if (config$n - max(lags) <= 1 + config$d * length(lags)) {
    stop("Insufficient regression rows")
  }
  if (length(config$take_diff) != 1L ||
      !config$take_diff %in% c("none", "response", "all") ||
      length(config$p_adjust_method) != 1L ||
      !config$p_adjust_method %in% stats::p.adjust.methods) {
    stop("Invalid transformation or p-adjustment setting")
  }
  invisible(config)
}

# Simulate one case from a validated configuration and compute its oracle and
# test evidence. Returns a list with the configuration, graph, data, augmented
# coefficients, full-system spectral radius, oracle, tests and test error.
dmg_prepare_case <- function(config) {
  dmg_validate_case_config(config)

  # Separate graph and data seeds let data replications reuse a fixed graph.
  # The DGP is VAR(1) unless dgp_lag_weights is set; dgp_radius gives the
  # large-radius VAR(1). The coefficient (or companion) matrix is kept for
  # auditing.
  V <- paste0("X", seq_len(config$d))
  set.seed(config$graph_seed)
  G <- random_dmg(config$d, config$M1prob, config$M2prob, diag = TRUE, V = V)
  set.seed(config$data_seed)
  w <- config$dgp_lag_weights
  model <- if (!is.null(config$dgp_radius)) {
    dgp_radius(G,
      n = config$n, radius = config$dgp_radius, coef_seed = config$coef_seed,
      coef_low = config$coef_low, coef_high = config$coef_high,
      noise_sd = config$noise_sd, burnin = config$burnin, return_model = TRUE,
      lags = if (is.null(w)) 1L else length(w)
    )
  } else if (is.null(w)) {
    dgp(G,
      n = config$n, ar_own = config$ar_own, ar_coef = config$ar_coef,
      lags = 1L, ar_conf = config$ar_conf, ar_lat = config$ar_lat,
      noise_sd = config$noise_sd, burnin = config$burnin, return_model = TRUE
    )
  } else {
    dgp(G,
      n = config$n, ar_own = config$ar_own, ar_coef = config$ar_coef,
      lags = seq_along(w), ar_conf = config$ar_conf, ar_lat = config$ar_lat,
      noise_sd = config$noise_sd, burnin = config$burnin, return_model = TRUE,
      lag_weights = w
    )
  }
  rho <- max(Mod(eigen(model$A, only.values = TRUE)$values))
  if (!is.finite(rho) || rho >= 1) stop("Nonstationary full augmented system")
  if (any(!is.finite(as.matrix(model$data)))) {
    stop("Non-finite simulated observations")
  }

  max_size <- if (is.null(config$max_size)) config$d - 2L else config$max_size
  oracle <- compute_oracle_separations_summary_graph(
    G, max_size, method = "brute"
  )
  tests <- learn_dmg(model$data,
    lags = config$test_lags, max_size = max_size,
    test = "arima", window_size = config$n, type = "disjoint",
    parallel = FALSE, p.adjust.method = config$p_adjust_method,
    alpha = config$alpha,
    test_args = list(sample_split = FALSE, regression = "lrm"),
    take_diff = config$take_diff, return_tests_only = TRUE
  )
  # Strict matching validates finite p-values and complete query-bank coverage.
  error <- dmg_test_disagreement(tests, oracle, config$alpha)

  list(
    config = config,
    graph = G,
    data = model$data,
    A = model$A,
    V_aug = model$V_aug,
    full_system_rho = rho,
    oracle = oracle,
    tests = tests,
    test_error = error,
    dgp_lags = if (is.null(w)) 1L else length(w),
    test = "Full-series classical linear-regression F-test",
    p_adjust_scope = paste0(
      "Across windows within each query; ",
      "one window here, so no change to p-values"
    ),
    design = if (config$M2prob == 0) {
      "fully observed"
    } else {
      "partially observed graph-generating design"
    }
  )
}

# ---- CLI ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  devtools::load_all()
  source("inst/code/dmg-evaluation.R")
  source("inst/code/dmg-dgp.R")

  ### CLI-ARGS
  # configuration.rds, output_dir
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Expected configuration.rds and output directory")
  config <- readRDS(args[1L])
  dmg_validate_case_config(config)

  ### Output
  # Manifest guard: changed configuration or sources need a new output root.
  paths <- c(
    "inst/code/dmg-case-preparation.R", "inst/code/dmg-evaluation.R",
    "inst/code/dmg-dgp.R", list.files("R", pattern = "[.]R$", full.names = TRUE)
  )
  manifest <- list(
    stage = "Case preparation only; not final experiment results",
    config = config,
    source_md5 = tools::md5sum(paths),
    RNGkind = RNGkind(),
    package_versions = vapply(
      c("muglip", "comets", "glip", "Formula", "data.table"),
      function(p) as.character(utils::packageVersion(p)), ""
    )
  )
  out <- args[2L]
  mf <- file.path(out, "manifest.rds")
  if (file.exists(mf) && !identical(readRDS(mf), manifest)) {
    stop("Configuration/source mismatch")
  }
  if (dir.exists(out) &&
      length(list.files(out, all.files = TRUE, no.. = TRUE)) &&
      !file.exists(mf)) {
    stop("Nonempty output directory without manifest")
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  saveRDS(manifest, mf)

  # Prepare the case; an existing case must replay identically.
  result <- dmg_prepare_case(config)
  target <- file.path(out, "case.rds")
  if (file.exists(target) && !identical(readRDS(target), result)) {
    stop("Case replay differs")
  }
  saveRDS(result, paste0(target, ".tmp"))
  if (!file.rename(paste0(target, ".tmp"), target)) stop("Could not save case")
  capture.output(sessionInfo(), file = file.path(out, "session-info.txt"))
  cat(
    "Prepared", nrow(result$data), "observations;", nrow(result$tests),
    "queries; full-system rho", result$full_system_rho, "\n"
  )
}
