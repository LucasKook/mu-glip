### Population prediction audit for the Gaussian VAR DMG simulator: VAR(1), or
### VAR(2) with each effect split equally over lags 1 and 2 (companion form).
### No p-values or optimization: quantify finite-history partial R-squared.
### Rscript inst/code/dmg-population-audit.R [out] [seeds] [dimensions] [histories] [seed_scheme] [dgp_order] [bids] [radius]
### radius: the large-radius VAR(p) panel (dgp_radius, coefficient seed 700000 + seed; p = dgp_order).

# noise_dim: innovations enter the first noise_dim state coordinates only
# (all of them for a VAR(1); the current block of a companion form).
dmg_stationary_covariance <- function(A, noise_sd = 0.3, noise_dim = nrow(A)) {
  stopifnot(is.matrix(A), nrow(A) == ncol(A), all(is.finite(A)),
            length(noise_sd) == 1L, is.finite(noise_sd), noise_sd > 0)
  d <- nrow(A)
  rho <- max(Mod(eigen(A, only.values = TRUE)$values))
  if (rho >= 1) stop("Nonstationary full VAR system")
  Q <- diag(c(rep(noise_sd^2, noise_dim), rep(0, d - noise_dim)), d)
  S <- matrix(solve(diag(d^2) - kronecker(A, A), as.vector(Q)), d, d)
  S <- (S + t(S)) / 2
  if (max(abs(S - A %*% S %*% t(A) - Q)) > 1e-9) stop("Lyapunov residual")
  list(covariance = S, rho = rho)
}

dmg_history_covariance <- function(A, observed, history, noise_sd = 0.3,
                                   noise_dim = nrow(A)) {
  stopifnot(length(history) == 1L, history >= 1L, history == as.integer(history),
            length(observed) >= 2L, !anyDuplicated(observed),
            all(observed %in% seq_len(nrow(A))))
  stationary <- dmg_stationary_covariance(A, noise_sd, noise_dim)
  S <- stationary$covariance
  gamma <- list(S)
  for (k in seq_len(history)) gamma[[k + 1L]] <- A %*% gamma[[k]]
  d <- length(observed)
  H <- matrix(0, d * (history + 1L), d * (history + 1L))
  for (i in 0:history) for (j in 0:history) {
    block <- if (i <= j) gamma[[j - i + 1L]] else t(gamma[[i - j + 1L]])
    H[i * d + seq_len(d), j * d + seq_len(d)] <- block[observed, observed, drop = FALSE]
  }
  list(covariance = H, rho = stationary$rho)
}

dmg_partial_r2 <- function(H, d, history, from, to, given = integer()) {
  stopifnot(from %in% seq_len(d), to %in% seq_len(d), from != to,
            all(given %in% seq_len(d)), !(from %in% given), !(to %in% given))
  index <- function(v) as.vector(outer(v, seq_len(history) * d, "+"))
  conditioning <- 1
  residual <- function(v) {
    ids <- index(v)
    P <- H[ids, ids, drop = FALSE]
    rc <- rcond(P)
    if (rc < 1e-12) stop("Ill-conditioned population predictors")
    conditioning <<- min(conditioning, rc)
    as.numeric(H[to, to] - H[to, ids, drop = FALSE] %*%
      solve(P, H[ids, to, drop = FALSE]))
  }
  reduced <- residual(c(to, given))
  full <- residual(c(to, given, from))
  gain <- (reduced - full) / reduced
  # Numerical resolution of the gain: relative error of the solves, about
  # machine precision over the reciprocal condition number (strongly
  # persistent processes have nearly collinear lags). Gains below it are
  # numerically zero.
  tolerance <- max(1e-9, 100 * .Machine$double.eps / conditioning)
  if (!is.finite(gain) || reduced <= 0 || full <= 0 || gain < -tolerance ||
      gain > 1 + tolerance) {
    stop("Invalid population prediction variance")
  }
  # Retain signed numerical residuals instead of forcing a structural zero.
  c(reduced_variance = reduced, full_variance = full, partial_r2 = gain,
    tolerance = tolerance)
}

# Capture the *existing* simulator's coefficient matrix without maintaining a
# second copy of its coefficient/scaling logic. Only the return expression in a
# local copy changes. dgp_order p > 1 splits each observed effect equally over
# lags 1..p.
dmg_existing_population_model <- function(G, dgp_order = 1L, radius = NULL,
                                          coef_seed = NULL) {
  source("inst/code/dmg-dgp.R", local = TRUE)
  model <- if (!is.null(radius)) {
    dgp_radius(G, n = 2L, radius = radius, coef_seed = coef_seed,
               return_model = TRUE, lags = dgp_order)
  } else if (dgp_order == 1L) {
    dgp(G, n = 2L, ar_own = .2, ar_coef = .2, lags = 1L,
      ar_conf = .2, ar_lat = .9, noise_sd = .3, return_model = TRUE)
  } else {
    dgp(G, n = 2L, ar_own = .2, ar_coef = .2, lags = seq_len(dgp_order),
      ar_conf = .2, ar_lat = .9, noise_sd = .3, return_model = TRUE,
      lag_weights = rep(1 / dgp_order, dgp_order))
  }
  if (is.null(model$noise_dim)) model$noise_dim <- nrow(model$A)
  c(model, list(V = rownames(G$M1)))
}

dmg_population_audit <- function(output_dir = "inst/results/dmg-population-audit-v2", seeds = 5L,
                                 dimensions = c(3L, 4L), histories = c(1L, 10L, 20L),
                                 seed_scheme = c("pilot", "simulation", "stability"),
                                 dgp_order = 1L, bids = c(0, .3), radius = NULL) {
  seed_scheme <- match.arg(seed_scheme)
  stopifnot(dgp_order %in% 1:4)
  stopifnot(seeds >= 1L, seeds == as.integer(seeds), all(dimensions >= 2L),
    all(dimensions == as.integer(dimensions)), !anyDuplicated(dimensions),
    length(histories) > 0L, all(is.finite(histories)), all(histories >= 1L),
    all(histories == as.integer(histories)), !anyDuplicated(histories))
  config <- list(version = 2L, seeds = seeds, dimensions = dimensions, histories = histories,
    seed_scheme = seed_scheme, simulation_iteration = if (seed_scheme == "simulation") 1L else NA_integer_,
    M2prob = bids, M1prob = .3, ar_own = .2, ar_coef = .2, ar_conf = .2,
    ar_lat = .9, noise_sd = .3, dgp_lag = as.integer(dgp_order), burnin = 200L,
    radius = radius,
    interpretation = "Finite-history population prediction; thresholds are numerical diagnostics, not tests or proof of infinite-history equivalence",
    source_md5 = tools::md5sum(c("inst/code/dmg-dgp.R", "R/graph-utils.R", "inst/code/dmg-population-audit.R")))
  cf <- file.path(output_dir, "configuration.rds")
  if (file.exists(cf) && !identical(config, readRDS(cf))) stop("Different audit configuration; use a new output directory")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(config, cf)
  rows <- list()
  models <- list()
  for (d in dimensions) for (bid in bids) for (seed in seq_len(seeds)) {
    graph_seed <- switch(seed_scheme, pilot = seed, simulation = 10000L + 1000L * seed + 1L,
                         stability = 10000L + 1000L * seed)
    set.seed(graph_seed)
    V <- paste0("X", seq_len(d))
    G <- random_dmg(d, M1prob = .3, M2prob = bid, V = V, diag = TRUE)
    model <- dmg_existing_population_model(G, dgp_order, radius, 700000L + seed)
    stationary <- dmg_stationary_covariance(model$A, noise_dim = model$noise_dim)
    # Starting the simulator at zero leaves a stationary-covariance deficit
    # A^b S (A^b)' after b steps. Record the observed relative Frobenius error.
    power <- diag(nrow(model$A))
    for (b in seq_len(config$burnin)) power <- model$A %*% power
    deficit <- power %*% stationary$covariance %*% t(power)
    observed <- match(V, model$V_aug)
    burnin_error <- norm(deficit[observed, observed, drop = FALSE], "F") /
      norm(stationary$covariance[observed, observed, drop = FALSE], "F")
    models[[length(models) + 1L]] <- list(d = d, M2prob = bid, seed = seed,
      graph_seed = graph_seed, graph = G, A = model$A, V_aug = model$V_aug,
      rho = stationary$rho, burnin_covariance_relative_error = burnin_error)
    bank <- compute_oracle_separations_summary_graph(G, d - 2L, method = "brute")
    for (history in histories) {
      population <- dmg_history_covariance(model$A, match(V, model$V_aug), history,
                                           noise_dim = model$noise_dim)
      for (i in seq_len(nrow(bank))) {
        j <- bank[i, ]
        given <- if (j$given == "") integer() else match(strsplit(j$given, ",", fixed = TRUE)[[1L]], V)
        score <- dmg_partial_r2(population$covariance, d, history,
          match(j$from, V), match(j$to, V), given)
        rows[[length(rows) + 1L]] <- data.frame(d = d, M2prob = bid, seed = seed, graph_seed = graph_seed,
          history = history, from = j$from, to = j$to, given = j$given,
          oracle_separated = as.logical(j$p.value), rho = population$rho,
          burnin_covariance_relative_error = burnin_error,
          reduced_variance = score[[1L]], full_variance = score[[2L]], partial_r2 = score[[3L]],
          tolerance = score[[4L]])
      }
    }
    cat("Audited d=", d, " M2prob=", bid, " seed=", seed, "\n", sep = "")
    flush.console()
  }
  ans <- do.call(rbind, rows)
  summary <- do.call(rbind, lapply(split(ans, interaction(ans$d, ans$M2prob, ans$history,
    ans$oracle_separated, drop = TRUE)), function(z) {
      data.frame(z[1L, c("d", "M2prob", "history", "oracle_separated")],
        queries = nrow(z), rho_max = max(z$rho),
        r2_min = min(z$partial_r2), r2_median = median(z$partial_r2), r2_max = max(z$partial_r2),
        r2_gt_1e_10 = sum(z$partial_r2 > 1e-10), r2_gt_1e_6 = sum(z$partial_r2 > 1e-6),
        tolerance_max = max(z$tolerance),
        resolved_gt_1e_6 = sum(z$partial_r2 > pmax(1e-6, z$tolerance)))
    }))
  write.csv(ans, file.path(output_dir, "population-queries.csv"), row.names = FALSE)
  write.csv(summary, file.path(output_dir, "population-summary.csv"), row.names = FALSE)
  saveRDS(models, file.path(output_dir, "population-models.rds"))
  capture.output(sessionInfo(), file = file.path(output_dir, "session-info.txt"))
  print(summary, row.names = FALSE)
  invisible(ans)
}

if (sys.nframe() == 0L) {
  devtools::load_all()
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 8L) stop("Usage: Rscript inst/code/dmg-population-audit.R [out] [seeds] [d,d] [h,h] [pilot|simulation|stability] [dgp_order] [bid,bid] [radius]")
  odir <- if (length(args)) args[1L] else "inst/results/dmg-population-audit-v2"
  seeds <- if (length(args) > 1L) as.integer(args[2L]) else 5L
  dimensions <- if (length(args) > 2L) as.integer(strsplit(args[3L], ",", fixed = TRUE)[[1L]]) else c(3L, 4L)
  histories <- if (length(args) > 3L) as.integer(strsplit(args[4L], ",", fixed = TRUE)[[1L]]) else c(1L, 10L, 20L)
  scheme <- if (length(args) > 4L) args[5L] else "pilot"
  order <- if (length(args) > 5L) as.integer(args[6L]) else 1L
  bids <- if (length(args) > 6L) as.numeric(strsplit(args[7L], ",", fixed = TRUE)[[1L]]) else c(0, .3)
  radius <- if (length(args) > 7L) as.numeric(args[8L]) else NULL
  dmg_population_audit(odir, seeds, dimensions, histories, scheme, order, bids, radius)
}
