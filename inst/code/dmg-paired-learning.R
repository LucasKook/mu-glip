### Shared paired PC/GLIP fitting on one complete query bank, with full or
### explicitly restricted conditioning.
### Usage: after devtools::load_all(), source inst/code/dmg-evaluation.R and
### inst/code/dmg-test-decisions.R, then this file.
### PC learns from the shared decisions; its maximal representative (derived
### from PC's own independence model, never from the truth) is GLIP's warm
### start. Restricted banks (weak learning) need not have such a maximal
### representative, so there PC's graph itself is the start and GLIP searches
### without maximality constraints (one solution, no solution pool). Every
### GLIP incumbent is rescored by an independent brute-force oracle. No application/grid defaults, data loading or automatic solves.

# ---- Helpers -----------------------------------------------------------------

# Round a numerically binary DMG (tolerance 1e-5) and validate it as a named
# metric graph.
dmg_pair_plain <- function(G) {
  entries <- c(G$M1, G$M2)
  if (any(!is.finite(entries)) ||
      any(abs(entries - round(entries)) > 1e-5)) {
    stop("Graph is not numerically binary")
  }
  dmg_metric_graph(list(M1 = round(G$M1), M2 = round(G$M2)))
}

# Brute-force mu-separation table of G for conditioning sets up to max_size.
dmg_pair_bank <- function(G, max_size = nrow(G$M1) - 2L) {
  G <- dmg_pair_plain(G)
  compute_oracle_separations_summary_graph(G, max_size, method = "brute")
}

# Per-query objective weights: 1 for unit mismatch, or the original log
# weight -log2(p) + 0.1 computed from the raw (unadjusted) p-values.
dmg_pair_weights <- function(decisions, objective) {
  if (length(objective) != 1L || is.na(objective) ||
      !objective %in% c("unit_mismatch", "log_mismatch")) {
    stop(
      "Select the supported objective explicitly: ",
      "unit_mismatch or log_mismatch"
    )
  }
  p <- if ("raw_p_value" %in% names(decisions)) {
    decisions$raw_p_value
  } else {
    decisions$p.value
  }
  if (any(!is.finite(p)) || any(p < 0 | p > 1)) {
    stop("Invalid raw weighting p-values")
  }
  if (objective == "unit_mismatch") {
    rep(1, nrow(decisions))
  } else {
    -log2(pmax(p, 2 * .Machine$double.eps)) + 0.1
  }
}

# Weighted mismatch between a graph's separation bank and the binary test
# decisions (p > alpha means separated).
dmg_pair_loss <- function(bank, decisions, alpha, objective = "unit_mismatch") {
  p <- dmg_align_metric_table(bank, decisions)
  if (any(!p %in% 0:1)) stop("Graph oracle must be binary")
  weights <- dmg_pair_weights(decisions, objective)
  sum(weights * (p != (decisions$p.value > alpha)))
}

# ---- Preparation -------------------------------------------------------------

# Build the shared decisions, learn PC and its start (canonical maximal
# representative for full banks, PC's own graph for restricted banks), and
# record PC's unit-mismatch loss.
dmg_prepare_pair <- function(tests, V, alpha, adjustment,
                             max_size = length(V) - 2L) {
  if ("weight" %in% names(tests) &&
      (anyNA(tests$weight) || any(tests$weight != 1))) {
    stop("Current DMG paired baseline supports unit weights only")
  }
  decisions <- dmg_test_decisions(tests, V, alpha, adjustment, max_size)
  pc_raw <- dmg_oracle_learn(decisions, V, alpha = alpha, potential_step = TRUE)
  own_bank <- dmg_pair_bank(pc_raw, max_size)

  # Full banks: use the PC graph's consistent independence model, never the
  # true graph, to obtain its maximal representative for a feasible start.
  # Restricted banks need not have one; PC's graph itself is the start there.
  pc <- if (max_size == length(V) - 2L) {
    dmg_pair_plain(
      dmg_oracle_learn(own_bank, V, alpha = .5, potential_step = TRUE)
    )
  } else {
    dmg_pair_plain(pc_raw)
  }
  pc_bank <- dmg_pair_bank(pc, max_size)
  if (dmg_separation_distance(pc_bank, own_bank)$count != 0L ||
      any(diag(pc$M1) != 1) || any(diag(pc$M2) != 1)) {
    stop("Invalid canonical PC start")
  }
  list(
    decisions = decisions,
    decision_config = attr(decisions, "decision_config"),
    V = V,
    pc_raw = dmg_pair_plain(pc_raw),
    pc = pc,
    pc_bank = pc_bank,
    pc_loss = dmg_pair_loss(pc_bank, decisions, alpha)
  )
}

# ---- Optimization ------------------------------------------------------------

# Run GLIP from the prepared PC start and validate the incumbent. Optimizer
# errors or missing incumbents are recorded as failures (PC is kept, GLIP NA);
# inconsistent objectives or bounds stop with an error.
dmg_solve_pair <- function(prepared, solver_args, cache_dir, objective,
                           optimizer = dmg_optim) {
  weights <- dmg_pair_weights(prepared$decisions, objective)
  required <- c("TimeLimit", "Threads", "Seed")
  if (!is.list(solver_args) || is.null(names(solver_args)) ||
      anyDuplicated(names(solver_args)) ||
      !all(required %in% names(solver_args))) {
    stop("Explicit TimeLimit, Threads and Seed required")
  }
  for (setting in required) {
    value <- solver_args[[setting]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 0 ||
        (setting != "Seed" && value == 0) ||
        (setting != "TimeLimit" && value != as.integer(value))) {
      stop("Invalid solver setting: ", setting)
    }
  }
  if (length(cache_dir) != 1L || is.na(cache_dir) || !nzchar(cache_dir)) {
    stop("Explicit cache directory required")
  }

  alpha <- prepared$decision_config$alpha
  V <- prepared$V
  decisions <- prepared$decisions
  max_size <- prepared$decision_config$max_size
  if (is.null(max_size)) max_size <- length(V) - 2L

  # Recompute the PC start's loss and bank to guard against stale checkpoints.
  pc_bank <- dmg_pair_bank(prepared$pc, max_size)
  pc_loss <- dmg_pair_loss(pc_bank, decisions, alpha, objective)
  if (dmg_pair_loss(pc_bank, decisions, alpha) != prepared$pc_loss ||
      dmg_separation_distance(pc_bank, prepared$pc_bank)$count != 0L) {
    stop("Prepared PC evidence differs")
  }

  result <- list(
    prepared = prepared,
    objective = objective,
    weights = weights,
    pc_loss = pc_loss,
    solver_args = solver_args,
    glip = NULL,
    glip_bank = NULL,
    glip_loss = NA_real_,
    paired_complete = FALSE,
    solver = NULL,
    failure = NULL
  )

  # Restricted banks: search without maximality constraints so that PC's
  # (possibly non-maximal) graph is a feasible start; keep a single solution.
  restricted <- max_size < length(V) - 2L
  optimizer_args <- list(decisions,
    d = length(V), max_size = max_size, V = V,
    trafo = function(p) as.numeric(p <= alpha),
    warmstart = prepared$pc,
    cache = TRUE, cache_dir = cache_dir,
    gurobi_args = if (restricted) {
      c(solver_args, list(PoolSolutions = 1, PoolSearchMode = 0))
    } else {
      solver_args
    },
    weight_type = if (objective == "unit_mismatch") "const" else "log"
  )
  if (restricted) optimizer_args$maximal_element_only <- FALSE
  attempt <- tryCatch(
    list(fit = do.call(optimizer, optimizer_args)),
    error = function(e) list(error = conditionMessage(e))
  )
  if (!is.null(attempt$error)) {
    result$failure <- list(stage = "optimizer", message = attempt$error)
    return(result)
  }

  fit <- attempt$fit
  sol <- attr(fit, "optim")
  if (is.null(sol$x) || !length(sol$x) || any(!is.finite(sol$x)) ||
      length(sol$objval) != 1L || !is.finite(sol$objval)) {
    result$solver <- sol[c("status", "objval", "objbound", "mipgap", "runtime")]
    result$failure <- list(
      stage = "incumbent",
      message = "No finite feasible incumbent returned"
    )
    return(result)
  }

  # Independently rescore the incumbent and check it against the solver.
  G <- dmg_pair_plain(fit)
  bank <- dmg_pair_bank(G, max_size)
  loss <- dmg_pair_loss(bank, decisions, alpha, objective)
  if (abs(loss - sol$objval) > 1e-5) {
    stop("GLIP objective does not match independent brute-oracle loss")
  }
  if (loss > pc_loss + 1e-5) {
    # Full banks: the start is always used, so a worse incumbent is an error.
    if (!restricted) stop("GLIP incumbent is worse than its feasible PC start")
    # Restricted banks: Gurobi may fail to complete PC's start in a large
    # model; record the pair as missing instead.
    result$solver <- sol[c("status", "objval", "objbound", "mipgap", "runtime")]
    result$failure <- list(
      stage = "start_not_used",
      message = "Restricted bank: PC start not completed; incumbent worse than PC"
    )
    return(result)
  }
  has_bound <- length(sol$objbound) == 1L && is.finite(sol$objbound)
  if (!is.null(sol$objbound) && has_bound &&
      sol$objbound > sol$objval + 1e-5) {
    stop("Invalid objective bound")
  }

  result$glip <- G
  result$glip_bank <- bank
  result$glip_loss <- loss
  result$paired_complete <- TRUE
  result$solver <- sol[
    c("status", "objval", "objbound", "mipgap", "runtime", "nodecount")
  ]
  result$solver$absolute_gap <- if (has_bound) {
    max(0, sol$objval - sol$objbound)
  } else {
    NA_real_
  }
  # Unit-mismatch objectives are integer-valued; retain the raw solver status
  # and distinguish certification from termination at a configured gap
  # tolerance. The integer certificate does not apply to log weights.
  result$solver$certified_unit_optimal <- if (objective == "unit_mismatch") {
    has_bound && ceiling(sol$objbound - 1e-5) == loss
  } else {
    NA
  }
  result$solver$certified_objective_optimal <-
    if (objective == "unit_mismatch") {
      result$solver$certified_unit_optimal
    } else {
      has_bound && abs(loss - sol$objbound) <= 1e-5
    }
  result
}
