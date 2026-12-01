### Beijing air quality (E3): stability of mu-GLIP with background knowledge.
### Knowledge: no pollutant (PM2.5, PM10, SO2, NO2, CO, O3) causes a
### meteorological process (TEMP, PRES, DEWP, WSPM), i.e. every directed edge
### pollutant -> weather is forbidden in the summary graph. This is equivalent
### to "no pollutant is an ancestor of a weather process" and holds in every
### marginal graph, so it applies to each four-process subset. Confounding
### (bidirected edges) between weather and pollution is allowed: the knowledge
### must hold in some member of the Markov equivalence class
### (knowledge_target = "member"); the reported graph is the class's maximal
### element, as for unconstrained mu-GLIP.
### Usage:
###   Rscript inst/code/beijing-knowledge.R fit <subsets_csv> <root> <subset_id> \
###     [subsets_root] [threads]
###   Rscript inst/code/beijing-knowledge.R summary <subsets_csv> <root> \
###     [subsets_root]
###   Rscript inst/code/beijing-knowledge.R fullseries <subsets_csv> <root> \
###     [fullseries_dir]
### fullseries fits the tie-breaking and knowledge variants on the full series
### (tests saved by beijing-fullseries.R in <fullseries_dir>/<subset_id>.rds;
### mu-FCI and mu-GLIP are taken from there), writes
### <root>/<subset_id>/fullseries-v2.rds, and compares every window graph
### with its method's full-series graph: <root>/summary/drift-per-window.csv,
### drift-summary.csv (mean over windows and subsets) and drift-paired.csv.
### Tie breaking: with constant weights the loss is an integer and several
### Markov equivalence classes can attain the optimum; the solver then returns
### one of them depending on its search path (platform, threads). An edge
### penalty eps = 1 / (2 x number of possible edges) keeps the optimal loss
### (total penalty < 1) and selects, among tied classes, one with the fewest
### edges in the maximal element (the graph the penalty acts on: the maximal
### element without knowledge, the admissible member with knowledge). Classes
### tied in loss and edge count are not resolved.
### fit reads the raw evidence in <root>/<subset_id>/evidence (built with
### beijing-daily-{windows,prepare,evidence}.R, as on the server) and fits, on
### the same evidence and with the settings of the E3 subset run (primary
### profile, 300 s, Seed 1, MIPGap 0): mu-FCI; mu-GLIP as in the paper
### (checked against <subsets_root>/<subset_id>/analysis-selected/graphs.rds);
### mu-GLIP with the tie-breaking penalty; and mu-GLIP with the penalty and the
### knowledge (warm start = mu-FCI without the forbidden edges). Writes
### <root>/<subset_id>/fits-v2.rds (reused if present). summary writes
### per-window.csv, per-subset.csv, summary.csv and paired.csv to
### <root>/summary: the stability measures of beijing-subset-summary.R for
### PC (mu-FCI), GLIP, GLIPTB (tie breaking) and GLIPBK (tie breaking and
### knowledge); paired.csv has GLIPTB - GLIP and GLIPBK - GLIPTB per subset.

# ---- Knowledge ---------------------------------------------------------------

beijing_pollutants <- c("PM2.5", "PM10", "SO2", "NO2", "CO", "O3")
beijing_weather <- c("TEMP", "PRES", "DEWP", "WSPM")

# Forbidden directed edges pollutant -> weather (NULL if none apply).
beijing_knowledge <- function(V) {
  Fb <- matrix(0, length(V), length(V), dimnames = list(V, V))
  Fb[intersect(V, beijing_pollutants), intersect(V, beijing_weather)] <- 1
  if (any(Fb == 1)) Fb else NULL
}

# ---- Tie breaking -------------------------------------------------------------

# Edge penalty below 1 / (number of possible edges): keeps the integer loss.
beijing_tie_penalty <- function(d) 1 / (2 * (d * (d - 1) + d * (d - 1) / 2))

# Number of non-self edges (directed plus unique bidirected).
beijing_n_edges <- function(G) {
  sum(G$M1) - sum(diag(G$M1)) + sum(G$M2[upper.tri(G$M2)])
}

# mu-GLIP with the tie-breaking penalty and optional forbidden directed edges
# (member semantics), validated independently: the loss of the returned
# maximal element is recomputed from its separations, the solver objective
# must equal loss + penalty x edges of the penalized graph, and the member
# must satisfy the knowledge. Certified: the bound rules out a lower loss.
beijing_glip_penalized <- function(pair, V, forbidden, solver_args, cache_dir, case_id,
                                   alpha = .01) {
  eps <- beijing_tie_penalty(length(V))
  tmp <- utils::capture.output(fit <- dmg_optim(pair$decisions,
    d = length(V), max_size = length(V) - 2L, V = V,
    trafo = function(p) as.numeric(p <= alpha), warmstart = pair$pc,
    cache = TRUE, cache_dir = cache_dir, gurobi_args = solver_args,
    weight_type = "const", forbidden = forbidden, edge_penalty = eps,
    knowledge_target = "member"
  ))
  sol <- attr(fit, "optim")
  if (is.null(fit$M1)) stop("No incumbent: ", case_id)
  plain <- function(G) dmg_metric_graph(list(M1 = round(unclass(G)$M1),
                                             M2 = round(unclass(G)$M2)), V)
  G <- plain(fit)
  member <- if (is.null(attr(fit, "knowledge_member"))) G else
    plain(attr(fit, "knowledge_member"))
  if (!is.null(forbidden) && any(member$M1[forbidden == 1] != 0)) {
    stop("Member violates the knowledge: ", case_id)
  }
  bank <- dmg_pair_bank(G)
  if (dmg_separation_distance(bank, dmg_pair_bank(member))$count != 0L) {
    stop("Maximal element differs in separations from the member: ", case_id)
  }
  loss <- dmg_pair_loss(bank, pair$decisions, alpha)
  edges <- beijing_n_edges(member)
  if (abs(loss + eps * edges - sol$objval) > 1e-5) stop("Objective mismatch: ", case_id)
  e_max <- length(V) * (length(V) - 1) * 3 / 2
  has_bound <- length(sol$objbound) == 1L && is.finite(sol$objbound)
  list(
    graph = G, member = member, loss = loss, edges = edges, status = sol$status,
    certified = has_bound && ceiling(sol$objbound - eps * e_max - 1e-5) >= loss &&
      sol$objval - sol$objbound <= 1e-6,
    runtime = sol$runtime
  )
}

# ---- Fit ---------------------------------------------------------------------

beijing_knowledge_fit <- function(subsets_csv, root, subset_id,
                                  subsets_root = "inst/results/final-20261021/beijing-subsets",
                                  threads = 1L) {
  subsets <- read.csv(subsets_csv, stringsAsFactors = FALSE)
  if (!subset_id %in% subsets$subset_id) stop("Unknown subset: ", subset_id)
  V <- strsplit(subsets$vars[subsets$subset_id == subset_id], ",", fixed = TRUE)[[1L]]
  target <- file.path(root, subset_id, "fits-v2.rds")
  if (file.exists(target)) {
    cat(subset_id, "saved\n")
    return(invisible(readRDS(target)))
  }
  ev_dir <- file.path(root, subset_id, "evidence")
  files <- list.files(ev_dir, "^years[12]_.*\\.rds$", full.names = TRUE)
  if (length(files) != 62L) stop("Expected 62 evidence windows in ", ev_dir)
  saved <- readRDS(file.path(subsets_root, subset_id, "analysis-selected", "graphs.rds"))
  Fb <- beijing_knowledge(V)
  solver_args <- list(TimeLimit = 300, Threads = as.integer(threads), Seed = 1L,
                      MIPGap = 0, MIPGapAbs = 0)
  cache_dir <- file.path(root, "constraint-cache")
  plain <- function(G) {
    G <- dmg_metric_graph(list(M1 = round(unclass(G)$M1), M2 = round(unclass(G)$M2)), V)
    G
  }
  same <- function(A, B) {
    !is.null(A) && !is.null(B) &&
      identical(unname(A$M1 * 1), unname(B$M1 * 1)) &&
      identical(unname(A$M2 * 1), unname(B$M2 * 1))
  }

  rows <- lapply(files, function(f) {
    ev <- readRDS(f)
    if (!identical(ev$V, V)) stop("Evidence has other processes: ", f)
    wid <- ev$window$window_id
    case_id <- paste0(wid, "_primary")
    pair <- dmg_prepare_pair(ev$tests, V, alpha = .01, adjustment = "none")
    free <- dmg_solve_pair(pair, solver_args = solver_args, cache_dir = cache_dir,
                           objective = "unit_mismatch")
    if (!free$paired_complete) stop("Unconstrained fit failed: ", case_id)
    pc <- plain(pair$pc)
    glip <- plain(free$glip)
    ref <- saved[[case_id]]
    out <- list(
      case_id = case_id, window = ev$window,
      pc = pc, glip = glip,
      pc_matches_saved = same(pc, plain(ref$PC)),
      glip_matches_saved = same(glip, plain(ref$GLIP)),
      pc_loss = free$pc_loss, glip_loss = free$glip_loss,
      glip_status = free$solver$status,
      glip_certified = isTRUE(free$solver$certified_unit_optimal),
      glip_runtime = free$solver$runtime
    )
    tb <- beijing_glip_penalized(pair, V, NULL, solver_args, cache_dir, case_id)
    if (abs(tb$loss - free$glip_loss) > 1e-5 && isTRUE(free$solver$certified_unit_optimal)) {
      stop("Tie breaking changed the optimal loss: ", case_id)
    }
    bk <- if (is.null(Fb)) {
      c(tb, list(status = "NO_KNOWLEDGE"))
    } else {
      beijing_glip_penalized(pair, V, Fb, solver_args, cache_dir, case_id)
    }
    if (bk$loss + 1e-5 < tb$loss && isTRUE(tb$certified)) {
      stop("Constrained loss below the certified optimum: ", case_id)
    }
    c(out, list(
      tb = tb$graph, tb_loss = tb$loss, tb_edges = tb$edges, tb_status = tb$status,
      tb_certified = tb$certified, tb_runtime = tb$runtime,
      bk = bk$graph, bk_member = bk$member, bk_loss = bk$loss, bk_status = bk$status,
      bk_certified = bk$certified, bk_runtime = bk$runtime
    ))
  })
  names(rows) <- vapply(rows, `[[`, "", "case_id")
  result <- list(subset_id = subset_id, V = V, knowledge = Fb, windows = rows,
                 settings = c(solver_args, list(alpha = .01, objective = "unit_mismatch",
                                                knowledge_target = "member",
                                                edge_penalty = beijing_tie_penalty(length(V)))))
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, paste0(target, ".tmp"))
  if (!file.rename(paste0(target, ".tmp"), target)) stop("Could not save fits")
  ok <- vapply(rows, function(r) r$pc_matches_saved && r$glip_matches_saved, TRUE)
  cat(subset_id, "windows", length(rows), "| reproduce saved run", sum(ok),
      "| tie breaking changes graph",
      sum(!vapply(rows, function(r) identical(r$tb, r$glip), TRUE)),
      "| knowledge changes graph",
      sum(!vapply(rows, function(r) identical(r$bk, r$tb), TRUE)), "\n")
  invisible(result)
}

# ---- Summary -----------------------------------------------------------------

beijing_knowledge_summary <- function(subsets_csv, root,
                                      subsets_root = "inst/results/final-20261021/beijing-subsets") {
  subsets <- read.csv(subsets_csv, stringsAsFactors = FALSE)
  out_dir <- file.path(root, "summary")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  n_edges <- function(G) sum(G$M1) - sum(diag(G$M1)) + sum(G$M2[upper.tri(G$M2)])
  windows <- list()
  measures <- list()
  for (sid in subsets$subset_id) {
    path <- file.path(root, sid, "fits-v2.rds")
    if (!file.exists(path)) next
    fits <- readRDS(path)
    V <- fits$V
    cov <- read.csv(file.path(subsets_root, sid, "analysis-selected", "coverage.csv"),
                    stringsAsFactors = FALSE)
    cov <- cov[cov$profile == "primary", ]
    plan <- data.frame(
      case_id = cov$case_id, window_id = cov$window_id, role = cov$role,
      profile = "primary", alpha = .01, objective = "unit_mismatch",
      start_date = cov$start_date, end_date = cov$end_date,
      seconds = 300, threads = 1L, stringsAsFactors = FALSE
    )
    if (!setequal(plan$case_id, names(fits$windows))) stop("Windows differ: ", sid)
    graphs <- lapply(fits$windows[plan$case_id], function(w) {
      list(PC = w$pc, GLIP = w$glip, GLIPTB = w$tb, GLIPBK = w$bk)
    })
    names(graphs) <- plan$case_id
    st <- beijing_stability_summary(plan, graphs, methods = c("PC", "GLIP", "GLIPTB", "GLIPBK"), V = V)
    # Same measures as beijing-subset-summary.R (via its helper).
    sub_dir <- file.path(root, sid, "analysis")
    dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
    write.csv(st$edge_persistence, file.path(sub_dir, "edge_persistence.csv"), row.names = FALSE)
    write.csv(st$chronological_changes, file.path(sub_dir, "chronological_changes.csv"),
              row.names = FALSE)
    link <- file.path(root, sid, c("analysis-lpcmci", "analysis-selected"))
    for (l in link) if (!file.exists(l)) file.symlink("analysis", l)
    m <- subset_measures(file.path(root, sid))$measures
    measures[[sid]] <- cbind(subset_id = sid, vars = paste(V, collapse = ","),
                             has_knowledge = !is.null(fits$knowledge), m)
    windows[[sid]] <- do.call(rbind, lapply(fits$windows, function(w) {
      sep <- function(A, B) dmg_separation_distance(dmg_pair_bank(A), dmg_pair_bank(B))$fraction
      data.frame(
        subset_id = sid, vars = paste(V, collapse = ","),
        has_knowledge = !is.null(fits$knowledge),
        case_id = w$case_id, role = plan$role[plan$case_id == w$case_id],
        reproduces_saved = w$pc_matches_saved && w$glip_matches_saved,
        pc_loss = w$pc_loss, glip_loss = w$glip_loss, tb_loss = w$tb_loss,
        bk_loss = w$bk_loss,
        glip_certified = w$glip_certified, tb_certified = w$tb_certified,
        bk_certified = w$bk_certified,
        tb_runtime = w$tb_runtime, bk_runtime = w$bk_runtime,
        tb_changed = !identical(w$tb, w$glip), bk_changed = !identical(w$bk, w$tb),
        shd_tb_glip = dmg_shd_components(w$tb, w$glip)$total,
        sep_tb_glip = sep(w$tb, w$glip),
        shd_bk_tb = dmg_shd_components(w$bk, w$tb)$total,
        sep_bk_tb = sep(w$bk, w$tb),
        edges_pc = n_edges(w$pc), edges_glip = n_edges(w$glip),
        edges_tb = n_edges(w$tb), edges_bk = n_edges(w$bk),
        stringsAsFactors = FALSE
      )
    }))
  }
  if (!length(measures)) stop("No subset has fits")
  per <- do.call(rbind, measures)
  win <- do.call(rbind, windows)
  rownames(per) <- rownames(win) <- NULL
  vars <- c("stable_share", "graph_distance", "sep", "unchanged")
  summary <- do.call(rbind, lapply(
    split(per, list(per$role, per$method, per$has_knowledge), drop = TRUE),
    function(z) {
      o <- data.frame(role = z$role[1], method = z$method[1],
                      has_knowledge = z$has_knowledge[1], subsets = nrow(z))
      for (v in vars) {
        x <- z[[v]][!is.na(z[[v]])]
        o[[paste0(v, "_mean")]] <- if (length(x)) mean(x) else NA_real_
        o[[paste0(v, "_se")]] <- if (length(x) > 1) sd(x) / sqrt(length(x)) else NA_real_
      }
      o
    }))
  # Paired over subsets: tie breaking (GLIPTB - GLIP) and knowledge
  # (GLIPBK - GLIPTB).
  contrast <- function(m1, m0, label) {
    wide <- merge(per[per$method == m1, c("subset_id", "has_knowledge", "role", vars)],
                  per[per$method == m0, c("subset_id", "role", vars)],
                  by = c("subset_id", "role"), suffixes = c("_1", "_0"))
    do.call(rbind, lapply(split(wide, list(wide$role, wide$has_knowledge), drop = TRUE),
      function(z) {
        o <- data.frame(contrast = label, role = z$role[1],
                        has_knowledge = z$has_knowledge[1], subsets = nrow(z))
        for (v in vars) {
          dlt <- z[[paste0(v, "_1")]] - z[[paste0(v, "_0")]]
          o[[paste0(v, "_delta")]] <- mean(dlt)
          o[[paste0(v, "_se")]] <- if (nrow(z) > 1) sd(dlt) / sqrt(nrow(z)) else NA_real_
          o[[paste0(v, "_higher")]] <- sum(dlt > 1e-12)
          o[[paste0(v, "_equal")]] <- sum(abs(dlt) <= 1e-12)
          o[[paste0(v, "_lower")]] <- sum(dlt < -1e-12)
        }
        o
      }))
  }
  paired <- rbind(contrast("GLIPTB", "GLIP", "tie breaking"),
                  contrast("GLIPBK", "GLIPTB", "knowledge"))
  rownames(summary) <- rownames(paired) <- NULL
  write.csv(win, file.path(out_dir, "per-window.csv"), row.names = FALSE)
  write.csv(per, file.path(out_dir, "per-subset.csv"), row.names = FALSE)
  write.csv(summary, file.path(out_dir, "summary.csv"), row.names = FALSE)
  write.csv(paired, file.path(out_dir, "paired.csv"), row.names = FALSE)
  print(summary, digits = 3, row.names = FALSE)
  print(paired, digits = 3, row.names = FALSE)
  invisible(list(windows = win, per = per, summary = summary, paired = paired))
}

# ---- Drift to the full-series graph -------------------------------------------

beijing_knowledge_fullseries <- function(subsets_csv, root,
                                         fullseries_dir = "inst/results/final-20261021/beijing-subsets-fullseries") {
  subsets <- read.csv(subsets_csv, stringsAsFactors = FALSE)
  solver_args <- list(TimeLimit = 300, Threads = 1L, Seed = 1L, MIPGap = 0, MIPGapAbs = 0)
  cache_dir <- file.path(root, "constraint-cache")
  rows <- list()
  for (sid in subsets$subset_id) {
    fits_path <- file.path(root, sid, "fits-v2.rds")
    if (!file.exists(fits_path)) next
    target <- file.path(root, sid, "fullseries-v2.rds")
    if (file.exists(target)) {
      fs <- readRDS(target)
    } else {
      full <- readRDS(file.path(fullseries_dir, paste0(sid, ".rds")))
      V <- full$V
      plain <- function(G) dmg_metric_graph(list(M1 = round(G$M1), M2 = round(G$M2)), V)
      pair <- dmg_prepare_pair(full$tests, V, alpha = .01, adjustment = "none")
      if (!identical(unname(plain(pair$pc)$M1), unname(plain(full$graphs$PC)$M1)) ||
          !identical(unname(plain(pair$pc)$M2), unname(plain(full$graphs$PC)$M2))) {
        stop("Full-series mu-FCI does not reproduce: ", sid)
      }
      tb <- beijing_glip_penalized(pair, V, NULL, solver_args, cache_dir, sid)
      if (tb$loss != full$glip_loss) stop("Tie breaking changed the full-series loss: ", sid)
      Fb <- beijing_knowledge(V)
      bk <- if (is.null(Fb)) tb else
        beijing_glip_penalized(pair, V, Fb, solver_args, cache_dir, sid)
      fs <- list(subset_id = sid, V = V,
                 graphs = list(PC = plain(full$graphs$PC), GLIP = plain(full$graphs$GLIP),
                               GLIPTB = tb$graph, GLIPBK = bk$graph),
                 loss = c(GLIP = full$glip_loss, GLIPTB = tb$loss, GLIPBK = bk$loss),
                 certified = c(GLIPTB = tb$certified, GLIPBK = bk$certified))
      saveRDS(fs, target)
    }
    fits <- readRDS(fits_path)
    V <- fs$V
    ref_bank <- lapply(fs$graphs, dmg_pair_bank)
    key <- c(PC = "pc", GLIP = "glip", GLIPTB = "tb", GLIPBK = "bk")
    for (w in fits$windows) {
      for (m in names(key)) {
        G <- w[[key[[m]]]]
        rows[[length(rows) + 1L]] <- data.frame(
          subset_id = sid, has_knowledge = !is.null(fits$knowledge),
          case_id = w$case_id, window_id = w$window$window_id,
          role = if (w$window$calendar_years == 1) "primary" else "sensitivity",
          start_date = as.character(w$window$start_date), method = m,
          shd = dmg_shd_components(G, fs$graphs[[m]])$total,
          sep = dmg_separation_distance(dmg_pair_bank(G), ref_bank[[m]])$fraction,
          edges_window = beijing_n_edges(G), edges_full = beijing_n_edges(fs$graphs[[m]]),
          stringsAsFactors = FALSE
        )
      }
    }
    cat(sid, "drift done\n")
  }
  d <- do.call(rbind, rows)
  out_dir <- file.path(root, "summary")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  # Mean over windows per subset, then mean and SE over subsets.
  per <- aggregate(cbind(shd, sep, edges_window, edges_full) ~ subset_id + has_knowledge +
                     role + method, d, mean)
  summ <- do.call(rbind, lapply(split(per, list(per$role, per$method), drop = TRUE), function(z) {
    data.frame(role = z$role[1], method = z$method[1], subsets = nrow(z),
               shd_mean = mean(z$shd), shd_se = sd(z$shd) / sqrt(nrow(z)),
               sep_mean = mean(z$sep), sep_se = sd(z$sep) / sqrt(nrow(z)),
               edges_window = mean(z$edges_window), edges_full = mean(z$edges_full))
  }))
  contrast <- function(m1, m0, label) {
    w <- merge(per[per$method == m1, ], per[per$method == m0, ],
               by = c("subset_id", "has_knowledge", "role"), suffixes = c("_1", "_0"))
    do.call(rbind, lapply(split(w, list(w$role, w$has_knowledge), drop = TRUE), function(z) {
      o <- data.frame(contrast = label, role = z$role[1], has_knowledge = z$has_knowledge[1],
                      subsets = nrow(z))
      for (v in c("shd", "sep")) {
        dl <- z[[paste0(v, "_1")]] - z[[paste0(v, "_0")]]
        o[[paste0(v, "_delta")]] <- mean(dl)
        o[[paste0(v, "_se")]] <- if (nrow(z) > 1) sd(dl) / sqrt(nrow(z)) else NA_real_
        o[[paste0(v, "_higher")]] <- sum(dl > 1e-12)
        o[[paste0(v, "_equal")]] <- sum(abs(dl) <= 1e-12)
        o[[paste0(v, "_lower")]] <- sum(dl < -1e-12)
      }
      o
    }))
  }
  paired <- rbind(contrast("GLIPTB", "GLIP", "tie breaking"),
                  contrast("GLIPBK", "GLIPTB", "knowledge"))
  rownames(summ) <- rownames(paired) <- NULL
  write.csv(d, file.path(out_dir, "drift-per-window.csv"), row.names = FALSE)
  write.csv(summ, file.path(out_dir, "drift-summary.csv"), row.names = FALSE)
  write.csv(paired, file.path(out_dir, "drift-paired.csv"), row.names = FALSE)
  print(summ, digits = 3, row.names = FALSE)
  print(paired, digits = 3, row.names = FALSE)
  invisible(list(windows = d, summary = summ, paired = paired))
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  mode <- args[1L]
  devtools::load_all(quiet = TRUE)
  for (f in c("dmg-evaluation.R", "dmg-test-decisions.R", "dmg-paired-learning.R",
              "beijing-stability-analysis.R")) {
    source(file.path("inst/code", f))
  }
  if (identical(mode, "fit") && length(args) %in% 4:6) {
    beijing_knowledge_fit(
      args[2L], args[3L], args[4L],
      subsets_root = if (length(args) >= 5L) args[5L] else
        "inst/results/final-20261021/beijing-subsets",
      threads = if (length(args) >= 6L) as.integer(args[6L]) else 1L
    )
  } else if (identical(mode, "summary") && length(args) %in% 3:4) {
    source("inst/code/beijing-subset-summary.R")
    beijing_knowledge_summary(
      args[2L], args[3L],
      subsets_root = if (length(args) >= 4L) args[4L] else
        "inst/results/final-20261021/beijing-subsets"
    )
  } else if (identical(mode, "fullseries") && length(args) %in% 3:4) {
    beijing_knowledge_fullseries(
      args[2L], args[3L],
      fullseries_dir = if (length(args) >= 4L) args[4L] else
        "inst/results/final-20261021/beijing-subsets-fullseries"
    )
  } else {
    stop("Usage: fit <subsets_csv> <root> <subset_id> [subsets_root] [threads]",
         " | summary <subsets_csv> <root> [subsets_root]",
         " | fullseries <subsets_csv> <root> [fullseries_dir]")
  }
}
