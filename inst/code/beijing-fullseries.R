### Beijing air quality (E3): drift relative to the graph learned on the full
### series. For each variable subset, GLIP, mu-FCI and LPCMCI are fitted once on
### all 1,461 days (same preprocessing, tests and primary profile as the
### windows: constant weights, alpha .01, lags 1-7); each window graph is then
### compared with its method's full-series graph.
### Usage:
###   Rscript inst/code/beijing-fullseries.R fit <subsets_csv> <out_dir> \
###     <subset_id> [lpcmci_seconds] [threads] [data_audit_dir]
###   Rscript inst/code/beijing-fullseries.R compare <subsets_csv> \
###     <subsets_root> <fit_dir> <out_dir>
### fit writes <out_dir>/<subset_id>.rds (saved fits are reused, never
### refitted). compare reads the window graphs of <subsets_root>/<subset_id>
### (analysis-selected/graphs.rds, lpcmci/*/result.rds) and writes
### per-window.csv (graph distance and SEP to the full-series graph and the
### edge counts of both graphs, per subset, window and method), E3-F4.csv (mean
### and SE over subsets per window) and E3-F4.pdf (pages/ as for
### dmg-figures.R; the edges page dashes the full-series mean). A missing graph
### stays missing.

# ---- Fit ---------------------------------------------------------------------

# Fit the three methods on the full series of one subset.
beijing_fullseries_fit <- function(subsets_csv, out_dir, subset_id,
                                   lpcmci_seconds = 300, threads = 4L,
                                   data_dir = "inst/results/beijing-data-audit") {
  subsets <- read.csv(subsets_csv, stringsAsFactors = FALSE)
  if (!subset_id %in% subsets$subset_id) stop("Unknown subset: ", subset_id)
  V <- strsplit(subsets$vars[subsets$subset_id == subset_id], ",", fixed = TRUE)[[1L]]
  target <- file.path(out_dir, paste0(subset_id, ".rds"))
  if (file.exists(target)) {
    saved <- readRDS(target)
    if (!identical(saved$V, V)) stop("Saved fit has other processes")
    cat(subset_id, "saved\n")
    return(invisible(saved))
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # Preprocess the whole series as one window.
  daily <- read.csv(file.path(data_dir, "daily.csv"), check.names = FALSE)
  counts <- read.csv(file.path(data_dir, "counts.csv"), check.names = FALSE)
  prepared <- beijing_prepare_daily(daily, counts, min_hours = 1L, max_gap_days = 3L,
                                    log_pollutants = TRUE, vars = V)
  if (!prepared$complete) stop("Full series incomplete after interpolation")
  data <- prepared$data

  # Shared raw evidence, as for the windows.
  tests <- learn_dmg(data[V],
    lags = 1:7, max_size = 2L, test = "arima",
    window_size = nrow(data), type = "disjoint", parallel = FALSE,
    p.adjust.method = "none", alpha = .01,
    test_args = list(sample_split = FALSE, regression = "lrm"),
    take_diff = "none", return_tests_only = TRUE
  )

  # mu-FCI and GLIP (primary profile, warm start from mu-FCI).
  pair <- dmg_prepare_pair(tests, V, alpha = .01, adjustment = "none")
  fit <- dmg_solve_pair(
    pair,
    solver_args = list(TimeLimit = 300, Threads = as.integer(threads), Seed = 1L,
                       MIPGap = 0, MIPGapAbs = 0),
    cache_dir = file.path(out_dir, "constraint-cache"),
    objective = "unit_mismatch"
  )

  # LPCMCI with tau_max = largest test lag.
  lp <- lpcmci_dmg_learn(data[V], tau_max = 7, alpha = .01, time_limit = lpcmci_seconds)

  result <- list(
    subset_id = subset_id, V = V, n_days = nrow(data),
    imputed_cells = sum(prepared$audit$imputed),
    tests = tests,
    graphs = list(PC = pair$pc, GLIP = fit$glip, LPCMCI = lp$graph),
    pc_loss = fit$pc_loss, glip_loss = fit$glip_loss, solver = fit$solver,
    failure = fit$failure,
    lpcmci = lp[c("status", "runtime", "time_limit", "tigramite_version")],
    settings = list(alpha = .01, objective = "unit_mismatch", lags = 1:7,
                    TimeLimit = 300, Threads = as.integer(threads), Seed = 1L)
  )
  saveRDS(result, paste0(target, ".tmp"))
  if (!file.rename(paste0(target, ".tmp"), target)) stop("Could not save fit")
  cat(subset_id, "GLIP", fit$solver$status, "LPCMCI", lp$status,
      sprintf("%.0f s", lp$runtime), "\n")
  invisible(result)
}

# ---- Compare -----------------------------------------------------------------

# Graph distance and SEP of every window graph to its method's full-series
# graph, per subset; mean and SE over subsets per window; E3-F4.
beijing_fullseries_compare <- function(subsets_csv, root, fit_dir, out_dir) {
  subsets <- read.csv(subsets_csv, stringsAsFactors = FALSE)
  methods <- c("GLIP", "PC", "LPCMCI")
  rows <- list()
  for (sid in subsets$subset_id) {
    fit_path <- file.path(fit_dir, paste0(sid, ".rds"))
    dir <- file.path(root, sid)
    if (!file.exists(fit_path) || !dir.exists(dir)) next
    full <- readRDS(fit_path)
    V <- full$V
    cov <- read.csv(file.path(dir, "analysis-selected", "coverage.csv"),
                    stringsAsFactors = FALSE)
    cov <- cov[cov$profile == "primary", ]
    graphs <- readRDS(file.path(dir, "analysis-selected", "graphs.rds"))
    clean <- function(G) if (is.null(G)) NULL else dmg_metric_graph(G, V)
    # Edges: off-diagonal directed plus unique bidirected.
    n_edges <- function(G) sum(G$M1) - sum(diag(G$M1)) + sum(G$M2[upper.tri(G$M2)])
    ref <- lapply(full$graphs[methods], clean)
    ref_bank <- lapply(ref, function(G) if (is.null(G)) NULL else dmg_pair_bank(G, 2L))
    for (i in seq_len(nrow(cov))) {
      w <- cov[i, ]
      window <- list(GLIP = graphs[[w$case_id]]$GLIP, PC = graphs[[w$case_id]]$PC,
                     LPCMCI = NULL)
      if (w$role == "primary") {
        lp <- file.path(dir, "lpcmci", paste0(w$window_id, "_alpha0.01"), "result.rds")
        if (file.exists(lp)) window$LPCMCI <- readRDS(lp)$fit$graph
      }
      for (m in methods) {
        if (m == "LPCMCI" && w$role != "primary") next
        G <- clean(window[[m]])
        ok <- !is.null(G) && !is.null(ref[[m]])
        rows[[length(rows) + 1L]] <- data.frame(
          subset_id = sid, window_id = w$window_id, role = w$role,
          start_date = as.Date(w$start_date), end_date = as.Date(w$end_date),
          method = m, available = ok,
          edges = if (ok) n_edges(G) else NA_real_,
          full_edges = if (ok) n_edges(ref[[m]]) else NA_real_,
          graph_distance = if (ok) dmg_shd_components(G, ref[[m]])$total else NA_real_,
          sep = if (ok) {
            dmg_separation_distance(dmg_pair_bank(G, 2L), ref_bank[[m]])$fraction
          } else NA_real_
        )
      }
    }
  }
  if (!length(rows)) stop("No subset has a full-series fit and window results")
  per <- do.call(rbind, rows)
  per$mid_date <- per$start_date + as.integer((per$end_date - per$start_date) / 2)
  over <- do.call(rbind, lapply(
    split(per, list(per$window_id, per$method), drop = TRUE),
    function(z) {
      z <- z[z$available, ]
      if (!nrow(z)) return(NULL)
      se <- function(x) if (length(x) > 1L) sd(x) / sqrt(length(x)) else NA_real_
      data.frame(z[1L, c("window_id", "role", "start_date", "end_date", "mid_date",
                         "method")],
                 subsets = nrow(z),
                 edges_mean = mean(z$edges), edges_se = se(z$edges),
                 full_edges_mean = mean(z$full_edges),
                 graph_distance_mean = mean(z$graph_distance),
                 graph_distance_se = se(z$graph_distance),
                 sep_mean = mean(z$sep), sep_se = se(z$sep))
    }))
  over <- over[order(over$method, over$role, over$start_date), ]
  rownames(over) <- NULL
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(per, file.path(out_dir, "per-window.csv"), row.names = FALSE)

  # ---- Figures ---------------------------------------------------------------
  role_lab <- c(primary = "one-year windows (primary)",
                sensitivity = "two-year windows (sensitivity)")
  over$role_lab <- factor(role_lab[over$role], levels = role_lab)
  over$method <- factor(over$method, levels = methods)
  n_sub <- length(unique(per$subset_id[per$available]))
  n_lp <- length(unique(per$subset_id[per$available & per$method == "LPCMCI"]))
  n_note <- if (n_lp < n_sub) sprintf(" (LPCMCI: %d with a full-series graph)", n_lp) else ""
  page <- function(v, title, ylab) {
    m <- paste0(v, "_mean")
    s <- paste0(v, "_se")
    ggplot(over, aes(mid_date, .data[[m]], colour = method, fill = method)) +
      geom_ribbon(aes(ymin = .data[[m]] - 1.96 * .data[[s]],
                      ymax = .data[[m]] + 1.96 * .data[[s]]),
                  alpha = .15, colour = NA) +
      geom_line(linewidth = .6) +
      geom_point(aes(shape = method), size = 1.3) +
      facet_wrap(~role_lab) + method_scales() +
      scale_fill_manual(values = method_colours, labels = method_labels, name = NULL) +
      scale_x_date(date_breaks = "6 months", date_labels = "%Y-%m") +
      dmg_theme() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(title = title,
           subtitle = sprintf(paste0("Mean over %d variable subsets%s\n",
                                     "Band: +-1.96 SE over subsets (descriptive); const., alpha .01"),
                              n_sub, n_note),
           x = "Window centre", y = ylab)
  }
  # Second version: one thin transparent line per subset behind the mean, either
  # all methods together or one row per method.
  per_plot <- per[per$available, ]
  per_plot$role_lab <- factor(role_lab[per_plot$role], levels = role_lab)
  per_plot$method <- factor(per_plot$method, levels = methods)
  per_plot$line <- paste(per_plot$subset_id, per_plot$method)
  lines <- function(v, title, ylab, by_method) {
    m <- paste0(v, "_mean")
    p <- ggplot(over, aes(mid_date, .data[[m]], colour = method)) +
      geom_line(data = per_plot, aes(y = .data[[v]], group = line),
                linewidth = .25, alpha = if (by_method) .25 else .12) +
      geom_line(linewidth = .9) +
      method_scales() +
      scale_x_date(date_breaks = "6 months", date_labels = "%Y-%m") +
      dmg_theme() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(title = title,
           subtitle = sprintf(paste0("Thin lines: %d variable subsets%s\n",
                                     "Thick line: mean; const., alpha .01"), n_sub, n_note),
           x = "Window centre", y = ylab)
    if (by_method) {
      p + facet_grid(method ~ role_lab, labeller = labeller(method = c(
        GLIP = "GLIP", PC = "µ-FCI", LPCMCI = "LPCMCI"))) +
        theme(legend.position = "none")
    } else {
      p + facet_wrap(~role_lab)
    }
  }
  distance_title <- "E3: graph distance to the graph learned on the full series"
  sep_title <- "E3: separation disagreement with the graph learned on the full series"
  distance_lab <- "Graph distance (SHD)"
  sep_lab <- paste0("Share of ", "µ", "-separation queries that differ")
  plots <- list(
    distance = page("graph_distance", distance_title, "Mean graph distance (SHD)"),
    sep = page("sep", sep_title, paste0("Mean share of ", "\u00b5", "-separation queries that differ")),
    `distance-subsets` = lines("graph_distance", distance_title, distance_lab, FALSE),
    `sep-subsets` = lines("sep", sep_title, sep_lab, FALSE),
    `distance-subsets-by-method` = lines("graph_distance", distance_title, distance_lab, TRUE),
    `sep-subsets-by-method` = lines("sep", sep_title, sep_lab, TRUE),
    edges = page("edges", "E3: number of edges of the window graphs",
                 "Mean number of edges") +
      geom_line(aes(y = full_edges_mean), linetype = "dashed", linewidth = .4) +
      labs(caption = "Dashed: mean number of edges of the full-series graphs")
  )
  save_figure(plots, over[setdiff(names(over), "role_lab")], out_dir, "E3-F4",
              height = 5)
  invisible(list(per = per, over = over))
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  mode <- args[1L] # fit or compare
  devtools::load_all(quiet = TRUE)
  for (f in c("beijing-daily-windows.R", "beijing-daily-preprocess.R",
              "dmg-evaluation.R", "dmg-test-decisions.R", "dmg-paired-learning.R")) {
    source(file.path("inst/code", f))
  }
  if (identical(mode, "fit") && length(args) %in% 4:7) {
    beijing_fullseries_fit(
      args[2L], args[3L], args[4L],
      lpcmci_seconds = if (length(args) >= 5L) as.numeric(args[5L]) else 300,
      threads = if (length(args) >= 6L) as.integer(args[6L]) else 4L,
      data_dir = if (length(args) >= 7L) args[7L] else "inst/results/beijing-data-audit"
    )
  } else if (identical(mode, "compare") && length(args) == 5L) {
    library("ggplot2")
    source("inst/code/dmg-figures.R")
    beijing_fullseries_compare(args[2L], args[3L], args[4L], args[5L])
  } else {
    stop("Usage: fit <subsets_csv> <out_dir> <subset_id> [lpcmci_seconds] [threads] [data_audit_dir]",
         " | compare <subsets_csv> <subsets_root> <fit_dir> <out_dir>")
  }
}
