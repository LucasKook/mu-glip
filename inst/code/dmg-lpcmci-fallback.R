### E2: LPCMCI with fallback graphs for its timed-out runs (read-only).
### An LPCMCI run that reaches its time limit returns no graph. Here such a run
### is scored with a fallback graph instead, so that all three methods are
### compared on all 50 graphs per cell: the mu-FCI graph of the same series
### (also GLIP's start, i.e. GLIP's fallback), the empty DMG (no edges) or the
### complete DMG (all edges). Full learning, one profile (default primary).
### Usage (VAR(1) panel first, then VAR(2), ...):
###   Rscript inst/code/dmg-lpcmci-fallback.R <out_dir> \
###     <var1_analysis> <var1_lpcmci> [<var2_analysis> <var2_lpcmci> ...]
### Optional environment variables:
###   DMG_FALLBACK_X        x axis: lags (default; panel number = lags per
###                         effect), radius (panel_radius of each panel, e.g.
###                         the large-radius panels in increasing order; plotted
###                         against n with one facet column per radius) or n
###                         (one panel; sample size on the x axis)
###   DMG_FALLBACK_PROFILE  profile to score (default primary; e.g. alpha, weight)
### analysis: dmg-selected-results.R output (methods.csv, graphs.rds); lpcmci:
### dmg-lpcmci-analysis.R output (methods.csv). The true graphs are rebuilt from
### the design seeds and checked by rescoring every saved GLIP and mu-FCI graph.
### Writes scores.csv (one row per case, method and fallback), means.csv and
### E2-L3.pdf (pages/ as for dmg-figures.R).

suppressMessages(devtools::load_all(quiet = TRUE))
source("inst/code/dmg-evaluation.R")
source("inst/code/dmg-test-decisions.R")
source("inst/code/dmg-paired-learning.R")
source("inst/code/dmg-fit-case.R")
source("inst/code/dmg-figures.R")

# ---- Helpers -----------------------------------------------------------------

# Empty (self-loops only) and complete DMGs over V.
dmg_empty_graph <- function(V) {
  M <- diag(1, length(V))
  dimnames(M) <- list(V, V)
  list(M1 = M, M2 = M)
}
dmg_complete_graph <- function(V) {
  M <- matrix(1, length(V), length(V), dimnames = list(V, V))
  list(M1 = M, M2 = M)
}

# Target (largest oracle representative and its query bank) of one true graph,
# rebuilt exactly as in dmg-case-preparation.R.
dmg_truth_target <- function(d, M1prob, M2prob, graph_seed) {
  V <- paste0("X", seq_len(d))
  set.seed(graph_seed)
  G <- random_dmg(d, M1prob, M2prob, diag = TRUE, V = V)
  dmg_reference_target(G, V, d - 2L)
}

# SEP, SHD and exact recovery of graph G against a target.
dmg_fallback_score <- function(G, target, d) {
  s <- dmg_target_scores(G, target, d - 2L)
  c(sep = s$sep, shd = s$shd, structural_exact_recovery = as.numeric(s$shd == 0))
}

# Metrics of one saved methods.csv row as numbers (exact recovery is logical).
as_scores <- function(row) {
  c(sep = as.numeric(row$sep), shd = as.numeric(row$shd),
    structural_exact_recovery = as.numeric(as.logical(row$structural_exact_recovery)))
}

# ---- Scores ------------------------------------------------------------------

dmg_lpcmci_fallback <- function(dirs, out_dir, x_axis = "lags", profile = "primary") {
  stopifnot(length(dirs) >= 2L, length(dirs) %% 2L == 0L,
            x_axis %in% c("lags", "radius", "n"))
  panels <- length(dirs) / 2L
  if (x_axis == "n") stopifnot(panels == 1L)
  metrics <- c("sep", "shd", "structural_exact_recovery")
  targets <- new.env()
  target_of <- function(row) {
    key <- paste(row$d, row$M1prob, row$M2prob, row$graph_seed)
    if (is.null(targets[[key]])) {
      targets[[key]] <- dmg_truth_target(row$d, row$M1prob, row$M2prob, row$graph_seed)
    }
    targets[[key]]
  }
  rows <- list()
  checked <- 0L
  for (lags in seq_len(panels)) {
    m <- read.csv(file.path(dirs[2L * lags - 1L], "methods.csv"), stringsAsFactors = FALSE)
    m <- m[m$scope == "full" & m$profile == profile, ]
    panel_x <- if (x_axis == "radius") unique(m$panel_radius) else lags
    stopifnot(length(panel_x) == 1L, !is.na(panel_x))
    graphs <- readRDS(file.path(dirs[2L * lags - 1L], "graphs.rds"))
    lp <- read.csv(file.path(dirs[2L * lags], "methods.csv"), stringsAsFactors = FALSE)
    lp <- lp[lp$method == "LPCMCI", ]
    cases <- unique(m[c("case_id", "d", "n", "M2prob", "M1prob", "graph_id", "graph_seed")])
    stopifnot(!anyDuplicated(cases$case_id), all(m$available), nrow(m) == 2L * nrow(cases))
    for (i in seq_len(nrow(cases))) {
      cs <- cases[i, ]
      target <- target_of(cs)
      V <- paste0("X", seq_len(cs$d))
      base <- data.frame(panel = panel_x, cs[c("case_id", "d", "n", "M2prob", "graph_id")])
      names(base)[1] <- if (x_axis == "n") "lags" else x_axis
      saved <- m[m$case_id == cs$case_id, ]
      # The rebuilt truth must reproduce the saved GLIP and mu-FCI scores.
      for (method in c("GLIP", "PC")) {
        score <- dmg_fallback_score(graphs[[cs$case_id]][[method]], target, cs$d)
        ref <- saved[saved$method == method, ]
        if (abs(score[["sep"]] - ref$sep) > 1e-12 || score[["shd"]] != ref$shd) {
          stop("Rebuilt truth does not reproduce ", method, " in ", cs$case_id)
        }
        checked <- checked + 1L
        rows[[length(rows) + 1L]] <- data.frame(base, method = method, fallback = "none",
          lpcmci_finished = NA, t(score[metrics]))
      }
      l <- lp[lp$case_id == cs$case_id, ]
      stopifnot(nrow(l) == 1L)
      finished <- isTRUE(l$available)
      fallbacks <- list(
        fci = as_scores(saved[saved$method == "PC", ]),
        empty = dmg_fallback_score(dmg_empty_graph(V), target, cs$d),
        complete = dmg_fallback_score(dmg_complete_graph(V), target, cs$d)
      )
      for (fb in names(fallbacks)) {
        score <- if (finished) as_scores(l) else fallbacks[[fb]]
        rows[[length(rows) + 1L]] <- data.frame(base, method = "LPCMCI", fallback = fb,
          lpcmci_finished = finished, t(score))
      }
    }
  }
  scores <- do.call(rbind, rows)
  rownames(scores) <- NULL
  cat("Rebuilt truths reproduce", checked, "saved GLIP/mu-FCI scores\n")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(scores, file.path(out_dir, "scores.csv"), row.names = FALSE)

  # ---- Plots: all 50 graphs per cell, one page per fallback, metric, design --
  fb_title <- c(fci = paste("LPCMCI timeouts scored as the", mu_fci, "graph"),
                empty = "LPCMCI timeouts scored as the empty graph",
                complete = "LPCMCI timeouts scored as the complete graph")
  titles <- c(sep = "separation error", shd = "SHD",
              structural_exact_recovery = "exact graph recovery")
  ylabs <- c(sep = "SEP", shd = "SHD",
             structural_exact_recovery = "Share of graphs recovered exactly")
  out <- list()
  plots <- list()
  xcol <- if (x_axis == "radius") "radius" else "lags"
  groups <- c(xcol, "d", "n", "M2prob")
  for (fb in names(fb_title)) {
    part <- scores[scores$method != "LPCMCI" | scores$fallback == fb, ]
    for (metric in names(titles)) {
      means <- available_means(transform(part, available = TRUE), metric,
                               groups, c("GLIP", "PC", "LPCMCI"))
      means$design <- design_label(means$M2prob)
      means$fallback <- fb
      out[[paste(fb, metric)]] <- means
      done <- aggregate(reformulate(groups, "lpcmci_finished"),
                        part[part$method == "LPCMCI", ], sum)
      done$design <- design_label(done$M2prob)
      # Radius panels: sample size on the x axis, one facet column per radius.
      if (x_axis == "radius") {
        means$r <- paste("r =", sub("^0", "", as.character(means$radius)))
        done$r <- paste("r =", sub("^0", "", as.character(done$radius)))
      }
      x <- c(lags = "lags", radius = "n", n = "n")[[x_axis]]
      xlab <- c(lags = "Lags per effect in the data-generating VAR",
                radius = "Series length n",
                n = "Series length n")[[x_axis]]
      xs <- sort(unique(means[[x]]))
      xscale <- if (x_axis != "lags") {
        scale_x_log10(breaks = xs, labels = function(v) format(v, big.mark = ","))
      } else {
        pad <- if (length(xs) > 1) diff(range(xs)) / 15 else .2
        scale_x_continuous(breaks = xs, limits = range(xs) + c(-pad, pad))
      }
      for (des in unique(means$design)) {
        p <- means_plot(means[means$design == des, ], x,
                        switch(x_axis, n = . ~ d, radius = d ~ r, d ~ n),
                        sprintf("E2 full learning, %s, %s: %s", des,
                                profile_title(profile), titles[[metric]]),
                        xlab, ylabs[[metric]]) +
          xscale +
          geom_text(data = done[done$design == des, ],
                    aes(x = .data[[x]], y = Inf, label = lpcmci_finished), inherit.aes = FALSE,
                    vjust = 1.4, size = 2.6, colour = method_colours[["LPCMCI"]]) +
          labs(subtitle = paste0("All 50 graphs per cell; ", fb_title[[fb]],
                                 " (finished LPCMCI runs of 50 at the top)"))
        plots[[paste(fb, gsub("_", "-", metric),
                     if (des == "fully observed") "full" else "partial", sep = "-")]] <- p
      }
    }
  }
  save_figure(plots, do.call(rbind, out), out_dir, "E2-L3", height = 6.5)
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 3L || length(args) %% 2L != 1L) {
    stop("Usage: <out_dir> <var1_analysis> <var1_lpcmci> [<var2_analysis> <var2_lpcmci> ...]")
  }
  x_axis <- Sys.getenv("DMG_FALLBACK_X", "lags")
  profile <- Sys.getenv("DMG_FALLBACK_PROFILE", "primary")
  dmg_lpcmci_fallback(args[-1L], args[1L], x_axis, profile)
}
