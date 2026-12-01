### Figures for the E1-E3 reports, from the audited analysis outputs (read-only).
### Usage:
###   Rscript inst/code/dmg-figures.R e1 <analysis_dir> <out_dir>
###   Rscript inst/code/dmg-figures.R e2 <analysis_dir> <lpcmci_dir> <data_root> <out_dir>
###   Rscript inst/code/dmg-figures.R e3 <analysis_dir> <lpcmci_dir> <out_dir>
###   Rscript inst/code/dmg-figures.R lags <var1_analysis> <var1_lpcmci> \
###     <var2_analysis> <var2_lpcmci> [... <varP_analysis> <varP_lpcmci>] <out_dir>
### analysis_dir holds methods.csv and coverage.csv (dmg-selected-results.R;
### the 60 s analysis also works), lpcmci_dir the output of
### dmg-lpcmci-analysis.R. Each figure is a PDF (one page per design/profile)
### plus a CSV with the plotted numbers. Method means use only cases where all
### compared methods have a result; bars are +-1.96 standard errors across
### graphs (E1, E2). Missing results are never filled.

library("ggplot2")

# ---- Helpers -----------------------------------------------------------------

# Fixed method colours and shapes (validated categorical palette; shapes keep
# methods distinguishable without colour).
method_colours <- c(GLIP = "#2a78d6", PC = "#eb6834", LPCMCI = "#1baf7a")
method_shapes <- c(GLIP = 16, PC = 17, LPCMCI = 15)

# Plain theme with recessive grid and neutral text.
dmg_theme <- function() {
  theme_minimal(base_size = 10) +
    theme(
      text = element_text(colour = "#0b0b0b"),
      axis.text = element_text(colour = "#52514e"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#e6e5e1", linewidth = 0.3),
      strip.text = element_text(face = "bold"),
      legend.position = "top"
    )
}

# Printed method names: "PC" is the mu-separation FCI variant, shown as mu-FCI
# (plotmath in legends; the Latin-1 micro sign in plain text, which the pdf
# device can encode).
method_labels <- c(GLIP = "GLIP", PC = expression(mu * "-FCI"), LPCMCI = "LPCMCI")
mu_fci <- "\u00b5-FCI"

# Background bands for edge persistence: green where an edge is stable (in at
# most 10% or at least 90% of the windows), red where it is not.
stability_bands <- function() {
  list(
    annotate("rect", xmin = -Inf, xmax = .1, ymin = -Inf, ymax = Inf,
             fill = "#1baf7a", alpha = .12),
    annotate("rect", xmin = .9, xmax = Inf, ymin = -Inf, ymax = Inf,
             fill = "#1baf7a", alpha = .12),
    annotate("rect", xmin = .1, xmax = .9, ymin = -Inf, ymax = Inf,
             fill = "#d6453d", alpha = .08)
  )
}

# Colour/shape scales for the methods present in the data.
method_scales <- function() {
  list(
    scale_colour_manual(values = method_colours, labels = method_labels, name = NULL),
    scale_shape_manual(values = method_shapes, labels = method_labels, name = NULL)
  )
}

# Mean, standard error and number of cases of one metric per group, using only cases
# (identified by `unit`) where every method in `methods` has a value.
matched_means <- function(rows, metric, groups, methods, unit = "case_id") {
  rows <- rows[rows$method %in% methods & rows$available & !is.na(rows[[metric]]), ]
  complete <- names(which(table(rows[[unit]]) == length(methods)))
  rows <- rows[rows[[unit]] %in% complete, ]
  if (!nrow(rows)) return(NULL)
  keys <- c(groups, "method")
  out <- aggregate(rows[[metric]], rows[keys], function(x) {
    c(mean = mean(x), se = if (length(x) > 1) sd(x) / sqrt(length(x)) else NA,
      cases = length(x))
  })
  out <- cbind(out[keys], as.data.frame(out$x))
  out$metric <- metric
  out
}

# Write a multi-page PDF (one ggplot per page), each page also as its own PDF
# named <id>-<page name>.pdf (for the reports), and the plotted numbers.
save_figure <- function(plots, data, out_dir, id, width = 7.5, height = 5) {
  dir.create(file.path(out_dir, "pages"), recursive = TRUE, showWarnings = FALSE)
  stopifnot(length(names(plots)) == length(plots), !anyDuplicated(names(plots)))
  pdf(file.path(out_dir, paste0(id, ".pdf")), width = width, height = height)
  for (p in plots) print(p)
  invisible(dev.off())
  for (page in names(plots)) {
    pdf(file.path(out_dir, "pages", paste0(id, "-", page, ".pdf")),
        width = width, height = height)
    print(plots[[page]])
    invisible(dev.off())
  }
  write.csv(data, file.path(out_dir, paste0(id, ".csv")), row.names = FALSE)
  cat(id, ":", length(plots), "page(s)\n")
}

# Mean, standard error and number of cases of one metric per group and method,
# over every available result (no matching across methods).
available_means <- function(rows, metric, groups, methods) {
  rows <- rows[rows$method %in% methods & rows$available & !is.na(rows[[metric]]), ]
  if (!nrow(rows)) return(NULL)
  keys <- c(groups, "method")
  out <- aggregate(rows[[metric]], rows[keys], function(x) {
    c(mean = mean(x), se = if (length(x) > 1) sd(x) / sqrt(length(x)) else NA,
      cases = length(x))
  })
  out <- cbind(out[keys], as.data.frame(out$x))
  out$metric <- metric
  out
}

# Line chart of method means with +-1.96 SE bars against `x`, faceted.
means_plot <- function(d, x, facets, title, xlab, ylab, log_x = FALSE) {
  d$lower <- d$mean - 1.96 * d$se
  d$upper <- d$mean + 1.96 * d$se
  p <- ggplot(d, aes(.data[[x]], mean, colour = method, shape = method,
                     group = method)) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = 0.4,
                  na.rm = TRUE) +
    facet_grid(facets, scales = "free_y",
               labeller = labeller(d = label_d, n = label_n, regime = label_regime)) +
    method_scales() + dmg_theme() +
    labs(title = title, x = xlab, y = ylab)
  if (log_x) p <- p + scale_x_log10(breaks = sort(unique(d[[x]])))
  p
}

# Facet labels for the dimension and the E1 corruption regime.
label_d <- function(d) paste("d =", d)
label_n <- function(n) paste("n =", format(as.numeric(n), big.mark = ",", trim = TRUE))
label_regime <- function(regime) {
  c(fn = "false negatives", fp = "false positives", mixed = "mixed")[regime]
}

# Readable labels for designs and profiles.
design_label <- function(M2prob) {
  # The sparse latent panels (bidirected probability other than .3) say so.
  ifelse(M2prob == 0, "fully observed",
         ifelse(abs(M2prob - .3) < 1e-9, "partially observed",
                paste0("partially observed (bidirected ", sub("^0", "", M2prob), ")")))
}

# Profile names as shown in facet strips.
profile_labels <- c(
  primary = "constant weights, alpha .01 (primary)",
  threshold = "constant weights, alpha .001",
  alpha = "constant weights, alpha .001",
  weight = "log weights, alpha .01"
)
profile_label <- function(profile) {
  label <- ifelse(profile %in% names(profile_labels), profile_labels[profile], profile)
  # Primary profile first, then the sensitivity profiles.
  factor(label, levels = unique(c(profile_labels, sort(unique(label)))))
}

# Short profile names for plot titles.
profile_short <- c(primary = "const., alpha .01", threshold = "const., alpha .001",
                   alpha = "const., alpha .001", weight = "log, alpha .01")
profile_title <- function(profile) {
  ifelse(profile %in% names(profile_short), profile_short[profile], profile)
}

# ---- E1: oracle corruption ---------------------------------------------------

# F1: recovery (SEP, SHD) against corruption rate, per regime and dimension.
# F2: share of fits not certified optimal at their final time limit (300 s
#     for full learning), and share without a final fit.
dmg_figures_e1 <- function(analysis_dir, out_dir) {
  m <- read.csv(file.path(analysis_dir, "methods.csv"), stringsAsFactors = FALSE)
  rows <- list()
  plots <- list()
  for (metric in c("sep", "shd")) {
    means <- matched_means(m, metric, c("regime", "rate", "d", "M2prob", "profile"),
                           c("GLIP", "PC"))
    if (is.null(means)) next
    rows[[metric]] <- means
    for (key in unique(paste(means$M2prob, means$profile))) {
      part <- means[paste(means$M2prob, means$profile) == key, ]
      page <- paste(metric, if (part$M2prob[1] > 0) "partial" else "full",
                    part$profile[1], sep = "-")
      plots[[page]] <- means_plot(
        part, "rate", d ~ regime,
        sprintf("E1: %s; %s", design_label(part$M2prob[1]), profile_title(part$profile[1])),
        "Corruption rate", if (metric == "sep") "Separation error (SEP)" else "SHD"
      )
    }
  }
  save_figure(plots, do.call(rbind, rows), out_dir, "E1-F1", height = 6)

  coverage <- read.csv(file.path(analysis_dir, "coverage.csv"), stringsAsFactors = FALSE)
  if ("selected_seconds" %in% names(coverage)) {
    certified <- ifelse(coverage$selected_seconds %in% 60,
                        as.logical(coverage$certified_60),
                        as.logical(coverage$certified_300))
    coverage$uncertified <- coverage$final_available & !certified %in% TRUE
    coverage$unresolved <- !coverage$final_available
    share <- aggregate(cbind(uncertified, unresolved) ~ regime + rate + d + M2prob,
                       coverage, mean)
    long <- rbind(
      transform(share[1:4], what = "not certified optimal (time limit)",
                share = share$uncertified),
      transform(share[1:4], what = "no final fit", share = share$unresolved)
    )
    long$design <- design_label(long$M2prob)
    long$what <- factor(long$what, levels = unique(long$what))
    p <- ggplot(long, aes(rate, share, colour = what, shape = what, group = what)) +
      geom_line(linewidth = 0.6) + geom_point(size = 2) +
      facet_grid(design + d ~ regime, labeller = labeller(d = label_d, regime = label_regime)) +
      scale_colour_manual(values = c("#0b0b0b", "#eb6834"), name = NULL) +
      scale_shape_manual(values = c(16, 4), name = NULL) +
      scale_y_continuous(labels = scales::percent) + dmg_theme() +
      labs(title = "E1: GLIP solver status per cell",
           x = "Corruption rate", y = "Share of fits")
    save_figure(list(budget = p), long, out_dir, "E1-F2", height = 8)
  }
}

# ---- E2: finite-sample simulations ------------------------------------------

# F1: full learning, SEP and SHD against n for GLIP, PC and LPCMCI.
# F2: weak learning (restricted bank), SEP and separation-exact recovery.
# F3: raw test disagreement with the oracle, and GLIP solver status/gap.
dmg_figures_e2 <- function(analysis_dir, lpcmci_dir, data_root, out_dir) {
  m <- read.csv(file.path(analysis_dir, "methods.csv"), stringsAsFactors = FALSE)
  design_cols <- c("case_id", "scope", "d", "n", "M2prob", "profile", "data_id")
  design <- unique(m[intersect(design_cols, names(m))])
  core <- c(design_cols[design_cols %in% names(m)], "method", "available", "sep",
            "shd", "separation_exact_recovery", "structural_exact_recovery")
  # lpcmci_dir "-": no LPCMCI runs (weak-learning panel); its pages are skipped.
  has_lpcmci <- lpcmci_dir != "-"
  all_rows <- m[core]
  if (has_lpcmci) {
    lp <- read.csv(file.path(lpcmci_dir, "methods.csv"), stringsAsFactors = FALSE)
    lp <- merge(lp[lp$method == "LPCMCI", ], design, by = "case_id")
    all_rows <- rbind(all_rows, lp[core])
  }
  groups <- c("d", "n", "M2prob", "profile")
  # In the VAR(p) panels, p > 1 (dgp column), LPCMCI mostly times out from
  # n = 1600 on.
  # F1 then has two versions per metric: all three methods on the graphs where
  # LPCMCI finished ("finished"), and each method on all its available graphs
  # ("all"), with graph counts shown. F4 shows LPCMCI's completion rate.
  dgp <- if ("dgp" %in% names(m)) unique(m$dgp) else "var1"
  stopifnot(length(dgp) == 1L, dgp %in% c("var1", "var2", "var3", "var4"))
  # Large-radius panels (panel_radius column) are shown like the VAR(p)
  # panels, p > 1: LPCMCI also times out there.
  radius <- if ("panel_radius" %in% names(m)) unique(m$panel_radius) else NULL
  stopifnot(length(radius) <= 1L)
  var2 <- dgp != "var1" || !is.null(radius) # LPCMCI completion shown separately
  var_label <- paste0("VAR(", substring(dgp, 4), ")",
                      if (!is.null(radius)) paste0(", spectral radius ", sub("^0", "", radius)))
  methods3 <- c("GLIP", "PC", "LPCMCI")

  # F1: full panel, methods on matched cases (none in a weak-learning panel).
  full <- all_rows[all_rows$scope == "full", ]
  full$structural_exact_recovery <-
    as.numeric(as.logical(full$structural_exact_recovery))
  titles <- c(sep = "separation error", shd = "SHD",
              structural_exact_recovery = "exact graph recovery")
  ylabs <- c(sep = "SEP", shd = "SHD",
             structural_exact_recovery = "Share of graphs recovered exactly")
  rows <- list()
  plots <- list()
  versions <- if (var2) c("finished", "all") else "matched"
  for (metric in names(titles)) {
    for (version in versions) {
      means <- if (version == "all") {
        available_means(full, metric, groups, methods3)
      } else {
        matched_means(full, metric, groups, methods3)
      }
      if (is.null(means)) next
      means$design <- design_label(means$M2prob)
      if (var2) means$version <- version
      rows[[paste(metric, version)]] <- means
      for (pr in unique(means$profile)) {
        part <- means[means$profile == pr, ]
        name <- paste(gsub("_", "-", metric), pr, sep = "-")
        title <- sprintf("E2 full learning: %s; %s", titles[[metric]], profile_title(pr))
        if (var2) {
          name <- paste(version, name, sep = "-")
          title <- sprintf("E2 %s full learning: %s; %s", var_label, titles[[metric]],
                           profile_title(pr))
        }
        p <- means_plot(part, "n", design ~ d, title, "Series length n",
                        ylabs[[metric]], log_x = TRUE)
        if (version == "finished") {
          # Number of graphs where LPCMCI finished (the same for all methods).
          counts <- unique(part[part$method == "LPCMCI", c("n", "d", "design", "cases")])
          p <- p + geom_text(data = counts, aes(x = n, y = -Inf, label = cases),
                             inherit.aes = FALSE, vjust = -0.4, size = 2.6,
                             colour = "#52514e") +
            labs(subtitle = paste("Graphs where LPCMCI finished (count of 50 shown",
                                  "at the bottom); all three methods on the same graphs"))
        }
        if (version == "all") {
          counts <- part[part$method == "LPCMCI", c("n", "d", "design", "cases", "mean")]
          p <- p + geom_text(data = counts, aes(x = n, y = Inf, label = cases),
                             inherit.aes = FALSE, vjust = 1.4, size = 2.6,
                             colour = method_colours[["LPCMCI"]]) +
            labs(subtitle = paste("Warning: LPCMCI only on the graphs where it finished",
                                  paste0("(count of 50 at the top); GLIP and ", mu_fci,
                                         " on all 50")))
        }
        plots[[name]] <- p
      }
    }
  }
  if (length(plots)) save_figure(plots, do.call(rbind, rows), out_dir, "E2-F1")

  # F2: weak panel, GLIP and PC on matched pairs.
  weak <- all_rows[all_rows$scope == "weak", ]
  rows <- list()
  plots <- list()
  weak$separation_exact_recovery <- as.numeric(as.logical(weak$separation_exact_recovery))
  for (metric in c("sep", "separation_exact_recovery")) {
    means <- matched_means(weak, metric, groups, c("GLIP", "PC"))
    if (is.null(means)) next
    means$design <- design_label(means$M2prob)
    rows[[metric]] <- means
    for (pr in unique(means$profile)) {
      part <- means[means$profile == pr, ]
      plots[[paste(gsub("_", "-", metric), pr, sep = "-")]] <- means_plot(
        part, "n", design ~ d,
        sprintf("E2 weak learning: %s; %s",
                if (metric == "sep") "restricted SEP" else "separation-exact recovery",
                profile_title(pr)),
        "Series length n",
        if (metric == "sep") "Restricted SEP" else "Share recovered exactly",
        log_x = TRUE
      )
    }
  }
  save_figure(plots, do.call(rbind, rows), out_dir, "E2-F2")

  # F3: test disagreement (alpha .01, from the data) and GLIP solver status.
  # data_root "-" skips the test page (data checkpoints not available).
  ids <- if (identical(data_root, "-")) character(0) else unique(design$data_id)
  tests <- do.call(rbind, lapply(ids, function(id) {
    case <- readRDS(file.path(data_root, id, "case.rds"))
    data.frame(data_id = id, d = case$config$d, n = case$config$n,
               M2prob = case$config$M2prob, test_disagreement = case$test_error$sep)
  }))
  p1 <- NULL
  if (length(ids)) {
    tests <- tests[tests$d %in% c(3, 4, 5), ]
    tests$design <- design_label(tests$M2prob)
    p1 <- ggplot(tests, aes(factor(n), test_disagreement)) +
      geom_boxplot(outlier.size = 0.6, colour = "#52514e", fill = "#e6e5e1") +
      facet_grid(design ~ d, labeller = labeller(d = label_d)) + dmg_theme() +
      labs(title = "E2: disagreement of F-test decisions (alpha .01) with the oracle",
           x = "Series length n", y = "Share of queries")
  }
  glip <- m[m$method == "GLIP", ]
  glip$status <- ifelse(glip$available & glip$status %in% c("OPTIMAL", "TIME_LIMIT"),
                        glip$status, "no final fit")
  glip$status <- factor(glip$status, levels = c("OPTIMAL", "TIME_LIMIT", "no final fit"))
  glip <- glip[order(glip$scope, glip$d), ]
  glip$cell <- factor(paste0(glip$scope, ", d = ", glip$d))
  glip$cell <- factor(glip$cell, levels = unique(glip$cell))
  status <- as.data.frame(table(cell = glip$cell, n = glip$n, status = glip$status))
  p2 <- ggplot(status, aes(factor(n), Freq, fill = status)) +
    geom_col(position = "fill", colour = "#fcfcfb", linewidth = 0.3) +
    facet_wrap(~cell, nrow = 2) +
    scale_fill_manual(values = c(OPTIMAL = "#2a78d6", TIME_LIMIT = "#eb6834",
                                 "no final fit" = "#8a8984"), drop = FALSE, name = NULL) +
    scale_y_continuous(labels = scales::percent) + dmg_theme() +
    labs(title = "E2: GLIP solver status of the selected fits",
         x = "Series length n", y = "Share of fits")
  save_figure(Filter(Negate(is.null), list(tests = p1, status = p2)),
              if (length(ids)) tests else status, out_dir, "E2-F3")
  write.csv(status, file.path(out_dir, "E2-F3-status.csv"), row.names = FALSE)

  # F4 (VAR(p) panel, p > 1, or large-radius panel): share of LPCMCI runs that
  # finished within the limit.
  if (var2 && has_lpcmci) {
    cov <- read.csv(file.path(lpcmci_dir, "coverage.csv"), stringsAsFactors = FALSE)
    cov <- unique(cov[c("data_id", "d", "n", "M2prob", "lpcmci_status")])
    done <- aggregate(list(share = cov$lpcmci_status == "COMPLETED"),
                      cov[c("d", "n", "M2prob")], mean)
    done$design <- design_label(done$M2prob)
    p4 <- ggplot(done, aes(n, share)) +
      geom_line(colour = method_colours[["LPCMCI"]]) +
      geom_point(colour = method_colours[["LPCMCI"]], shape = method_shapes[["LPCMCI"]],
                 size = 2) +
      facet_grid(design ~ d, labeller = labeller(d = label_d)) +
      scale_x_log10(breaks = sort(unique(done$n))) +
      scale_y_continuous(limits = c(0, 1), labels = scales::percent) + dmg_theme() +
      labs(title = paste("E2", var_label, "LPCMCI runs finished within 300 s"),
           x = "Series length n", y = "Share of runs")
    save_figure(list(lpcmci = p4), done, out_dir, "E2-F4")
  }
}

# ---- E2: number of lags (VAR(1), VAR(2), ... panels) -------------------------

# L1: SEP, SHD and exact graph recovery of the three methods against the number
#     of lags the DGP spreads each effect over, per n (columns) and d (rows);
#     full learning, primary profile. One page per metric and design, in two
#     versions: "finished" (all three methods on the graphs where LPCMCI
#     finished, separately per panel; LPCMCI graph counts at the bottom) and
#     "all" (each method on every graph where it has a result; LPCMCI counts at
#     the top). dirs: analysis and LPCMCI directories of the VAR(1), VAR(2), ...
#     panels, in order of the lag count.
dmg_figures_lags <- function(dirs, out_dir) {
  stopifnot(length(dirs) >= 4L, length(dirs) %% 2L == 0L)
  panels <- length(dirs) / 2L
  rows <- do.call(rbind, lapply(seq_len(panels), function(lags) {
    m <- read.csv(file.path(dirs[2L * lags - 1L], "methods.csv"), stringsAsFactors = FALSE)
    m <- m[m$scope == "full" & m$profile == "primary", ]
    design <- unique(m[c("case_id", "scope", "d", "n", "M2prob", "profile")])
    lp <- read.csv(file.path(dirs[2L * lags], "methods.csv"), stringsAsFactors = FALSE)
    lp <- merge(lp[lp$method == "LPCMCI", ], design, by = "case_id")
    core <- c(names(design), "method", "available", "sep", "shd",
              "structural_exact_recovery")
    x <- rbind(m[core], lp[core])
    stopifnot(nrow(m) == 2L * nrow(design), nrow(lp) == nrow(design))
    x$lags <- lags
    # Cases are matched within a panel only (the panels share case IDs).
    x$unit <- paste(lags, x$case_id)
    x
  }))
  rows$structural_exact_recovery <- as.numeric(as.logical(rows$structural_exact_recovery))
  methods3 <- c("GLIP", "PC", "LPCMCI")
  groups <- c("lags", "d", "n", "M2prob")
  titles <- c(sep = "separation error", shd = "SHD",
              structural_exact_recovery = "exact graph recovery")
  ylabs <- c(sep = "SEP", shd = "SHD",
             structural_exact_recovery = "Share of graphs recovered exactly")
  out <- list()
  plots <- list()
  for (version in c("finished", "all")) {
    for (metric in names(titles)) {
      means <- if (version == "all") {
        available_means(rows, metric, groups, methods3)
      } else {
        matched_means(rows, metric, groups, methods3, unit = "unit")
      }
      means$design <- design_label(means$M2prob)
      means$version <- version
      out[[paste(version, metric)]] <- means
      for (des in unique(means$design)) {
        part <- means[means$design == des, ]
        p <- means_plot(part, "lags", d ~ n,
                        sprintf("E2 full learning, %s, %s: %s", des,
                                profile_title("primary"), titles[[metric]]),
                        "Lags per effect in the data-generating VAR", ylabs[[metric]]) +
          scale_x_continuous(breaks = seq_len(panels), limits = c(0.8, panels + 0.2))
        counts <- part[part$method == "LPCMCI", c("lags", "d", "n", "cases")]
        if (version == "finished") {
          p <- p + geom_text(data = counts, aes(x = lags, y = -Inf, label = cases),
                             inherit.aes = FALSE, vjust = -0.4, size = 2.6,
                             colour = "#52514e") +
            labs(subtitle = paste("Graphs where LPCMCI finished (count of 50 at the",
                                  "bottom); all three methods on the same graphs"))
        } else {
          p <- p + geom_text(data = counts, aes(x = lags, y = Inf, label = cases),
                             inherit.aes = FALSE, vjust = 1.4, size = 2.6,
                             colour = method_colours[["LPCMCI"]]) +
            labs(subtitle = paste0("Warning: LPCMCI only on the graphs where it finished ",
                                   "(count of 50 at the top); GLIP and ", mu_fci,
                                   " on all 50"))
        }
        name <- paste(version, gsub("_", "-", metric),
                      if (des == "fully observed") "full" else "partial", sep = "-")
        plots[[name]] <- p
      }
    }
  }
  save_figure(plots, do.call(rbind, out), out_dir, "E2-L1", height = 6.5)
}

# ---- E3: Beijing application -------------------------------------------------

# F1: edge persistence per edge and method (primary windows: three methods;
#     two-year sensitivity windows: GLIP and PC).
# F2: changes between adjacent windows over time, and method disagreement.
dmg_figures_e3 <- function(analysis_dir, lpcmci_dir, out_dir) {
  primary <- read.csv(file.path(lpcmci_dir, "edge_persistence.csv"), stringsAsFactors = FALSE)
  sensitivity <- read.csv(file.path(analysis_dir, "edge_persistence.csv"),
                          stringsAsFactors = FALSE)
  sensitivity <- sensitivity[sensitivity$role == "sensitivity", ]
  persistence <- rbind(primary, sensitivity)
  persistence <- persistence[persistence$population == "available", ]
  persistence$edge <- ifelse(persistence$type == "directed",
                             paste(persistence$from, "->", persistence$to),
                             paste(persistence$from, "<->", persistence$to))
  plots <- lapply(split(persistence, persistence$role), function(part) {
    ggplot(part, aes(persistence, edge, colour = method, shape = method)) +
      stability_bands() +
      geom_point(size = 2) +
      facet_wrap(~profile_label(profile)) +
      scale_x_continuous(limits = c(0, 1), breaks = c(0, .5, 1),
                         labels = scales::percent) +
      method_scales() + dmg_theme() +
      theme(panel.spacing.x = grid::unit(1.2, "lines")) +
      labs(title = sprintf("E3: edge persistence across %s windows (%s)",
                           if (part$role[1] == "primary") "one-year" else "two-year",
                           part$role[1]),
           subtitle = paste("Green: stable (edge in at most 10% or at least 90% of",
                            "the windows); red: unstable"),
           x = "Share of windows with the edge", y = NULL)
  })
  save_figure(plots, persistence, out_dir, "E3-F1", height = 6)

  changes <- rbind(
    read.csv(file.path(lpcmci_dir, "chronological_changes.csv"), stringsAsFactors = FALSE),
    subset(read.csv(file.path(analysis_dir, "chronological_changes.csv"),
                    stringsAsFactors = FALSE), role == "sensitivity")
  )
  changes$later_start <- as.Date(changes$later_start)
  # Roles without any complete comparison (e.g. a small smoke run) get no page.
  complete_roles <- function(x) {
    Filter(function(part) any(part$complete), split(x, x$role))
  }
  pages <- lapply(complete_roles(changes), function(part) {
    ggplot(part[part$complete, ], aes(later_start, graph_distance, colour = method,
                                       shape = method)) +
      geom_line(linewidth = 0.6) + geom_point(size = 1.5) +
      facet_wrap(~profile_label(profile), ncol = 1) + method_scales() + dmg_theme() +
      labs(title = sprintf("E3: change between adjacent %s windows",
                           if (part$role[1] == "primary") "one-year" else "two-year"),
           x = "Start of the later window", y = "Graph distance")
  })
  disagreement <- rbind(
    read.csv(file.path(lpcmci_dir, "method_disagreement.csv"), stringsAsFactors = FALSE),
    subset(read.csv(file.path(analysis_dir, "method_disagreement.csv"),
                    stringsAsFactors = FALSE), role == "sensitivity")
  )
  disagreement$start_date <- as.Date(disagreement$start_date)
  disagreement$pair <- paste(disagreement$method_1, "vs", disagreement$method_2)
  pair_label <- function(pair) gsub("(^| )PC( |$)", paste0("\\1", mu_fci, "\\2"), pair)
  if (length(pages)) names(pages) <- paste0("change-", names(pages))
  # The same comparison in mu-separations: share of the 48 queries whose
  # separation differs between the two adjacent windows' graphs.
  sep_pages <- lapply(complete_roles(changes), function(part) {
    ggplot(part[part$complete, ], aes(later_start, sep, colour = method,
                                       shape = method)) +
      geom_line(linewidth = 0.6) + geom_point(size = 1.5) +
      facet_wrap(~profile_label(profile), ncol = 1) + method_scales() + dmg_theme() +
      labs(title = sprintf("E3: separation change between adjacent %s windows",
                           if (part$role[1] == "primary") "one-year" else "two-year"),
           x = "Start of the later window",
           y = paste0("Share of ", "\u00b5", "-separation queries that differ"))
  })
  if (length(sep_pages)) names(sep_pages) <- paste0("changesep-", names(sep_pages))
  methods_pages <- lapply(complete_roles(disagreement), function(part) {
    ggplot(part[part$complete, ], aes(start_date, graph_distance, colour = pair,
                                       shape = pair)) +
      geom_line(linewidth = 0.6) + geom_point(size = 1.5) +
      facet_wrap(~profile_label(profile), ncol = 1) +
      scale_colour_manual(values = c("#0b0b0b", "#8a8984", "#c3c2bd"),
                          labels = pair_label, name = NULL) +
      scale_shape_manual(values = c(1, 2, 0), labels = pair_label, name = NULL) +
      dmg_theme() +
      labs(title = sprintf("E3: disagreement between methods per %s window",
                           if (part$role[1] == "primary") "one-year" else "two-year"),
           x = "Window start", y = "Graph distance")
  })
  if (length(methods_pages)) {
    names(methods_pages) <- paste0("methods-", names(methods_pages))
  }
  save_figure(c(pages, sep_pages, methods_pages), changes, out_dir, "E3-F2", height = 7)
  write.csv(disagreement, file.path(out_dir, "E3-F2-disagreement.csv"), row.names = FALSE)
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  experiment <- args[1L] # e1, e2 or e3
  if (identical(experiment, "e1") && length(args) == 3L) {
    dmg_figures_e1(args[2L], args[3L])
  } else if (identical(experiment, "e2") && length(args) == 5L) {
    dmg_figures_e2(args[2L], args[3L], args[4L], args[5L])
  } else if (identical(experiment, "e3") && length(args) == 4L) {
    dmg_figures_e3(args[2L], args[3L], args[4L])
  } else if (identical(experiment, "lags") && length(args) >= 6L &&
             length(args) %% 2L == 0L) {
    dmg_figures_lags(args[2:(length(args) - 1L)], args[length(args)])
  } else {
    stop("Usage: e1 <analysis_dir> <out_dir> | e2 <analysis_dir> <lpcmci_dir> ",
         "<data_root> <out_dir> | e3 <analysis_dir> <lpcmci_dir> <out_dir> | ",
         "lags <var1/var2/var3 analysis and lpcmci dirs> <out_dir>")
  }
}
