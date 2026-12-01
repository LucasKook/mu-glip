### Beijing air quality (E3): stability averaged over the four-process subsets
### (read-only). Each subset was run into <subsets_root>/<subset_id> with the
### primary profile (constant weights, alpha .01): one-year (primary) windows
### for GLIP, mu-FCI and LPCMCI (analysis-lpcmci), two-year (sensitivity)
### windows for GLIP and mu-FCI (analysis-selected).
### Usage: Rscript inst/code/beijing-subset-summary.R <subsets_csv> \
###          <subsets_root> <out_dir>
### Per subset, window role and method: the share of the 18 possible edges that
### are stable (present in at most 10% or at least 90% of the windows with a
### graph), and over adjacent windows the mean graph distance, the mean share of
### mu-separation queries that differ, and the share of unchanged graphs.
### Writes per-subset.csv, summary.csv (mean and SE over subsets; subsets share
### variables and windows overlap, so SEs are descriptive), persistence.csv and
### E3-F3.pdf (pages/ as for dmg-figures.R). Subsets without results are listed
### as missing, never filled.

library("ggplot2")
source("inst/code/dmg-figures.R")

# ---- Helpers -----------------------------------------------------------------

# Stability measures of one subset from its analysis directories; NULL if the
# subset has no results.
subset_measures <- function(dir) {
  paths <- file.path(dir, c("analysis-lpcmci", "analysis-selected"))
  files <- c("edge_persistence.csv", "chronological_changes.csv")
  if (!all(file.exists(file.path(rep(paths, each = 2L), files)))) return(NULL)
  read <- function(f) {
    primary <- read.csv(file.path(paths[1L], f), stringsAsFactors = FALSE)
    sensitivity <- read.csv(file.path(paths[2L], f), stringsAsFactors = FALSE)
    rbind(primary[primary$role == "primary", ],
          sensitivity[sensitivity$role == "sensitivity", ])
  }
  persistence <- read("edge_persistence.csv")
  persistence <- persistence[persistence$population == "available" &
                               persistence$profile == "primary", ]
  changes <- read("chronological_changes.csv")
  changes <- changes[changes$profile == "primary" & changes$complete, ]
  keys <- c("role", "method")
  stable <- aggregate(
    cbind(edges = !is.na(persistence),
          stable = persistence <= .1 | persistence >= .9) ~ role + method,
    persistence, sum, na.action = na.pass
  )
  stable$stable_share <- stable$stable / stable$edges
  if (nrow(changes)) {
    change <- aggregate(
      cbind(pairs = 1, graph_distance, sep, unchanged = graph_distance == 0) ~
        role + method, changes, sum
    )
    for (v in c("graph_distance", "sep", "unchanged")) change[[v]] <- change[[v]] / change$pairs
  } else {
    change <- data.frame(role = character(0), method = character(0))
  }
  list(measures = merge(stable, change, by = keys, all = TRUE), persistence = persistence)
}

# ---- Summary -----------------------------------------------------------------

beijing_subset_summary <- function(subsets_csv, root, out_dir) {
  subsets <- read.csv(subsets_csv, stringsAsFactors = FALSE)
  parts <- lapply(seq_len(nrow(subsets)), function(i) {
    m <- subset_measures(file.path(root, subsets$subset_id[i]))
    if (is.null(m)) return(NULL)
    list(measures = cbind(subsets[i, ], m$measures, row.names = NULL),
         persistence = cbind(subsets[i, ], m$persistence, row.names = NULL))
  })
  done <- !vapply(parts, is.null, TRUE)
  cat(sum(done), "of", nrow(subsets), "subsets with results\n")
  if (!any(done)) stop("No subset has results")
  per <- do.call(rbind, lapply(parts[done], `[[`, "measures"))
  persistence <- do.call(rbind, lapply(parts[done], `[[`, "persistence"))
  measures <- c("stable_share", "graph_distance", "sep", "unchanged")
  summary <- do.call(rbind, lapply(split(per, list(per$role, per$method), drop = TRUE),
    function(z) {
      out <- data.frame(role = z$role[1], method = z$method[1], subsets = nrow(z))
      for (v in measures) {
        x <- z[[v]][!is.na(z[[v]])]
        out[[paste0(v, "_mean")]] <- if (length(x)) mean(x) else NA_real_
        out[[paste0(v, "_se")]] <- if (length(x) > 1) sd(x) / sqrt(length(x)) else NA_real_
      }
      out
    }))
  rownames(summary) <- NULL
  dir.create(file.path(out_dir, "pages"), recursive = TRUE, showWarnings = FALSE)
  write.csv(per, file.path(out_dir, "per-subset.csv"), row.names = FALSE)
  write.csv(summary, file.path(out_dir, "summary.csv"), row.names = FALSE)
  write.csv(persistence, file.path(out_dir, "persistence.csv"), row.names = FALSE)
  write.csv(data.frame(subsets[!done, ]), file.path(out_dir, "missing-subsets.csv"),
            row.names = FALSE)

  # ---- Figures ---------------------------------------------------------------
  role_lab <- c(primary = "one-year windows (primary)",
                sensitivity = "two-year windows (sensitivity)")
  per$role_lab <- factor(role_lab[per$role], levels = role_lab)
  per$method <- factor(per$method, levels = c("GLIP", "PC", "LPCMCI"))
  persistence$method <- factor(persistence$method, levels = c("GLIP", "PC", "LPCMCI"))
  persistence$role_lab <- factor(role_lab[persistence$role], levels = role_lab)
  box <- function(v, title, ylab) {
    ggplot(per[!is.na(per[[v]]), ], aes(method, .data[[v]], colour = method)) +
      geom_boxplot(outlier.shape = NA, width = .5) +
      geom_point(aes(shape = method), position = position_jitter(width = .12, height = 0,
                                                                 seed = 1), size = 1.4,
                 alpha = .7) +
      facet_wrap(~role_lab, scales = "free_x") + method_scales() + dmg_theme() +
      scale_x_discrete(labels = method_labels) +
      theme(legend.position = "none") +
      labs(title = title,
           subtitle = sprintf("One point per variable subset (%d subsets); const., alpha .01",
                              length(unique(per$subset_id))),
           x = NULL, y = ylab)
  }
  plots <- list(
    sep = box("sep", "E3 over variable subsets: separation change between adjacent windows",
              paste0("Mean share of ", "µ", "-separation queries that differ")),
    distance = box("graph_distance",
                   "E3 over variable subsets: graph distance between adjacent windows",
                   "Mean graph distance"),
    stable = box("stable_share",
                 "E3 over variable subsets: share of stable edges (in <=10% or >=90% of windows)",
                 "Share of stable edges (of 18)"),
    persistence = ggplot(persistence[!is.na(persistence$persistence), ],
                         aes(persistence, fill = method)) +
      stability_bands() +
      geom_histogram(breaks = seq(0, 1, .05), position = "identity", alpha = .55,
                     colour = NA) +
      facet_grid(method ~ role_lab, labeller = labeller(method = c(
        GLIP = "GLIP", PC = paste0("µ", "-FCI"), LPCMCI = "LPCMCI"))) +
      scale_fill_manual(values = method_colours, guide = "none") +
      scale_x_continuous(labels = scales::percent) + dmg_theme() +
      labs(title = "E3 over variable subsets: edge persistence",
           subtitle = paste("All edges of all subsets; green: stable (<=10% or >=90%",
                            "of windows), red: unstable"),
           x = "Share of windows with the edge", y = "Edges")
  )
  save_figure(plots, summary, out_dir, "E3-F3", height = 5.5)
  print(summary, digits = 3, row.names = FALSE)
  invisible(list(per = per, summary = summary))
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) stop("Usage: <subsets_csv> <subsets_root> <out_dir>")
  beijing_subset_summary(args[1L], args[2L], args[3L])
}
