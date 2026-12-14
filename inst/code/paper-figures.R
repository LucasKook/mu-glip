### Figures and small tables for the paper (UAI 2026 layout: column width
### 3.25 in, text width 6.75 in) from the audited E1 and E3 outputs. Reads only
### figure/table CSVs written by dmg-figures.R, dmg-recovery-table-export.R,
### beijing-report-tables.R, beijing-subset-summary.R and
### beijing-fullseries.R; no learning.
### Usage:
###   Rscript inst/code/paper-figures.R e2 <out_dir> <weak analysis-selected|-> \\
###     <fallback scores VAR(1)> [<VAR(2)> ...]   (dmg-lpcmci-fallback.R, DMG_FALLBACK_X=n)
###   Rscript inst/code/paper-figures.R pq <pvalue-quality-radius/summary.csv> <out_dir>
###   Rscript inst/code/paper-figures.R size <sizes.csv from dmg-encoding-size.R> <out_dir>
###   Rscript inst/code/paper-figures.R e1 <E1 figure dir> <E1 table dir> <out_dir>
###   Rscript inst/code/paper-figures.R e3 <E3 figure dir> <E3 table dir> \
###     <subset summary dir> <full-series compare dir> <out_dir>
### Writes <out_dir>/<id>.pdf for each figure (main-text figures end in -main)
### and <out_dir>/<id>.tex for the tables.

suppressMessages(library(ggplot2))
source("inst/code/dmg-figures.R")

# Colour-blind-safe colours for the paper (Okabe-Ito blue, vermillion, bluish
# green; checked for deutan/protan/tritan separation and contrast on white).
# They replace the report colours of dmg-figures.R; shapes still differ by method.
method_colours <- c(GLIP = "#0072B2", PC = "#D55E00", LPCMCI = "#009E73")
# Persistence bands without red/green: stable ranges (at most 10% or at least
# 90% of the windows) shaded grey, the unstable middle left white.
stability_bands <- function() {
  list(
    annotate("rect", xmin = -Inf, xmax = .1, ymin = -Inf, ymax = Inf,
             fill = "#8a8984", alpha = .18),
    annotate("rect", xmin = .9, xmax = Inf, ymin = -Inf, ymax = Inf,
             fill = "#8a8984", alpha = .18)
  )
}

# Method names in the paper: GLIP adapted to mu-separation is called mu-GLIP
# (the internal method name stays "GLIP").
method_labels <- c(GLIP = expression(mu * "-GLIP"), PC = expression(mu * "-FCI"),
                   LPCMCI = "LPCMCI")

column_width <- 3.25
text_width <- 6.75

# Smaller type than the report figures; legend on top, no title (captions in TeX).
paper_theme <- function(base = 7.5) {
  dmg_theme() +
    theme(text = element_text(size = base), axis.text = element_text(size = base - 1),
          strip.text = element_text(size = base, face = "bold"),
          legend.text = element_text(size = base), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"), plot.margin = margin(2, 3, 2, 2),
          panel.spacing = unit(4, "pt"))
}

save_paper <- function(p, out_dir, id, width, height) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  # cairo_pdf embeds the fonts and renders the arrows of the edge labels.
  cairo_pdf(file.path(out_dir, paste0(id, ".pdf")), width = width, height = height)
  print(p)
  invisible(dev.off())
  cat(id, "\n")
}

# Error regimes: type I = spurious dependences (fp), type II = missed
# dependences (fn).
regime_names <- c(fp = "Type I", fn = "Type II", mixed = "Mixed")
# Y-axis titles with an arrow towards better values. The title is rotated by
# 90 degrees, so the glyph is chosen to point along the axis on the page:
# a left arrow in the text points down the page (lower is better), a right
# arrow points up (higher is better).
lower_better <- function(name) bquote(.(name) ~ symbol("\254"))
higher_better <- function(name) bquote(.(name) ~ symbol("\256"))

# Numbers in TeX tables (with leading zeros, as everywhere in the paper).
num <- function(x, digits = 3) formatC(x, format = "f", digits = digits)

# ---- E1 ----------------------------------------------------------------------

paper_e1 <- function(fig_dir, tab_dir, out_dir) {
  m <- read.csv(file.path(fig_dir, "E1-F1.csv"))
  m <- m[m$profile == "primary", ]
  m$regime <- factor(regime_names[m$regime], levels = regime_names)
  m$lower <- pmax(m$mean - 1.96 * m$se, 0)
  m$upper <- m$mean + 1.96 * m$se
  curve <- function(part, ylab) {
    ggplot(part, aes(rate, mean, colour = method, shape = method, group = method)) +
      geom_line(linewidth = .45) + geom_point(size = 1.2) +
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = .3) +
      facet_grid(regime ~ d, labeller = labeller(d = label_d), scales = "free_y") +
      scale_x_continuous(breaks = c(0, .1, .2, .3), labels = c("0", "0.1", "0.2", "0.3")) +
      method_scales() + paper_theme() +
      labs(x = "Corruption rate", y = ylab)
  }
  # Main text: SEP, fully observed.
  save_paper(curve(m[m$metric == "sep" & m$M2prob == 0, ], lower_better("SEP")),
             out_dir, "e1-sep-full-main", column_width, 2.8)
  # Appendix: SEP partially observed, SHD both designs.
  save_paper(curve(m[m$metric == "sep" & m$M2prob > 0, ], lower_better("SEP")) + paper_theme(8),
             out_dir, "e1-sep-partial", text_width * .5, 3.4)
  # Appendix: SHD for both designs side by side, one shared legend.
  shd <- lapply(c(0, .3), function(des) {
    curve(m[m$metric == "shd" & m$M2prob == des, ], lower_better("SHD")) + paper_theme(8) +
      labs(title = if (des == 0) "Fully observed" else "Partially observed") +
      theme(plot.title = element_text(size = 9, face = "bold", hjust = .5))
  })
  save_paper(patchwork::wrap_plots(shd, nrow = 1) +
               patchwork::plot_layout(guides = "collect") &
               theme(legend.position = "bottom"),
             out_dir, "e1-shd", text_width, 3.6)
  # Appendix: solver status (share not certified optimal within 300 s).
  s <- read.csv(file.path(fig_dir, "E1-F2.csv"))
  s <- s[grepl("not certified", s$what) & s$d == 5, ]
  s$regime <- factor(regime_names[s$regime], levels = regime_names)
  p <- ggplot(s, aes(rate, share, colour = regime, shape = regime)) +
    geom_line(linewidth = .45) + geom_point(size = 1.4) +
    facet_grid(. ~ design) +
    scale_colour_manual(values = c("#0072B2", "#CC79A7", "#D55E00"), name = NULL) +
    scale_shape_manual(values = c(16, 17, 15), name = NULL) +
    scale_x_continuous(breaks = c(0, .1, .2, .3), labels = c("0", "0.1", "0.2", "0.3")) +
    paper_theme(8.5) + labs(x = "Corruption rate", y = "Share not certified (d = 5)")
  save_paper(p, out_dir, "e1-solver", text_width * .75, 2.4)

  # Appendix table: paired summaries at rate .3.
  t <- read.csv(file.path(tab_dir, "all-cells.csv"))
  t <- t[t$rate == .3 & t$profile == "primary" & t$metric %in% c("sep", "shd"), ]
  key <- c("M2prob", "regime", "d")
  w <- merge(t[t$metric == "sep", c(key, "pc_mean", "glip_mean", "mean_delta_glip_minus_pc",
                                    "paired_mcse", "glip_wins", "ties", "glip_losses")],
             t[t$metric == "shd", c(key, "pc_mean", "glip_mean", "mean_delta_glip_minus_pc",
                                    "paired_mcse", "glip_wins", "ties", "glip_losses")],
             by = key, suffixes = c(".sep", ".shd"))
  w$regime <- factor(w$regime, levels = names(regime_names))
  w <- w[order(w$M2prob, w$regime, w$d), ]
  lines <- c(
    "\\begin{tabular}{llr rrrr rrrr}\\toprule",
    " & & & \\multicolumn{4}{c}{SEP} & \\multicolumn{4}{c}{SHD}\\\\",
    "\\cmidrule(lr){4-7}\\cmidrule(lr){8-11}",
    "Design & Errors & $d$ & \\muFCI{} & \\muGLIP{} & $\\Delta$ (SE) & W/T/L & \\muFCI{} & \\muGLIP{} & $\\Delta$ (SE) & W/T/L\\\\\\midrule")
  for (i in seq_len(nrow(w))) {
    r <- w[i, ]
    first <- i == 1 || w$M2prob[i] != w$M2prob[i - 1]
    lines <- c(lines, paste0(
      if (first) (if (r$M2prob == 0) "Fully obs." else "Partially obs.") else "", " & ",
      if (first || w$regime[i] != w$regime[i - 1]) regime_names[[as.character(r$regime)]] else "",
      " & ", r$d, " & ",
      num(r$pc_mean.sep), " & ", num(r$glip_mean.sep), " & ",
      num(r$mean_delta_glip_minus_pc.sep), " (", num(r$paired_mcse.sep), ") & ",
      r$glip_wins.sep, "/", r$ties.sep, "/", r$glip_losses.sep, " & ",
      num(r$pc_mean.shd, 2), " & ", num(r$glip_mean.shd, 2), " & ",
      num(r$mean_delta_glip_minus_pc.shd, 2), " (", num(r$paired_mcse.shd, 2), ") & ",
      r$glip_wins.shd, "/", r$ties.shd, "/", r$glip_losses.shd, "\\\\",
      if (i < nrow(w) && w$M2prob[i + 1] != r$M2prob) "\\midrule" else ""))
  }
  writeLines(c(lines, "\\bottomrule\\end{tabular}"), file.path(out_dir, "e1-rate30.tex"))
  cat("e1-rate30.tex\n")
}

# ---- E3 ----------------------------------------------------------------------

paper_e3 <- function(fig_dir, tab_dir, subset_dir, drift_dir, out_dir) {
  methods3 <- c("GLIP", "PC", "LPCMCI")
  # Main text: per-subset stability, one-year windows.
  s <- read.csv(file.path(subset_dir, "per-subset.csv"))
  s$method <- factor(s$method, levels = methods3)
  long <- rbind(
    data.frame(s[c("subset_id", "role", "method")], measure = "Stable edges", value = s$stable_share),
    data.frame(s[c("subset_id", "role", "method")], measure = "SEP change", value = s$sep),
    data.frame(s[c("subset_id", "role", "method")], measure = "Unchanged pairs", value = s$unchanged))
  long$measure <- factor(sub("Unchanged pairs", "Unchanged", long$measure),
                         levels = c("Stable edges", "SEP change", "Unchanged"))
  # Fixed ranges from 0: shares on [0, 1], SEP change on [0, .4].
  limits <- data.frame(measure = factor(rep(levels(long$measure), each = 2),
                                        levels = levels(long$measure)),
                       value = c(0, 1, 0, .4, 0, 1))
  box <- function(part) {
    ggplot(part, aes(method, value, colour = method)) +
      geom_blank(data = limits, aes(y = value), inherit.aes = FALSE) +
      geom_boxplot(outlier.shape = NA, width = .6, linewidth = .35) +
      geom_point(position = position_jitter(width = .15, height = 0, seed = 1),
                 size = .45, alpha = .5) +
      # Facet titles with an arrow pointing in the direction of more stability.
      facet_wrap(~measure, scales = "free_y", nrow = 1,
                 labeller = as_labeller(c(
                   "Stable edges" = "bold('Stable edges')~symbol('\\255')",
                   "SEP change" = "bold('SEP change')~symbol('\\257')",
                   "Unchanged" = "bold('Unchanged')~symbol('\\255')"), default = label_parsed)) +
      scale_y_continuous(expand = expansion(mult = .03),
                         labels = function(v) format(v, trim = TRUE, drop0trailing = TRUE)) +
      scale_colour_manual(values = method_colours, labels = method_labels, name = NULL) +
      paper_theme() +
      theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank()) +
      guides(colour = guide_legend(override.aes = list(alpha = 1, size = 1.5))) +
      labs(x = NULL, y = NULL)
  }
  save_paper(box(long[long$role == "primary", ]), out_dir, "e3-subsets-main",
             column_width, 1.75)
  save_paper(box(long[long$role == "sensitivity" & long$method != "LPCMCI", ]) +
               paper_theme(8.5) + theme(axis.text.x = element_blank()),
             out_dir, "e3-subsets-twoyear", text_width * .7, 2.4)

  # Appendix: edge persistence of the default subset (one-year windows, primary).
  e <- read.csv(file.path(fig_dir, "E3-F1.csv"))
  e <- e[e$role == "primary" & e$profile == "primary", ]
  e$method <- factor(e$method, levels = methods3)
  order_edges <- tapply(e$persistence, e$edge, mean, na.rm = TRUE)
  e$edge <- factor(e$edge, levels = names(sort(order_edges)))
  # Edge labels as plotmath arrows (fonts may lack the Unicode arrows).
  edge_label <- function(x) {
    lapply(x, function(lab) {
      bi <- grepl("<->", lab, fixed = TRUE)
      ends <- strsplit(lab, if (bi) " <-> " else " -> ", fixed = TRUE)[[1]]
      if (bi) bquote(.(ends[1]) %<->% .(ends[2])) else bquote(.(ends[1]) %->% .(ends[2]))
    })
  }
  p <- ggplot(e, aes(persistence, edge, colour = method, shape = method)) +
    stability_bands() +
    geom_point(size = 1.6, position = position_dodge(width = .6)) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, .1, .5, .9, 1),
                       labels = c("0", "0.1", "0.5", "0.9", "1")) +
    scale_y_discrete(labels = function(x) as.expression(edge_label(x))) +
    method_scales() + paper_theme(8.5) +
    labs(x = "Share of one-year windows containing the edge", y = NULL)
  save_paper(p, out_dir, "e3-persistence", text_width * .75, 4.2)

  # Appendix: drift relative to the full-series graph (SEP), both window lengths.
  dr <- read.csv(file.path(drift_dir, "E3-F4.csv"))
  dr$mid_date <- as.Date(dr$mid_date)
  dr$method <- factor(dr$method, levels = methods3)
  dr$role <- factor(ifelse(dr$role == "primary", "one-year windows", "two-year windows"),
                    levels = c("one-year windows", "two-year windows"))
  # Shade the window centres whose window contains January 2016.
  jan16 <- dr[as.Date(dr$start_date) <= as.Date("2016-01-01") &
                as.Date(dr$end_date) >= as.Date("2016-01-31"), ]
  shade <- aggregate(mid_date ~ role, jan16, range)
  shade <- data.frame(role = shade$role, xmin = as.Date(shade$mid_date[, 1]),
                      xmax = as.Date(shade$mid_date[, 2]))
  p <- ggplot(dr, aes(mid_date, sep_mean, colour = method, shape = method, fill = method)) +
    geom_rect(data = shade, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "grey88") +
    geom_ribbon(aes(ymin = sep_mean - 1.96 * sep_se, ymax = sep_mean + 1.96 * sep_se),
                colour = NA, alpha = .15) +
    geom_line(linewidth = .45) + geom_point(size = .9) +
    facet_grid(. ~ role) +
    method_scales() +
    scale_fill_manual(values = method_colours, labels = method_labels, name = NULL) +
    paper_theme(8.5) +
    labs(x = "Window centre", y = lower_better("SEP to the full-series graph"))
  save_paper(p, out_dir, "e3-drift", text_width, 2.6)

  # Appendix table: default subset, profiles and window lengths.
  t <- read.csv(file.path(tab_dir, "E3-T2-summary.csv"))
  t$method <- factor(t$method, levels = methods3)
  t$role <- factor(t$role, levels = c("primary", "sensitivity"))
  t$profile <- factor(t$profile, levels = c("primary", "threshold", "weight"))
  t <- t[order(t$role, t$profile, t$method), ]
  prof <- c(primary = "const., $\\alpha=0.01$", threshold = "const., $\\alpha=0.001$",
            weight = "log, $\\alpha=0.01$")
  meth <- c(GLIP = "\\muGLIP{}", PC = "\\muFCI{}", LPCMCI = "LPCMCI")
  lines <- c("\\begin{tabular}{lll rrrrr}\\toprule",
             "Windows & Profile & Method & Directed & Bidirected & Unchanged $\\uparrow$ & Distance $\\downarrow$ & SEP change $\\downarrow$\\\\\\midrule")
  for (i in seq_len(nrow(t))) {
    r <- t[i, ]
    first_role <- i == 1 || t$role[i] != t$role[i - 1]
    first_prof <- first_role || t$profile[i] != t$profile[i - 1]
    lines <- c(lines, paste0(
      if (first_role) (if (r$role == "primary") "One-year" else "Two-year") else "", " & ",
      if (first_prof) prof[[as.character(r$profile)]] else "", " & ",
      meth[[as.character(r$method)]], " & ", num(r$directed, 2), " & ", num(r$bidirected, 2),
      " & ", num(r$unchanged, 2), " & ", num(r$distance, 2), " & ", num(r$sep), "\\\\",
      if (i < nrow(t) && t$role[i + 1] != r$role) "\\midrule" else ""))
  }
  writeLines(c(lines, "\\bottomrule\\end{tabular}"), file.path(out_dir, "e3-default.tex"))
  cat("e3-default.tex\n")
}

# ---- E2 ----------------------------------------------------------------------

# Design labels with leading zeros (paper convention).
paper_design <- function(M2prob) {
  ifelse(M2prob == 0, "fully observed",
         paste0("partially observed (bidirected ", format(M2prob), ")"))
}

# Means and Monte Carlo standard errors over graphs from fallback scores
# (dmg-lpcmci-fallback.R with DMG_FALLBACK_X=n, one directory per VAR order):
# GLIP and mu-FCI as fitted, LPCMCI with its timeouts scored as the mu-FCI graph.
e2_means <- function(score_dirs) {
  rows <- lapply(seq_along(score_dirs), function(p) {
    x <- read.csv(file.path(score_dirs[p], "scores.csv"))
    x <- x[x$method != "LPCMCI" | x$fallback == "fci", ]
    x$order <- p
    x
  })
  x <- do.call(rbind, rows)
  out <- list()
  for (metric in c("sep", "shd", "structural_exact_recovery")) {
    a <- aggregate(x[[metric]], x[c("order", "d", "n", "M2prob", "method")], function(v)
      c(mean = mean(v), se = sd(v) / sqrt(length(v)), cases = length(v)))
    out[[metric]] <- cbind(a[1:5], as.data.frame(a$x), metric = metric)
  }
  done <- aggregate(lpcmci_finished ~ order + d + n + M2prob,
                    x[x$method == "LPCMCI", ], mean)
  list(means = do.call(rbind, out), done = done)
}

paper_e2 <- function(out_dir, weak_dir, score_dirs) {
  methods3 <- c("GLIP", "PC", "LPCMCI")
  label_order <- function(p) paste0("VAR(", p, ")")
  e <- e2_means(score_dirs)
  m <- e$means
  m$method <- factor(m$method, levels = methods3)
  m$lower <- pmax(m$mean - 1.96 * m$se, 0)
  m$upper <- m$mean + 1.96 * m$se
  curve <- function(part, ylab, base = 7.5) {
    ggplot(part, aes(n, mean, colour = method, shape = method, group = method)) +
      geom_line(linewidth = .45) + geom_point(size = 1.2) +
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = .3) +
      facet_grid(order ~ d, labeller = labeller(d = label_d, order = label_order),
                 scales = "free_y") +
      scale_x_log10(breaks = c(400, 1600, 6400), labels = c("400", "1,600", "6,400"),
                    expand = expansion(mult = .12)) +
      method_scales() + paper_theme(base) + labs(x = "Series length n", y = ylab)
  }
  height <- .7 + .8 * length(score_dirs)
  designs <- sort(unique(m$M2prob))
  # Main text: SEP, one figure per design (column width).
  for (des in designs) {
    tag <- if (des == 0) "full" else "partial"
    save_paper(curve(m[m$metric == "sep" & m$M2prob == des, ], lower_better("SEP")),
               out_dir, paste0("e2-sep-", tag), column_width,
               if (des == 0) .87 * height else height)
  }
  # Appendix: SHD and exact recovery, both designs side by side.
  side <- function(metric, ylab) {
    plots <- lapply(designs, function(des) {
      curve(m[m$metric == metric & m$M2prob == des, ], ylab, 8) +
        labs(title = if (des == 0) "Fully observed" else "Partially observed") +
        theme(plot.title = element_text(size = 9, face = "bold", hjust = .5))
    })
    patchwork::wrap_plots(plots, nrow = 1) +
      patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom")
  }
  save_paper(side("shd", lower_better("SHD")), out_dir, "e2-shd", text_width, height + .4)
  save_paper(side("structural_exact_recovery",
                  higher_better("Share of graphs recovered exactly")),
             out_dir, "e2-exact", text_width, height + .4)
  # Appendix: share of LPCMCI runs that finished within 300 s.
  done <- e$done
  done$design <- paper_design(done$M2prob)
  p <- ggplot(done, aes(n, lpcmci_finished, colour = design, shape = design)) +
    geom_line(linewidth = .45) + geom_point(size = 1.4) +
    facet_grid(order ~ d, labeller = labeller(d = label_d, order = label_order)) +
    scale_x_log10(breaks = c(400, 1600, 6400), labels = c("400", "1,600", "6,400"),
                    expand = expansion(mult = .12)) +
    scale_y_continuous(limits = c(0, 1)) +
    scale_colour_manual(values = c("#52514e", "#0072B2"), name = NULL) +
    scale_shape_manual(values = c(16, 17), name = NULL) +
    paper_theme(8.5) + labs(x = "Series length n", y = "LPCMCI finished within 300 s")
  save_paper(p, out_dir, "e2-lpcmci", text_width * .75, height)
  write.csv(m, file.path(out_dir, "e2-means.csv"), row.names = FALSE)

  # Weak learning: restricted SEP of GLIP and mu-FCI, d by design.
  if (weak_dir != "-") {
    w <- read.csv(file.path(weak_dir, "methods.csv"))
    w <- w[w$scope == "weak" & w$profile == "primary" & w$available, ]
    w$separation_exact_recovery <- as.numeric(as.logical(w$separation_exact_recovery))
    wm <- do.call(rbind, lapply(c("sep", "separation_exact_recovery"), function(metric) {
      a <- aggregate(w[[metric]], w[c("d", "n", "M2prob", "method")], function(v)
        c(mean = mean(v), se = sd(v) / sqrt(length(v)), cases = length(v)))
      cbind(a[1:4], as.data.frame(a$x), metric = metric)
    }))
    wm$method <- factor(wm$method, levels = c("GLIP", "PC"))
    wm$design <- factor(ifelse(wm$M2prob == 0, "Fully\nobserved", "Partially\nobserved"),
                        levels = c("Fully\nobserved", "Partially\nobserved"))
    wm$lower <- pmax(wm$mean - 1.96 * wm$se, 0)
    wm$upper <- wm$mean + 1.96 * wm$se
    p <- ggplot(wm[wm$metric == "sep", ], aes(n, mean, colour = method, shape = method)) +
      geom_line(linewidth = .45) + geom_point(size = 1.2) +
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = .3) +
      facet_grid(design ~ d, labeller = labeller(d = label_d), scales = "free_y") +
      scale_x_log10(breaks = c(400, 1600, 6400), labels = c("400", "1,600", "6,400"),
                    expand = expansion(mult = .12)) +
      method_scales() + paper_theme(8) +
      labs(x = "Series length n", y = lower_better("Restricted SEP"))
    save_paper(p, out_dir, "e2-weak", text_width, 2.8)
    write.csv(wm, file.path(out_dir, "e2-weak-means.csv"), row.names = FALSE)
  }
}

# ---- p-value quality under persistence ----------------------------------------

# Type I error (exact nulls) and type II error of the F-tests and of LPCMCI's
# partial-correlation test against the persistence of the VAR(1), from
# inst/results/pvalue-quality-radius/summary.csv.
paper_pq <- function(summary_csv, out_dir) {
  x <- read.csv(summary_csv)
  x <- x[x$zset == "all" & x$alpha == .01, ]
  lev <- c("fixed", "r0.9", "r0.95", "r0.99")
  x$setting <- factor(x$setting, levels = lev,
                      labels = c("fixed", "0.9", "0.95", "0.99"))
  x$family <- factor(x$family, levels = c("F", "ParCorr"))
  family_labels <- c(expression("F-test (" * mu * "-GLIP, " * mu * "-FCI)"),
                     "partial correlation (LPCMCI)")
  long <- rbind(
    data.frame(x[c("family", "setting", "d", "n")], measure = "Type I error",
               value = x$type1, se = x$type1_se),
    data.frame(x[c("family", "setting", "d", "n")], measure = "Type II error",
               value = x$type2, se = x$type2_se))
  long$d <- factor(paste("d =", long$d))
  nominal <- data.frame(measure = "Type I error", y = .01)
  # Arrows towards better tests (lower error) in the facet labels.
  label_measure <- as_labeller(c(
    "Type I error" = "'Type I error'~symbol('\\257')",
    "Type II error" = "'Type II error'~symbol('\\257')"
  ), default = label_parsed)
  p <- ggplot(long, aes(setting, value, colour = family, shape = d,
                        group = interaction(family, d))) +
    geom_hline(data = nominal, aes(yintercept = y), linetype = "dashed",
               colour = "#52514e", linewidth = .3) +
    geom_line(linewidth = .4) + geom_point(size = 1.4) +
    geom_errorbar(aes(ymin = pmax(value - 1.96 * se, 0), ymax = value + 1.96 * se),
                  width = 0, linewidth = .3) +
    facet_grid(measure ~ n, scales = "free_y",
               labeller = labeller(n = label_n, measure = label_measure)) +
    scale_colour_manual(values = unname(method_colours[c("GLIP", "LPCMCI")]), labels = family_labels, name = NULL) +
    scale_shape_manual(values = c(16, 17), name = NULL) +
    paper_theme(8.5) + theme(legend.box = "vertical",
                             strip.text.y = element_text(angle = 0, hjust = 0)) +
    labs(x = "Data-generating VAR(1): fixed coefficients or spectral radius",
         y = expression(alpha == 0.01))
  save_paper(p, out_dir, "pq-radius", text_width, 3.6)
}

# ---- Size of the encoding ------------------------------------------------------

paper_size <- function(sizes_csv, out_dir) {
  x <- read.csv(sizes_csv)
  x$learning <- factor(ifelse(x$learning == "full", "full learning, |Z| <= d - 2",
                              "weak learning, |Z| <= 1"),
                       levels = c("full learning, |Z| <= d - 2", "weak learning, |Z| <= 1"))
  # Linear constraints are within a few percent of the variables (table only).
  long <- rbind(data.frame(x[c("d", "learning")], what = "variables", value = x$variables),
                data.frame(x[c("d", "learning")], what = "tests", value = x$tests))
  long$what <- factor(long$what, levels = c("variables", "tests"))
  learning_labels <- c(expression("full learning, |" * Z * "|" <= d - 2),
                       expression("weak learning, |" * Z * "|" <= 1))
  p <- ggplot(long, aes(d, value, colour = learning, linetype = what, shape = learning)) +
    geom_line(linewidth = .45) + geom_point(size = 1.1) +
    scale_y_log10(breaks = 10^(1:8), labels = function(v) format(v, big.mark = ",", scientific = FALSE, trim = TRUE)) +
    scale_x_continuous(breaks = c(3, 5, 10, 15, 20, 25, 30)) +
    scale_colour_manual(values = c("#0072B2", "#D55E00"), labels = learning_labels, name = NULL) +
    scale_shape_manual(values = c(16, 17), labels = learning_labels, name = NULL) +
    scale_linetype_manual(values = c("solid", "dashed"),
                          labels = c("variables", expression("tests |" * Q * "|")), name = NULL) +
    paper_theme(8.5) + theme(legend.box = "vertical") +
    labs(x = "Number of processes d", y = "Count (log scale)")
  save_paper(p, out_dir, "size", text_width * .75, 3.4)
  # Table: selected dimensions.
  sel <- x[(x$learning == levels(x$learning)[1] & x$d %in% c(3:6, 8, 10, 12)) |
             (x$learning == levels(x$learning)[2] & x$d %in% c(3, 5, 8, 10, 15, 20, 25, 30)), ]
  big <- function(v) formatC(v, format = "d", big.mark = ",")
  lines <- c("\\begin{tabular}{lr rrrrr}\\toprule",
             "Learning & $d$ & Tests $|\\mathcal Q|$ & Edge binaries & Variables & Linear constraints & Min constraints\\\\\\midrule")
  for (i in seq_len(nrow(sel))) {
    r <- sel[i, ]
    first <- i == 1 || sel$learning[i] != sel$learning[i - 1]
    lines <- c(lines, paste0(
      if (first) (if (r$learning == levels(x$learning)[1]) "Full" else "Weak") else "", " & ", r$d, " & ",
      big(r$tests), " & ", big(r$edge_binaries), " & ", big(r$variables), " & ",
      big(r$linear), " & ", big(r$general), "\\\\",
      if (i < nrow(sel) && sel$learning[i + 1] != r$learning) "\\midrule" else ""))
  }
  writeLines(c(lines, "\\bottomrule\\end{tabular}"), file.path(out_dir, "size.tex"))
  cat("size.tex\n")
}

# ---- Run ---------------------------------------------------------------------

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 4L && args[1L] == "e1") {
    paper_e1(args[2L], args[3L], args[4L])
  } else if (length(args) == 6L && args[1L] == "e3") {
    paper_e3(args[2L], args[3L], args[4L], args[5L], args[6L])
  } else if (length(args) >= 4L && args[1L] == "e2") {
    paper_e2(args[2L], args[3L], args[-(1:3)])
  } else if (length(args) == 3L && args[1L] == "pq") {
    paper_pq(args[2L], args[3L])
  } else if (length(args) == 3L && args[1L] == "size") {
    paper_size(args[2L], args[3L])
  } else {
    stop("Usage: e1 <fig> <tab> <out> | e3 <fig> <tab> <subsets> <drift> <out> | size <sizes.csv> <out>")
  }
}
