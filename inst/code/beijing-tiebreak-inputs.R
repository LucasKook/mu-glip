### Beijing air quality (E3): figure inputs with tie-broken mu-GLIP.
### mu-GLIP's optimum is not always unique (integer loss with constant
### weights); the paper's E3 results use the tie-breaking edge penalty of
### beijing-knowledge.R (fewest edges among the optimal classes). This script
### replaces the GLIP rows of the original E3 figure inputs by the tie-broken
### fits; mu-FCI and LPCMCI rows are kept (mu-FCI is checked to be identical).
### Usage: Rscript inst/code/beijing-tiebreak-inputs.R <knowledge_root> <out_dir>
###          [final_dir]
### Inputs: <knowledge_root> as written by beijing-knowledge.R (fit, summary,
### fullseries); the original E3 outputs in [final_dir] (default
### inst/results/final-20261021): beijing-subsets/summary-20261027 (subset
### summary), beijing-subsets/s01 (coverage), figures-20261026/E3 (E3-F1.csv) and
### beijing-subsets-fullseries/compare (E3-F4.csv). Writes
### <out_dir>/{subsets/per-subset.csv, fig/E3-F1.csv, drift/E3-F4.csv,
### single-subset.csv} and fits the single subset s01 at alpha = 0.001 with
### the tie breaker (<knowledge_root>/s01/fits-threshold-v2.rds).

beijing_tiebreak_inputs <- function(root, out_dir,
                                    final = "inst/results/final-20261021") {
  for (d in c("subsets", "fig", "drift")) {
    dir.create(file.path(out_dir, d), recursive = TRUE, showWarnings = FALSE)
  }
  same_rows <- function(a, b, cols) {
    a <- a[do.call(order, a[c("subset_id", "role")]), cols]
    b <- b[do.call(order, b[c("subset_id", "role")]), cols]
    isTRUE(all.equal(a, b, check.attributes = FALSE))
  }

  # ---- Per-subset stability (main text and two-year figure) -----------------
  orig <- read.csv(file.path(final, "beijing-subsets/summary-20261027/per-subset.csv"),
                   stringsAsFactors = FALSE)
  new <- read.csv(file.path(root, "summary/per-subset.csv"), stringsAsFactors = FALSE)
  cols <- c("subset_id", "role", "stable_share", "graph_distance", "sep", "unchanged")
  if (!same_rows(orig[orig$method == "PC", ], new[new$method == "PC", ], cols)) {
    stop("mu-FCI stability differs from the original run")
  }
  tb <- new[new$method == "GLIPTB", names(orig)]
  tb$method <- "GLIP"
  per <- rbind(orig[orig$method != "GLIP", ], tb)
  write.csv(per, file.path(out_dir, "subsets/per-subset.csv"), row.names = FALSE)

  # ---- Single subset: edge persistence and table rows ------------------------
  V <- c("PM2.5", "NO2", "TEMP", "WSPM")
  fits <- readRDS(file.path(root, "s01/fits-v2.rds"))
  plan <- local({
    cov <- read.csv(file.path(final, "beijing-subsets/s01/analysis-selected/coverage.csv"),
                    stringsAsFactors = FALSE)
    cov <- cov[cov$profile == "primary", ]
    data.frame(case_id = cov$case_id, window_id = cov$window_id, role = cov$role,
               profile = "primary", alpha = .01, objective = "unit_mismatch",
               start_date = cov$start_date, end_date = cov$end_date,
               seconds = 300, threads = 1L, stringsAsFactors = FALSE)
  })
  # Tie-broken fits at alpha = 0.001 (threshold profile).
  thr_path <- file.path(root, "s01/fits-threshold-v2.rds")
  if (!file.exists(thr_path)) {
    solver_args <- list(TimeLimit = 300, Threads = 1L, Seed = 1L, MIPGap = 0, MIPGapAbs = 0)
    thr <- lapply(plan$case_id, function(id) {
      ev <- readRDS(file.path(root, "s01/evidence", paste0(sub("_primary$", "", id), ".rds")))
      pair <- dmg_prepare_pair(ev$tests, V, alpha = .001, adjustment = "none")
      fit <- beijing_glip_penalized(pair, V, NULL, solver_args,
                                    file.path(root, "constraint-cache"), id, alpha = .001)
      if (!fit$certified) stop("Not certified: ", id)
      list(pc = dmg_metric_graph(lapply(pair$pc, round), V), tb = fit$graph)
    })
    names(thr) <- plan$case_id
    saveRDS(thr, thr_path)
  }
  thr <- readRDS(thr_path)
  profiles <- list(
    primary = lapply(fits$windows[plan$case_id], function(w) list(PC = w$pc, GLIP = w$tb)),
    threshold = lapply(thr, function(w) list(PC = w$pc, GLIP = w$tb))
  )
  e1 <- read.csv(file.path(final, "figures-20261026/E3/E3-F1.csv"), stringsAsFactors = FALSE)
  rows <- list()
  persist <- list()
  for (prof in names(profiles)) {
    pl <- plan
    pl$profile <- prof
    pl$alpha <- if (prof == "threshold") .001 else .01
    st <- beijing_stability_summary(pl, profiles[[prof]], methods = c("PC", "GLIP"), V = V)
    p <- st$edge_persistence[st$edge_persistence$population == "available", ]
    persist[[prof]] <- p
    ch <- st$chronological_changes[st$chronological_changes$complete, ]
    for (role in c("primary", "sensitivity")) {
      for (m in c("GLIP", "PC")) {
        ids <- pl$case_id[pl$role == role]
        g <- lapply(profiles[[prof]][ids], `[[`, m)
        z <- ch[ch$role == role & ch$method == m, ]
        rows[[length(rows) + 1L]] <- data.frame(
          role = role, profile = prof, method = m,
          directed = mean(vapply(g, function(G) sum(G$M1) - sum(diag(G$M1)), 0)),
          bidirected = mean(vapply(g, function(G) sum(G$M2[upper.tri(G$M2)]), 0)),
          unchanged = mean(z$graph_distance == 0), distance = mean(z$graph_distance),
          sep_change = mean(z$sep),
          identical_to_pc = if (m == "GLIP") mean(vapply(ids, function(id) {
            a <- profiles[[prof]][[id]]
            identical(unname(a$GLIP$M1), unname(a$PC$M1)) &&
              identical(unname(a$GLIP$M2), unname(a$PC$M2))
          }, TRUE)) else NA_real_
        )
      }
    }
  }
  single <- do.call(rbind, rows)
  write.csv(single, file.path(out_dir, "single-subset.csv"), row.names = FALSE)
  # Persistence figure input: replace GLIP rows (primary and threshold).
  p_new <- do.call(rbind, lapply(names(persist), function(prof) {
    p <- persist[[prof]][persist[[prof]]$method == "GLIP", ]
    p$profile <- prof
    p$edge <- paste(p$from, ifelse(p$type == "directed", "->", "<->"), p$to)
    p
  }))
  keep <- !(e1$method == "GLIP" & e1$profile %in% c("primary", "threshold"))
  pc_old <- e1[e1$method == "PC" & e1$profile == "primary" & e1$role == "primary", ]
  pc_new <- persist$primary[persist$primary$method == "PC" & persist$primary$role == "primary", ]
  pc_new$edge <- paste(pc_new$from, ifelse(pc_new$type == "directed", "->", "<->"), pc_new$to)
  if (!isTRUE(all.equal(pc_old$persistence[order(pc_old$edge)],
                        pc_new$persistence[order(pc_new$edge)]))) {
    stop("mu-FCI persistence differs from the original run")
  }
  common <- intersect(names(e1), names(p_new))
  f1 <- rbind(e1[keep, common], p_new[, common])
  write.csv(f1, file.path(out_dir, "fig/E3-F1.csv"), row.names = FALSE)

  # ---- Drift to the full-series graph ----------------------------------------
  f4 <- read.csv(file.path(final, "beijing-subsets-fullseries/compare/E3-F4.csv"),
                 stringsAsFactors = FALSE)
  d <- read.csv(file.path(root, "summary/drift-per-window.csv"), stringsAsFactors = FALSE)
  se <- function(x) sd(x) / sqrt(length(x))
  agg <- function(m) {
    z <- d[d$method == m, ]
    do.call(rbind, lapply(split(z, z$window_id), function(w) data.frame(
      window_id = w$window_id[1], method = m, subsets = nrow(w),
      edges_mean = mean(w$edges_window), edges_se = se(w$edges_window),
      full_edges_mean = mean(w$edges_full),
      graph_distance_mean = mean(w$shd), graph_distance_se = se(w$shd),
      sep_mean = mean(w$sep), sep_se = se(w$sep))))
  }
  pc <- agg("PC")
  chk <- merge(pc, f4[f4$method == "PC", ], by = "window_id")
  if (nrow(chk) != sum(f4$method == "PC") ||
      max(abs(chk$sep_mean.x - chk$sep_mean.y)) > 1e-12) {
    stop("mu-FCI drift differs from the original comparison")
  }
  g <- agg("GLIPTB")
  g$method <- "GLIP"
  meta <- unique(f4[c("window_id", "role", "start_date", "end_date", "mid_date")])
  g <- merge(meta, g, by = "window_id")[names(f4)]
  f4 <- rbind(f4[f4$method != "GLIP", ], g)
  write.csv(f4, file.path(out_dir, "drift/E3-F4.csv"), row.names = FALSE)
  print(single, digits = 3, row.names = FALSE)
  invisible(list(per = per, single = single, persistence = f1, drift = f4))
}

if (sys.nframe() == 0L) {
  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% 2:3) stop("Usage: <knowledge_root> <out_dir> [final_dir]")
  devtools::load_all(quiet = TRUE)
  for (f in c("dmg-evaluation.R", "dmg-test-decisions.R", "dmg-paired-learning.R",
              "beijing-stability-analysis.R", "beijing-knowledge.R")) {
    source(file.path("inst/code", f))
  }
  beijing_tiebreak_inputs(args[1L], args[2L],
                          final = if (length(args) == 3L) args[3L] else "inst/results/final-20261021")
}
