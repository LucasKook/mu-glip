### Simulation study: learn_dmg (MIP) vs. dmg_oracle_learn under oracle errors
### Pure R; full conditioning (d - 2), directed cycles and bidirected edges
### Run from repo root: make dmg-corrupted-pval (report only:
### make dmg-corrupted-pval-report), or
###   Rscript inst/code/dmg-corrupted-pval.R [n_seeds nsim wt threads rates \
###     odir ds M2probs alpha M1prob]
### Vector arguments are comma-separated.
### Binary p-values encode oracle decisions, not calibrated statistical
### p-values.

# Execution guards let unit tests source the helpers without running the grid.
if (sys.nframe() == 0L) {
  devtools::load_all()
  library("ggplot2")

  ### Args
  report_only <- Sys.getenv("DMG_CORRUPTED_REPORT_ONLY") == "1"

  ### CLI-ARGS
  args <- commandArgs(trailingOnly = TRUE)
  n_seeds <- darg(as.integer(args[1]), 10L) # number of random graphs
  nsim <- darg(as.integer(args[2]), 1L) # corruption replicates per graph
  wt <- darg(as.numeric(args[3]), 60) # walltime per optimizer call (seconds)
  threads <- darg(as.integer(args[4]), 4L) # Gurobi threads (serial grid)
  rates <- sort(unique(as.numeric(strsplit(
    darg(args[5], "0,0.05,0.1,0.15,0.2,0.25,0.3"), ",",
    fixed = TRUE
  )[[1]]))) # flip probabilities among eligible tests
  odir <- darg(args[6], "inst/results/dmg-corrupted-pval-g10") # output dir
  ds <- as.numeric(strsplit(
    darg(args[7], "3,4"), ",",
    fixed = TRUE
  )[[1]]) # node counts
  M2probs <- as.numeric(strsplit(
    darg(args[8], "0,0.3"), ",",
    fixed = TRUE
  )[[1]]) # bidirected densities
  alpha <- darg(as.numeric(args[9]), 0.01) # shared PC / GLIP test threshold
  M1prob <- darg(as.numeric(args[10]), 0.3) # directed-edge density
  stopifnot(
    n_seeds > 0, nsim > 0, wt > 0, threads > 0,
    length(rates) > 1, all(is.finite(rates)), all(rates >= 0 & rates <= 1),
    0 %in% rates,
    all(is.finite(ds)), all(ds >= 2 & ds == as.integer(ds)),
    !anyDuplicated(ds),
    all(is.finite(M2probs)), all(M2probs >= 0 & M2probs <= 1),
    !anyDuplicated(M2probs),
    is.finite(alpha), alpha > 0, alpha < 1,
    is.finite(M1prob), M1prob >= 0, M1prob <= 1
  )
  trafo <- function(x) as.numeric(x <= alpha)

  ### Output
  config <- list(
    version = 1L, seeds = n_seeds, reps = nsim, seconds = wt,
    threads = threads, rates = rates, dims = ds, M2prob = M2probs,
    M1prob = M1prob,
    alpha = alpha, max_size = "d-2", weight_type = "const"
  )
  dir.create(odir, recursive = TRUE, showWarnings = FALSE)
  for (sub in c("cases", "logs")) {
    dir.create(file.path(odir, sub), showWarnings = FALSE)
  }
  # A changed configuration requires a new output directory.
  cf <- file.path(odir, "configuration.rds")
  if (file.exists(cf)) {
    stopifnot(identical(config, readRDS(cf)))
  } else {
    saveRDS(config, cf)
  }
  jobs <- expand.grid(
    d = ds, M2prob = M2probs, seed = seq_len(n_seeds),
    rep = seq_len(nsim), regime = c("fp", "fn", "mixed"), rate = rates,
    stringsAsFactors = FALSE
  )
  jobs$id <- with(jobs, paste0(
    "d", d, "_bid", M2prob, "_s", seed, "_r", rep, "_", regime, "_p", rate
  ))
  files <- file.path(odir, "cases", paste0(jobs$id, ".rds"))
  write.csv(jobs, file.path(odir, "planned-cases.csv"), row.names = FALSE)
}

# ---- Helpers -----------------------------------------------------------------

# Order-independent key per test: "from|to|given" with sorted conditioning set.
# Ordered endpoints matter for mu-separation.
dmg_query_key <- function(tests) {
  given <- vapply(strsplit(tests$given, ",", fixed = TRUE), function(z) {
    paste(sort(z[nzchar(z)]), collapse = ",")
  }, character(1))
  paste(tests$from, tests$to, given, sep = "|")
}

# Flip binary oracle decisions: FP flips nulls (p = 1), FN flips dependencies
# (p = 0), mixed flips any test. Sorting keys makes flips independent of table
# order; the same uniforms across rates/regimes give nested perturbations.
# Returns corrupted tests plus keys, uniforms, eligible and flipped indicators.
dmg_corrupt <- function(tests, regime, rate, seed) {
  stopifnot(
    regime %in% c("fp", "fn", "mixed"), length(rate) == 1L,
    is.finite(rate), rate >= 0, rate <= 1, all(tests$p.value %in% 0:1)
  )
  key <- dmg_query_key(tests)
  stopifnot(!anyDuplicated(key))
  set.seed(seed)
  u <- runif(nrow(tests))[match(key, sort(key))]
  null <- tests$p.value == 1
  eligible <- switch(regime,
    fp = null,
    fn = !null,
    mixed = rep(TRUE, length(null))
  )
  flipped <- eligible & u < rate
  corrupted <- tests
  corrupted$p.value[flipped] <- 1 - corrupted$p.value[flipped]
  list(
    tests = corrupted, key = key, uniform = u,
    eligible = eligible, flipped = flipped
  )
}

# Plain DMG (M1, M2) with entries rounded to 0/1; solver output may carry
# small numerical deviations from integers.
dmg_plain <- function(G) {
  stopifnot(
    all(is.finite(c(G$M1, G$M2))),
    all(abs(c(G$M1, G$M2) - round(c(G$M1, G$M2))) < 1e-5)
  )
  list(M1 = round(G$M1), M2 = round(G$M2))
}

# Full-conditioning (d - 2) mu-separation bank of a graph, by brute force.
dmg_bank <- function(G) {
  G <- dmg_plain(G)
  compute_oracle_separations_summary_graph(G, nrow(G$M1) - 2L, method = "brute")
}

# p-values of `tests` in the query order of `reference`; both banks must
# contain exactly the same queries.
dmg_align <- function(tests, reference) {
  i <- match(dmg_query_key(reference), dmg_query_key(tests))
  stopifnot(!anyNA(i), nrow(tests) == nrow(reference))
  tests$p.value[i]
}

# Maximal representative of a graph, learned from its own consistent bank.
dmg_canonical <- function(G, alpha = 0.01) {
  dmg_oracle_learn(
    dmg_bank(G), rownames(G$M1),
    alpha = alpha, potential_step = TRUE
  )
}

# SHD: off-diagonal directed differences plus unique bidirected differences.
dmg_shd <- function(G, H) {
  a <- abs(G$M1 - H$M1)
  diag(a) <- 0
  sum(a) + sum(abs(G$M2 - H$M2)[upper.tri(a)])
}

# ---- Simulation loop ---------------------------------------------------------

if (sys.nframe() == 0L) {
  # Serial runner; saved cases are skipped, report-only never solves.
  for (i in seq_len(nrow(jobs))) {
    if (file.exists(files[i]) || report_only) next
    j <- jobs[i, ]
    cat("[", i, "/", nrow(jobs), "]", j$id, "\n")
    flush.console()
    V <- paste0("X", seq_len(j$d))
    graph_seed <- 10000L + 1000L * j$d + j$seed
    error_seed <- 90000L + 1000L * j$seed + j$rep
    set.seed(graph_seed)
    G <- random_dmg(j$d, M1prob, j$M2prob, diag = TRUE, V = V)
    oracle <- dmg_bank(G)
    reference <- dmg_oracle_learn(oracle, V, alpha, potential_step = TRUE)
    stopifnot(identical(dmg_align(dmg_bank(reference), oracle), oracle$p.value))
    bank <- dmg_corrupt(oracle, j$regime, j$rate, error_seed)
    pc_raw <- dmg_oracle_learn(bank$tests, V, alpha, potential_step = TRUE)
    pc <- dmg_canonical(pc_raw, alpha)
    # Canonical PC is feasible and uses only the shared corrupted evidence.
    fit <- dmg_optim(bank$tests,
      d = j$d, max_size = j$d - 2L, V = V,
      trafo = trafo, warmstart = pc,
      gurobi_args = list(
        TimeLimit = wt, Threads = threads, Seed = 1L,
        OutputFlag = 0L, LogFile = file.path(odir, "logs", paste0(j$id, ".log"))
      )
    )
    sol <- attr(fit, "optim")
    if (is.null(sol$x) || !is.finite(sol$objval)) {
      stop("No feasible solution: ", j$id)
    }
    # Independent check: the GLIP objective is its mismatch on the shared bank.
    learned <- dmg_plain(fit)
    dep <- dmg_align(dmg_bank(learned), oracle)
    stopifnot(abs(sum(dep != bank$tests$p.value) - sol$objval) < 1e-5)
    saved <- list(
      job = j, graph_seed = graph_seed, error_seed = error_seed,
      truth = G, reference = reference, oracle = oracle, bank = bank,
      pc_raw = pc_raw, pc = pc, glip = learned,
      solver = sol[c("status", "objval", "objbound", "mipgap", "runtime")]
    )
    # Atomic checkpoint: a partial file is never visible under the final name.
    saveRDS(saved, paste0(files[i], ".tmp"))
    stopifnot(file.rename(paste0(files[i], ".tmp"), files[i]))
  }

  # ---- Evaluation and replay audit -------------------------------------------

  coverage <- cbind(jobs, saved = file.exists(files))
  write.csv(coverage, file.path(odir, "coverage.csv"), row.names = FALSE)
  rows <- audits <- list()
  for (i in which(coverage$saved)) {
    s <- readRDS(files[i])
    j <- jobs[i, ]
    # Regenerate truth, corruption and PC from seeds; no optimization.
    set.seed(s$graph_seed)
    regenerated <- random_dmg(
      j$d, M1prob, j$M2prob, TRUE, paste0("X", seq_len(j$d))
    )
    replay <- dmg_corrupt(
      dmg_bank(regenerated), j$regime, j$rate, s$error_seed
    )
    V_saved <- rownames(s$truth$M1)
    stopifnot(
      identical(s$job, j), identical(regenerated, s$truth),
      identical(replay, s$bank),
      identical(s$oracle, dmg_bank(s$truth)),
      identical(
        s$reference,
        dmg_oracle_learn(s$oracle, V_saved, alpha, potential_step = TRUE)
      ),
      identical(
        s$pc_raw,
        dmg_oracle_learn(replay$tests, V_saved, alpha, potential_step = TRUE)
      ),
      identical(s$pc, dmg_canonical(s$pc_raw, alpha))
    )
    for (method in c("PC", "GLIP")) {
      H <- s[[tolower(method)]]
      p <- dmg_align(dmg_bank(H), s$oracle)
      loss <- sum(p != replay$tests$p.value)
      if (method == "GLIP") {
        stopifnot(abs(loss - s$solver$objval) < 1e-5)
        if (s$solver$status == "OPTIMAL") {
          stopifnot(abs(loss - s$solver$objbound) < 1e-5)
        }
      }
      if (j$rate == 0) stopifnot(dmg_shd(s$pc, s$reference) == 0)
      rows[[length(rows) + 1L]] <- cbind(j, data.frame(
        method = method, alpha = alpha, M1prob = M1prob,
        tests = nrow(s$oracle), eligible = sum(replay$eligible),
        eligible_fraction = mean(replay$eligible),
        fp = sum(replay$flipped & s$oracle$p.value == 1),
        fn = sum(replay$flipped & s$oracle$p.value == 0),
        corrupted_fraction = mean(replay$flipped),
        shd = dmg_shd(H, s$reference),
        sep = mean(p != s$oracle$p.value), objective = loss,
        status = if (method == "GLIP") s$solver$status else NA_character_,
        gap = if (method == "GLIP" && !is.null(s$solver$mipgap)) {
          s$solver$mipgap
        } else {
          NA_real_
        }
      ))
    }
    audits[[length(audits) + 1L]] <- data.frame(id = j$id, verified = TRUE)
  }
  if (!length(rows)) stop("No saved cases to report")
  results <- do.call(rbind, rows)
  write.csv(results, file.path(odir, "results.csv"), row.names = FALSE)
  write.csv(
    do.call(rbind, audits), file.path(odir, "validation.csv"),
    row.names = FALSE
  )

  # ---- Summary tables and figures --------------------------------------------

  # Average corruption replicates within graph before computing Monte Carlo SE.
  long <- rbind(
    transform(results, metric = "SHD", value = shd),
    transform(results, metric = "SEP (%)", value = 100 * sep)
  )
  pg <- aggregate(
    cbind(value, corrupted_fraction) ~
      d + M2prob + seed + regime + rate + method + metric,
    long, mean
  )
  strata <- c("d", "M2prob", "regime", "rate", "method", "metric")
  group <- interaction(pg[strata], drop = TRUE)
  summary <- do.call(rbind, lapply(split(pg, group), function(x) {
    cbind(x[1, strata],
      graphs = nrow(x), fraction = mean(x$corrupted_fraction),
      mean = mean(x$value),
      se = if (nrow(x) > 1) sd(x$value) / sqrt(nrow(x)) else NA_real_
    )
  }))
  write.csv(summary, file.path(odir, "summary.csv"), row.names = FALSE)
  write.csv(pg, file.path(odir, "per-graph.csv"), row.names = FALSE)
  plots <- list()
  for (d in ds) {
    a <- summary[summary$d == d, ]
    b <- pg[pg$d == d, ]
    a$design <- paste0("Bidirected probability = ", a$M2prob)
    b$design <- paste0("Bidirected probability = ", b$M2prob)
    p <- ggplot(a, aes(fraction, mean, color = method, group = method)) +
      geom_line(data = b, aes(
        x = corrupted_fraction, y = value,
        group = interaction(method, seed)
      ), linewidth = .2, alpha = .25) +
      geom_line() +
      geom_point() +
      geom_errorbar(
        aes(ymin = mean - se, ymax = mean + se),
        width = .005, na.rm = TRUE
      ) +
      facet_grid(metric + design ~ regime, scales = "free_y") +
      theme_bw() +
      scale_color_manual(values = c(GLIP = "#0072B2", PC = "#D55E00")) +
      labs(
        title = paste0("Summary DMG oracle corruption: d = ", d),
        subtitle = paste0(
          "Full conditioning; constant-weight GLIP vs maximal PC ",
          "representative"
        ),
        x = "Realized fraction of corrupted oracle tests", y = "Error",
        caption = paste0(
          "Thin lines: graph means over error replicates. ",
          "Points: graph means ±1 MC standard error.\n",
          "FP: nulls flipped; FN: dependencies flipped; mixed: all eligible. ",
          "SHD to maximal oracle representative.\n",
          "Binary oracle decisions; solver status/gaps and missing-case ",
          "coverage are saved in CSVs."
        )
      ) +
      theme(legend.position = "top", legend.title = element_blank())
    ggsave(
      file.path(odir, paste0("shd-sep-d", d, ".png")), p,
      width = 12, height = 9, dpi = 160
    )
    plots[[length(plots) + 1L]] <- p
  }
  pdf(file.path(odir, "shd-sep-dmg.pdf"), width = 12, height = 9)
  for (p in plots) print(p)
  dev.off()

  # ---- Reproducibility metadata ----------------------------------------------

  writeLines(capture.output(sessionInfo()), file.path(odir, "session-info.txt"))
  sources <- c(
    "inst/code/dmg-corrupted-pval.R", "R/dmg_optim.R",
    "R/dmg-oracle-learning.R", "R/graph-utils.R"
  )
  write.csv(
    data.frame(path = sources, md5 = unname(tools::md5sum(sources))),
    file.path(odir, "source-checksums.csv"),
    row.names = FALSE
  )
  writeLines(c(
    paste0(
      "Reproduce: make dmg-corrupted-pval; ",
      "report/audit only: make dmg-corrupted-pval-report."
    ),
    paste0(
      "Pure R: muglip dependencies, glip, gurobi (working licence), ",
      "ggplot2; no Python."
    ),
    paste0(
      "CLI: n_seeds nsim wt threads rates odir ds M2probs alpha M1prob ",
      "(vector arguments are comma-separated)."
    ),
    paste0(
      "Full conditioning d-2; M1prob=", M1prob, "; alpha=", alpha,
      " for both PC and GLIP; self loops included; PC potential step enabled."
    ),
    paste0(
      "PC is canonicalized from its own independence model, as in dmg-sim.R; ",
      "warm start uses this PC, never truth."
    ),
    paste0(
      "SHD: off-diagonal directed differences + unique bidirected ",
      "differences to maximal oracle representative."
    ),
    paste0(
      "SEP: fraction of ordered mu-separation tests disagreeing with truth, ",
      "computed by brute oracle."
    ),
    paste0(
      "FP flips nulls; FN flips dependencies; mixed flips all eligible ",
      "tests. Binary 0/1 encode decisions."
    ),
    paste0(
      "Sorted query keys share random uniforms across regimes/rates; ",
      "flips are nested. Both methods see identical tests."
    ),
    paste0(
      "Graphs can coincide across seeds. Error replicates are averaged ",
      "within seed before graph-level MC SE."
    ),
    paste0(
      "At rate zero regimes/reps repeat the same baseline; ",
      "do not pool these as independent observations."
    ),
    paste0(
      "Both methods use alpha; with binary oracle p-values every alpha ",
      "strictly between 0 and 1 gives identical decisions."
    ),
    paste0(
      "Checkpointed cases are skipped; changed configuration requires ",
      "a new output directory. Serial runner."
    ),
    paste0(
      "Report-only never solves; it regenerates truth/corruption/PC and ",
      "checks GLIP objective independently."
    ),
    paste0(
      "TIME_LIMIT incumbents do not prove optimality. See results.csv ",
      "status/gap and coverage.csv for absent cases."
    ),
    paste0(
      "Figures are descriptive; an interrupted/partial grid can have ",
      "unequal graph coverage."
    )
  ), file.path(odir, "README.txt"))
  cat(
    sum(coverage$saved), "/", nrow(jobs),
    "cases saved and verified in", odir, "\n"
  )
}
