### Rerun mu-GLIP of the paper's experiments with the cut encoding
### (dmg_cut_optim(), Python module glipcut). Results are kept separate from
### the paper's runs; inputs are the paper's data/evidence (E2, E3) or the
### seeds (E1). Same decisions (alpha .01, primary profile, unit weights), same
### PC warm start, same scoring (dmg_case_summary()) as the paper's fits; only
### the solver formulation and the time limit (argument) differ.
### Usage (repository root):
###   Rscript inst/code/dmg-cut-rerun.R plan <final_root> <subsets_csv> <out_root>
###   Rscript inst/code/dmg-cut-rerun.R run <out_root> <chunk> <n_chunks> <seconds> <threads>
###   Rscript inst/code/dmg-cut-rerun.R collect <out_root>
### plan: tasks.csv over E1 (<final_root>/oracle/design/fits.csv), E2 full
### (simulation-var{1..4}-r0p95-bid0p1) and E2 weak
### (simulation-var1-r0p95-bid0p1-weak; data in each run's data/<data_id>),
### and E3 (beijing-subsets/<subset>/preparation/evidence, all 62 windows of
### the 50 subsets in subsets_csv; variants GLIP, tie breaking (edge penalty
### 1 / (2 x #edges), member edges) and tie breaking + knowledge (no directed
### edge pollutant -> weather, member semantics)).
### run: tasks with (row - 1) %% n_chunks == chunk - 1; each saved as
### <out_root>/fits/<experiment>/<case_id>.rds (skipped if present; failures
### are saved too and not retried).
### collect: <out_root>/<experiment>.csv (one row per fit and method/variant).
### Needs GLIPCUT_PYTHON (gurobipy) and the Gurobi licence.

suppressMessages(devtools::load_all(quiet = TRUE))
for (f in c("dmg-evaluation.R", "dmg-test-decisions.R", "dmg-paired-learning.R",
            "dmg-fit-case.R", "dmg-corrupted-pval.R", "dmg-oracle-data.R")) {
  source(file.path("inst/code", f))
}
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]

# ---- Plan --------------------------------------------------------------------

if (mode == "plan") {
  root <- args[2]
  subsets <- read.csv(args[3], stringsAsFactors = FALSE)
  out <- args[4]
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  e1 <- read.csv(file.path(root, "oracle/design/fits.csv"), stringsAsFactors = FALSE)
  stopifnot(nrow(e1) == 6300L, all(e1$profile == "primary"))
  t1 <- data.frame(experiment = "E1", case_id = e1$case_id, d = e1$d,
    max_size = e1$max_size, path = "", subset = "", vars = "",
    graph_seed = e1$graph_seed, error_seed = e1$error_seed, M1prob = e1$M1prob,
    M2prob = e1$M2prob, regime = e1$regime, rate = e1$rate)
  sim <- function(run, exp) {
    f <- read.csv(file.path(root, run, "design/fits.csv"), stringsAsFactors = FALSE)
    stopifnot(all(f$profile == "primary"))
    data.frame(experiment = exp, case_id = f$case_id, d = f$d, max_size = f$max_size,
      path = file.path(root, run, "data", f$data_id, "case.rds"), subset = "",
      vars = "", graph_seed = NA, error_seed = NA, M1prob = NA, M2prob = f$M2prob,
      regime = "", rate = NA)
  }
  t2 <- do.call(rbind, c(
    lapply(1:4, function(p) sim(sprintf("simulation-var%d-r0p95-bid0p1", p),
                                sprintf("E2-var%d", p))),
    list(sim("simulation-var1-r0p95-bid0p1-weak", "E2-weak"))))
  t3 <- do.call(rbind, lapply(seq_len(nrow(subsets)), function(k) {
    s <- subsets$subset_id[k]
    ev <- list.files(file.path(root, "beijing-subsets", s, "preparation/evidence"),
                     "^years[12]_.*[.]rds$", full.names = TRUE)
    if (length(ev) != 62L) stop("Expected 62 evidence windows for ", s)
    data.frame(experiment = "E3", case_id = paste0(s, "_", sub("[.]rds$", "", basename(ev))),
      d = 4L, max_size = 2L, path = ev, subset = s, vars = subsets$vars[k],
      graph_seed = NA, error_seed = NA, M1prob = NA, M2prob = NA, regime = "", rate = NA)
  }))
  tasks <- rbind(t1, t2, t3)
  stopifnot(!anyDuplicated(paste(tasks$experiment, tasks$case_id)),
            all(tasks$path == "" | file.exists(tasks$path)))
  tasks$row <- seq_len(nrow(tasks))
  write.csv(tasks, file.path(out, "tasks.csv"), row.names = FALSE)
  print(table(tasks$experiment))
  quit(save = "no")
}

# ---- Run ---------------------------------------------------------------------

beijing_pollutants <- c("PM2.5", "PM10", "SO2", "NO2", "CO", "O3")
beijing_weather <- c("TEMP", "PRES", "DEWP", "WSPM")
beijing_knowledge <- function(V) {
  Fb <- matrix(0, length(V), length(V), dimnames = list(V, V))
  Fb[intersect(V, beijing_pollutants), intersect(V, beijing_weather)] <- 1
  if (any(Fb == 1)) Fb else NULL
}
tie_penalty <- function(d) 1 / (2 * (d * (d - 1) + d * (d - 1) / 2))

### dmg_cut_optim() with the argument interface dmg_solve_pair() uses
cut_optimizer <- function(tests, d, max_size, V, trafo, warmstart, gurobi_args,
                          weight_type, ...) {
  dmg_cut_optim(tests, d = d, max_size = max_size, V = V, trafo = trafo,
                warmstart = warmstart, weight_type = weight_type,
                gurobi_args = gurobi_args[c("TimeLimit", "Threads", "Seed")])
}

### E3 variants with the edge penalty (and knowledge): validated as in
### beijing-knowledge.R (objective = loss + penalty x member edges, member
### satisfies the knowledge, maximal element has the member's separations)
penalized <- function(pair, V, forbidden, seconds, threads) {
  eps <- tie_penalty(length(V))
  fit <- dmg_cut_optim(pair$decisions, d = length(V), max_size = length(V) - 2L,
    V = V, trafo = function(p) as.numeric(p <= .01), warmstart = pair$pc,
    gurobi_args = list(TimeLimit = seconds, Threads = threads, Seed = 1),
    forbidden = forbidden, edge_penalty = eps)
  sol <- attr(fit, "optim")
  if (is.null(fit$M1)) return(list(status = sol$status, failure = "no incumbent"))
  G <- dmg_pair_plain(fit)
  member <- dmg_pair_plain(attr(fit, "member"))
  if (!is.null(forbidden) && any(member$M1[forbidden == 1] != 0)) stop("Knowledge violated")
  bank <- dmg_pair_bank(G)
  if (dmg_separation_distance(bank, dmg_pair_bank(member))$count != 0L) {
    stop("Maximal element differs from the member")
  }
  loss <- dmg_pair_loss(bank, pair$decisions, .01)
  edges <- sum(member$M1) - length(V) + sum(member$M2[upper.tri(member$M2)])
  if (abs(loss + eps * edges - sol$objval) > 1e-5) stop("Objective mismatch")
  list(graph = G, member = member, loss = loss, edges = edges, status = sol$status,
       certified = isTRUE(sol$certified), objbound = sol$objbound, runtime = sol$runtime)
}

run_task <- function(tk, seconds, threads) {
  V <- if (tk$experiment == "E3") strsplit(tk$vars, ",", fixed = TRUE)[[1]] else
    paste0("X", seq_len(tk$d))
  reference <- NULL
  if (tk$experiment == "E1") {
    set.seed(tk$graph_seed)
    reference <- random_dmg(tk$d, tk$M1prob, tk$M2prob, diag = TRUE, V = V)
    tests <- dmg_corrupt(dmg_pair_bank(reference, tk$max_size), tk$regime, tk$rate,
                         tk$error_seed)$tests
  } else if (tk$experiment == "E3") {
    ev <- readRDS(tk$path)
    if (!identical(ev$V, V)) stop("Evidence has other processes")
    tests <- ev$tests
  } else {
    x <- readRDS(tk$path)
    tests <- x$tests[x$tests$size <= tk$max_size, ]
    reference <- x$graph
  }
  pair <- dmg_prepare_pair(tests, V, .01, "none", tk$max_size)
  solver_args <- list(TimeLimit = seconds, Threads = threads, Seed = 1,
                      MIPGap = 0, MIPGapAbs = 0)
  fit <- dmg_solve_pair(pair, solver_args = solver_args, cache_dir = tempdir(),
                        objective = "unit_mismatch", optimizer = cut_optimizer)
  summary <- dmg_case_summary(fit, reference)
  out <- list(task = tk, summary = summary, glip = fit$glip, pc = pair$pc,
              solver = fit$solver, failure = fit$failure)
  if (tk$experiment == "E3") {
    out$tb <- penalized(pair, V, NULL, seconds, threads)
    Fb <- beijing_knowledge(V)
    out$bk <- if (is.null(Fb)) NULL else penalized(pair, V, Fb, seconds, threads)
  }
  out
}

if (mode == "run") {
  out <- args[2]
  chunk <- as.integer(args[3])
  n_chunks <- as.integer(args[4])
  seconds <- as.numeric(args[5])
  threads <- as.integer(args[6])
  tasks <- read.csv(file.path(out, "tasks.csv"), stringsAsFactors = FALSE)
  mine <- tasks[(tasks$row - 1L) %% n_chunks == chunk - 1L, ]
  for (k in seq_len(nrow(mine))) {
    tk <- mine[k, ]
    target <- file.path(out, "fits", tk$experiment, paste0(tk$case_id, ".rds"))
    if (file.exists(target)) next
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    t0 <- Sys.time()
    res <- tryCatch(run_task(tk, seconds, threads),
                    error = function(e) list(task = tk, error = conditionMessage(e)))
    res$wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    res$settings <- list(seconds = seconds, threads = threads, encoding = "cut",
                         glipcut = utils::packageVersion("muglip"))
    saveRDS(res, paste0(target, ".tmp"))
    file.rename(paste0(target, ".tmp"), target)
    cat(format(Sys.time()), tk$experiment, tk$case_id,
        if (!is.null(res$error)) paste("ERROR", res$error) else res$solver$status,
        round(res$wall, 1), "\n")
  }
}

# ---- Collect -----------------------------------------------------------------

if (mode == "collect") {
  out <- args[2]
  for (e in list.files(file.path(out, "fits"))) {
    files <- list.files(file.path(out, "fits", e), "[.]rds$", full.names = TRUE)
    rows <- lapply(files, function(f) {
      r <- readRDS(f)
      base <- data.frame(experiment = e, case_id = r$task$case_id, wall = r$wall,
                         error = if (is.null(r$error)) NA_character_ else r$error)
      if (!is.null(r$error)) return(base)
      s <- cbind(base[rep(1, nrow(r$summary)), ], r$summary)
      for (v in c("tb", "bk")) {
        z <- r[[v]]
        if (is.null(z)) next
        s <- dplyr::bind_rows(s, cbind(base, data.frame(method = toupper(v),
          loss = if (is.null(z$loss)) NA else z$loss, status = z$status,
          objbound = if (is.null(z$objbound)) NA else z$objbound,
          runtime = if (is.null(z$runtime)) NA else z$runtime,
          edges = if (is.null(z$edges)) NA else z$edges)))
      }
      s
    })
    x <- dplyr::bind_rows(rows)
    write.csv(x, file.path(out, paste0(e, ".csv")), row.names = FALSE)
    cat(e, length(files), "fits;", sum(!is.na(x$error[!duplicated(x$case_id)])), "errors\n")
  }
}
