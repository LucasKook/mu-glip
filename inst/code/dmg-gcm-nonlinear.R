### Nonlinear VAR(1) with a nonparametric Granger test (paper appendix).
### mu-GLIP and mu-FCI on the same decisions of the time-series GCM test
### (comets::gcm, random-forest regressions on lags); the classical F-test on
### the same lag matrices is fitted as a reference.
### Usage (repo root):
###   Rscript inst/code/dmg-gcm-nonlinear.R <out_dir> [graphs=50] [cores=8] \
###     [d=3,4] [n=1000,4000] [lags=5] [trees=200] [seconds=60]
### One checkpoint per case in <out_dir>/cases (skipped if present), then
### <out_dir>/results.csv (one row per case x test x method).

devtools::load_all(quiet = TRUE)
for (f in c("dmg-evaluation.R", "dmg-test-decisions.R", "dmg-paired-learning.R",
            "dmg-fit-case.R")) {
  source(file.path("inst/code", f))
}

# ---- CLI-ARGS ----------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
darg <- function(i, default) if (length(args) >= i) args[i] else default
out <- darg(1, "inst/results/gcm-nonlinear")
n_graphs <- as.integer(darg(2, 50))
cores <- as.integer(darg(3, 8))
dims <- as.integer(strsplit(darg(4, "3,4"), ",")[[1]])
ns <- as.integer(strsplit(darg(5, "1000,4000"), ",")[[1]])
n_lags <- as.integer(darg(6, 5))
trees <- as.integer(darg(7, 200))
seconds <- as.numeric(darg(8, 60))
alpha <- .01
dir.create(file.path(out, "cases"), recursive = TRUE, showWarnings = FALSE)
cache_dir <- file.path(out, "constraint-cache")
dir.create(cache_dir, showWarnings = FALSE)

# ---- Data-generating process -------------------------------------------------

# Nonlinear VAR(1) on the latent-augmented graph (one latent per bidirected
# edge). Observed: X_j,t = a X_j,t-1 + sum_k b_kj g(X_k,t-1) + eps; latent:
# L_t = .9 L_t-1 + eps. g(x) = tanh(2x) is bounded, so the process is
# stationary, and nonlinear, so the linear F-test is misspecified. A monotone
# link is needed: the GCM tests the expected conditional covariance, which is
# close to zero for symmetric non-monotone links. |b| ~ U[.5, 1], random sign.
link <- function(x) tanh(2 * x)

simulate_nonlinear <- function(G, n, seed, burnin = 200L) {
  set.seed(seed)
  G_aug <- createD0(G)
  d <- nrow(G$M1)
  p <- nrow(G_aug$M1)
  B <- G_aug$M1
  diag(B) <- 0
  B[B != 0] <- runif(sum(B != 0), .5, 1) * sample(c(-1, 1), sum(B != 0), TRUE)
  a <- c(rep(.5, d), rep(.9, p - d))
  X <- matrix(0, n + burnin, p)
  X[1, ] <- rnorm(p)
  for (t in 2:(n + burnin)) {
    X[t, ] <- a * X[t - 1, ] + drop(link(X[t - 1, ]) %*% B) + rnorm(p)
  }
  X <- X[-seq_len(burnin), seq_len(d), drop = FALSE]
  colnames(X) <- rownames(G$M1)
  X
}

# ---- Tests -------------------------------------------------------------------

lagmat <- function(x, L) {
  n <- length(x)
  sapply(seq_len(L), function(l) x[(L + 1 - l):(n - l)])
}

# Query (from, to, given): response X_to,t; tested lags of `from`; conditioning
# on lags of `to` and of `given` (the same lag matrices for both tests).
run_tests <- function(X, max_size, L) {
  V <- colnames(X)
  q <- dmg_query_bank(V, max_size)
  lag <- lapply(V, function(v) lagmat(X[, v], L))
  names(lag) <- V
  y_all <- X[(L + 1):nrow(X), , drop = FALSE]
  res <- lapply(seq_len(nrow(q)), function(r) {
    from <- q$from[r]
    to <- q$to[r]
    given <- if (nzchar(q$given[r])) strsplit(q$given[r], ",")[[1]] else character()
    Y <- y_all[, to]
    Xm <- lag[[from]]
    Z <- do.call(cbind, lag[c(to, given)])
    fit0 <- lm(Y ~ Z)
    fit1 <- lm(Y ~ Z + Xm)
    p_f <- anova(fit0, fit1)[2, "Pr(>F)"]
    g <- comets::gcm(Y, Xm, Z, reg_YonZ = "rf", reg_XonZ = "rf",
                     args_YonZ = list(num.trees = trees),
                     args_XonZ = list(num.trees = trees))
    c(f = p_f, gcm = g$p.value)
  })
  P <- do.call(rbind, res)
  list(f = data.frame(q, p.value = P[, "f"], weight = 1),
       gcm = data.frame(q, p.value = P[, "gcm"], weight = 1))
}

# Full ordered query bank in the column format of the paired learner.
dmg_query_bank <- function(V, max_size) {
  rows <- list()
  for (from in V) for (to in setdiff(V, from)) {
    rest <- setdiff(V, c(from, to))
    for (k in 0:min(max_size, length(rest))) {
      sets <- if (k == 0) list(character()) else combn(rest, k, simplify = FALSE)
      for (s in sets) {
        rows[[length(rows) + 1]] <- data.frame(
          from = from, to = to, given = paste(s, collapse = ","), size = k)
      }
    }
  }
  do.call(rbind, rows)
}

# ---- Cases -------------------------------------------------------------------

cases <- expand.grid(graph_id = seq_len(n_graphs), d = dims, M2prob = c(0, .1),
                     n = ns, stringsAsFactors = FALSE)
cases$case_id <- sprintf("d%d_bid%s_g%02d_n%d", cases$d,
                         ifelse(cases$M2prob == 0, "0", "0p1"),
                         cases$graph_id, cases$n)
# Same graph seeds as the finite-sample experiment; data seed per graph (n
# nested: the shorter series is not a prefix, a separate draw per n is used).
cases$graph_seed <- 10000 + 1000 * cases$graph_id + 1
cases$data_seed <- 900000 + 1000 * cases$graph_id + cases$n %/% 1000

# Build each constraint cache once before the parallel fits.
for (d in dims) {
  V <- paste0("X", seq_len(d))
  q <- dmg_query_bank(V, d - 2L)
  q$p.value <- 1
  q$weight <- 1
  prep <- dmg_prepare_pair(q, V, alpha, "none")
  invisible(dmg_solve_pair(prep, list(TimeLimit = 10, Threads = 1, Seed = 1,
                                      OutputFlag = 0),
                           cache_dir, "unit_mismatch"))
}

run_case <- function(i) {
  cs <- cases[i, ]
  file <- file.path(out, "cases", paste0(cs$case_id, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  V <- paste0("X", seq_len(cs$d))
  set.seed(cs$graph_seed)
  G <- random_dmg(cs$d, .3, cs$M2prob, diag = TRUE, V = V)
  X <- simulate_nonlinear(G, cs$n, cs$data_seed)
  t0 <- Sys.time()
  tests <- run_tests(X, cs$d - 2L, n_lags)
  test_seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  target <- dmg_reference_target(G, V, cs$d - 2L)
  oracle <- target$truth_bank
  rows <- list()
  for (tt in names(tests)) {
    prep <- dmg_prepare_pair(tests[[tt]], V, alpha, "none")
    fit <- dmg_solve_pair(prep, list(TimeLimit = seconds, Threads = 1, Seed = 1,
                                     MIPGap = 0, MIPGapAbs = 0, OutputFlag = 0),
                          cache_dir, "unit_mismatch")
    dec <- prep$decisions
    key <- paste(dec$from, dec$to, dec$given)
    okey <- paste(oracle$from, oracle$to, oracle$given)
    stopifnot(!anyNA(match(key, okey)))
    sep_truth <- oracle$p.value[match(key, okey)] > alpha
    rej <- dec$p.value <= alpha
    for (m in c("PC", "GLIP")) {
      Gm <- if (m == "PC") prep$pc else fit$glip
      sc <- if (is.null(Gm)) list(shd = NA, sep = NA) else
        dmg_target_scores(Gm, target, cs$d - 2L)
      rows[[length(rows) + 1]] <- data.frame(
        cs, test = tt, method = m, shd = sc$shd, sep = sc$sep,
        status = if (m == "GLIP" && !is.null(fit$solver)) fit$solver$status else NA,
        failure = if (m == "GLIP" && !is.null(fit$failure)) fit$failure$message else NA,
        type1 = mean(rej[sep_truth]), type2 = mean(!rej[!sep_truth]),
        n_null = sum(sep_truth), test_seconds = test_seconds)
    }
  }
  res <- list(case = cs, tests = tests, rows = do.call(rbind, rows))
  saveRDS(res, paste0(file, ".tmp"))
  file.rename(paste0(file, ".tmp"), file)
  res
}

if (!interactive()) {
  todo <- seq_len(nrow(cases))
  done <- parallel::mclapply(todo, function(i) {
    tryCatch(run_case(i)$rows, error = function(e) {
      message(cases$case_id[i], ": ", conditionMessage(e))
      NULL
    })
  }, mc.cores = cores, mc.preschedule = FALSE)
  res <- do.call(rbind, done)
  write.csv(res, file.path(out, "results.csv"), row.names = FALSE)
  cat(sum(!vapply(done, is.null, TRUE)), "/", nrow(cases), "cases\n")
  writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
}
