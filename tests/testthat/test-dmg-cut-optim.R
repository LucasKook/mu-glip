### dmg_cut_optim() (cut and reachability formulation, Python module glipcut)
### against dmg_optim(): same optimal objective on corrupted oracle tables,
### with background knowledge and an edge penalty, on restricted banks, and
### through learn_dmg(encoding = "cut"). Skipped unless GLIPCUT_PYTHON points
### to a Python with gurobipy (inst/code/setup-python-glipcut.sh).

skip_if_no_glipcut <- function() {
  py <- Sys.getenv("GLIPCUT_PYTHON")
  if (!nzchar(py) || !file.exists(py)) skip("GLIPCUT_PYTHON not set")
  ok <- suppressWarnings(system2(py, c("-c", shQuote("import gurobipy")),
                                 stdout = FALSE, stderr = FALSE))
  if (ok != 0) skip("gurobipy not available for GLIPCUT_PYTHON")
  skip_if_not_installed("gurobi")
}

cdir_cut <- file.path(tempdir(), "cache-cut")
ga <- list(OutputFlag = 0, Threads = 1, TimeLimit = 60, MIPGap = 0, MIPGapAbs = 0)

### Oracle table of a random DMG with a share of flipped decisions
corrupted <- function(d, seed, flip = .2, max_size = d - 2) {
  set.seed(seed)
  V <- paste0("X", seq_len(d))
  G <- create_dmg(d, M1prob = .3, M2prob = .2, nodeNames = V)
  tests <- compute_oracle_separations_summary_graph(G, max_size, method = "brute")
  k <- sample(nrow(tests), round(flip * nrow(tests)))
  tests$p.value[k] <- 1 - tests$p.value[k]
  list(tests = tests, V = V, G = G)
}

rank_fit <- function(x, d, max_size = d - 2, gurobi_args = ga, ...) {
  invisible(capture.output(res <- dmg_optim(x$tests,
    d = d, max_size = max_size, V = x$V, cache_dir = cdir_cut,
    gurobi_args = gurobi_args, ...
  )))
  res
}

test_that("same optimal objective as dmg_optim on corrupted oracle tables", {
  skip_if_no_glipcut()
  for (cfg in list(c(3, 1), c(3, 2), c(4, 1), c(4, 2), c(4, 3))) {
    x <- corrupted(cfg[1], seed = 100 + 10 * cfg[1] + cfg[2])
    r <- rank_fit(x, cfg[1])
    cfit <- dmg_cut_optim(x$tests, d = cfg[1], max_size = cfg[1] - 2, V = x$V,
                          gurobi_args = ga, rescore = TRUE)
    expect_equal(attr(r, "optim")$status, "OPTIMAL")
    expect_equal(attr(cfit, "optim")$status, "OPTIMAL")
    expect_true(attr(cfit, "optim")$certified)
    expect_equal(attr(cfit, "optim")$objval, attr(r, "optim")$objval, tolerance = 1e-6)
    expect_equal(dimnames(cfit$M1), list(x$V, x$V))
  }
})

test_that("log weights and warm start give the same optimum", {
  skip_if_no_glipcut()
  x <- corrupted(4, seed = 7)
  x$tests$p.value <- ifelse(x$tests$p.value > .5, .6, 1e-4)
  r <- rank_fit(x, 4, weight_type = "log")
  cfit <- dmg_cut_optim(x$tests, d = 4, max_size = 2, V = x$V, gurobi_args = ga,
                        weight_type = "log", warmstart = x$G, rescore = TRUE)
  expect_equal(attr(cfit, "optim")$objval, attr(r, "optim")$objval, tolerance = 1e-6)
})

test_that("background knowledge and edge penalty match dmg_optim (member semantics)", {
  skip_if_no_glipcut()
  x <- corrupted(4, seed = 11)
  V <- x$V
  fb <- matrix(0, 4, 4, dimnames = list(V, V)); fb[, "X1"] <- 1
  fan <- matrix(0, 4, 4, dimnames = list(V, V)); fan["X2", "X3"] <- 1
  r <- rank_fit(x, 4, forbidden = fb, forbidden_anc = fan, edge_penalty = .01)
  cfit <- dmg_cut_optim(x$tests, d = 4, max_size = 2, V = V, gurobi_args = ga,
                        forbidden = fb, forbidden_anc = fan, edge_penalty = .01,
                        rescore = TRUE)
  expect_equal(attr(cfit, "optim")$objval, attr(r, "optim")$objval, tolerance = 1e-6)
  m <- attr(cfit, "knowledge_member")
  expect_false(is.null(m))
  expect_true(all(m$M1[setdiff(V, "X1"), "X1"] == 0))
})

test_that("restricted banks return the member and agree with dmg_optim", {
  skip_if_no_glipcut()
  x <- corrupted(5, seed = 3, max_size = 1)
  r <- rank_fit(x, 5, max_size = 1, maximal_element_only = FALSE,
                gurobi_args = c(ga, list(PoolSolutions = 1, PoolSearchMode = 0)))
  cfit <- dmg_cut_optim(x$tests, d = 5, max_size = 1, V = x$V, gurobi_args = ga,
                        rescore = TRUE)
  expect_false(attr(cfit, "cut")$maximalized)
  ### the rank encoding may stop at the time limit here (bound 9, incumbent 19
  ### at 60 s); the cut optimum (16, certified) must lie within its bounds
  oc <- attr(cfit, "optim")
  orr <- attr(r, "optim")
  expect_equal(oc$status, "OPTIMAL")
  if (orr$status == "OPTIMAL") {
    expect_equal(oc$objval, orr$objval, tolerance = 1e-6)
  } else {
    expect_lte(oc$objval, orr$objval + 1e-6)
    expect_gte(oc$objval, orr$objbound - 1e-6)
  }
})

test_that("learn_dmg(encoding = 'cut') matches the rank encoding", {
  skip_if_no_glipcut()
  set.seed(5)
  n <- 300
  X <- matrix(rnorm(3 * n), n, 3, dimnames = list(NULL, c("a", "b", "c")))
  for (t in 2:n) X[t, "b"] <- X[t, "b"] + .6 * X[t - 1, "a"]
  X <- as.data.frame(X)
  invisible(capture.output(l1 <- learn_dmg(X, lags = 1, alpha = .05,
    gurobi_args = ga, cache_dir = cdir_cut)))
  l2 <- learn_dmg(X, lags = 1, alpha = .05, gurobi_args = ga, encoding = "cut")
  expect_equal(attr(l2, "encoding"), "cut")
  expect_equal(attr(l2$graph, "optim")$objval, attr(l1$graph, "optim")$objval,
               tolerance = 1e-6)
  expect_error(learn_dmg(X, lags = 1, encoding = "cut", edgehints = matrix(0, 3, 3)),
               "edgehints")
})

test_that("missing Python gives an informative error", {
  x <- corrupted(3, seed = 1)
  expect_error(dmg_cut_optim(x$tests, d = 3, max_size = 1, V = x$V,
                             python = "/nonexistent/python"),
               "glipcut produced no result")
})
