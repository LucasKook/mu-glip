# TRUE if the LPCMCI Python (LPCMCI_PYTHON, else python3) has tigramite.
has_tigramite <- function() {
  python <- Sys.getenv("LPCMCI_PYTHON", "python3")
  status <- suppressWarnings(system2(
    python, c("-c", shQuote("import tigramite.lpcmci")), stdout = FALSE, stderr = FALSE
  ))
  identical(status, 0L)
}

# Window graph [i, j, lag + 1] for processes X1..X3 and lags 0..2.
window_fixture <- function() {
  V <- paste0("X", 1:3)
  g <- array("", c(3, 3, 3), list(V, V, paste0("lag", 0:2)))
  g["X1", "X2", 2] <- "-->"
  g["X2", "X3", 3] <- "o->"
  g["X3", "X1", 2] <- "x->"
  g["X1", "X3", 3] <- "<->"
  g["X2", "X2", 2] <- "-->"
  g
}

test_that("endpoint marks resolve to tails, bidirected links stay bidirected", {
  admg <- lpcmci_window_admg(window_fixture())
  expect_equal(unname(admg$marks), c(2, 1, 1, 1))
  expect_true(admg$directed["X2", "X3", 3])
  expect_true(admg$directed["X3", "X1", 2])
  expect_false(admg$directed["X1", "X3", 3])
  expect_true(admg$bidirected["X1", "X3", 3])
  expect_equal(sum(admg$directed), 4)
  expect_equal(sum(admg$bidirected), 1)
})

test_that("contemporaneous or backward links are rejected", {
  g <- window_fixture()
  g["X1", "X2", 1] <- "-->"
  expect_error(lpcmci_window_admg(g), "Contemporaneous")
  g <- window_fixture()
  g["X1", "X2", 2] <- "<--"
  expect_error(lpcmci_window_admg(g), "Unexpected LPCMCI link")
  g <- window_fixture()
  g["X1", "X2", 2] <- "o-o"
  expect_error(lpcmci_window_admg(g), "Unexpected LPCMCI link")
})

test_that("window links collapse to the summary DMG over all lags", {
  V <- paste0("X", 1:3)
  G <- lpcmci_summary_dmg(lpcmci_window_admg(window_fixture()), V)
  M1 <- diag(3)
  dimnames(M1) <- list(V, V)
  M1["X1", "X2"] <- M1["X2", "X3"] <- M1["X3", "X1"] <- 1
  M2 <- diag(3)
  dimnames(M2) <- list(V, V)
  M2["X1", "X3"] <- M2["X3", "X1"] <- 1
  expect_equal(G$M1, M1)
  expect_equal(G$M2, M2)
})

test_that("the maximal element keeps the separation model and adds edges only", {
  V <- paste0("X", 1:4)
  M1 <- diag(4)
  dimnames(M1) <- list(V, V)
  M1["X1", "X2"] <- M1["X2", "X3"] <- M1["X3", "X4"] <- 1
  M2 <- diag(4)
  dimnames(M2) <- list(V, V)
  M2["X1", "X4"] <- M2["X4", "X1"] <- 1
  G <- list(M1 = M1, M2 = M2)
  maximal <- lpcmci_maximal_dmg(G)
  expect_true(all(maximal$M1 >= G$M1) && all(maximal$M2 >= G$M2))
  expect_identical(
    compute_oracle_separations_summary_graph(maximal, 2, method = "brute")$p.value,
    compute_oracle_separations_summary_graph(G, 2, method = "brute")$p.value
  )
  expect_equal(lpcmci_maximal_dmg(maximal), maximal)
})

# Three processes with X1 -> X2 at lag one.
lagged_fixture <- function(n = 600) {
  set.seed(1)
  x <- matrix(0, n, 3, dimnames = list(NULL, paste0("X", 1:3)))
  for (t in 2:n) {
    x[t, ] <- c(0.5 * x[t - 1, 1], 0.8 * x[t - 1, 1] + 0.3 * x[t - 1, 2],
                0.4 * x[t - 1, 3]) + rnorm(3)
  }
  x
}

test_that("LPCMCI recovers a strong lagged effect end to end", {
  skip_if_not(has_tigramite())
  x <- lagged_fixture()
  fit <- lpcmci_dmg_learn(x, tau_max = 2, alpha = 0.01, time_limit = 300)
  expect_equal(fit$status, "COMPLETED")
  expect_equal(dim(fit$window), c(3, 3, 3))
  expect_equal(fit$summary$M1["X1", "X2"], 1)
  expect_equal(fit$summary$M1["X3", "X1"], 0)
  expect_true(all(fit$graph$M1 >= fit$summary$M1))
  expect_true(all(diag(fit$graph$M1) == 1) && all(diag(fit$graph$M2) == 1))
  expect_named(fit$marks, c("-->", "o->", "x->", "<->"))
  expect_true(fit$runtime >= 0 && nzchar(fit$tigramite_version))
})

test_that("a run that reaches the time limit returns no graph", {
  skip_if_not(has_tigramite())
  fit <- lpcmci_dmg_learn(lagged_fixture(), tau_max = 2, alpha = 0.01, time_limit = 1e-3)
  expect_equal(fit$status, "TIME_LIMIT")
  expect_null(fit$graph)
  expect_null(fit$marks)
  expect_lt(fit$runtime, 5)
  expect_error(lpcmci_dmg_learn(lagged_fixture(), 2, 0.01, time_limit = 0), "time_limit")
})
