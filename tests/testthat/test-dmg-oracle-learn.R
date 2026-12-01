### Tests for dmg_oracle_learn() ---------------------------------------------
### The oracle algorithm (Theorems 18, Mogensen et al. 2018) must recover the
### maximal element N of the Markov equivalence class of a DMG G from its
### mu-separation oracle, i.e. I(N) = I(G) and N is maximal.

make_custom_dmg <- function(M1, M2, V) {
  dimnames(M1) <- dimnames(M2) <- list(V, V)
  list(M1 = M1, M2 = M2)
}

# Minimal reproducing example for the potential-step bug: a directed 2-cycle
# (X1 <-> X4) sharing a node with a bidirected edge (X1 <-> X2).
make_cyclic_counterexample <- function() {
  V <- paste0("X", 1:4)
  M1 <- matrix(
    c(
      1, 0, 0, 1,
      0, 1, 0, 1,
      0, 0, 1, 1,
      1, 0, 0, 1
    ),
    4, 4,
    byrow = TRUE
  )
  M2 <- matrix(
    c(
      1, 1, 0, 0,
      1, 1, 0, 0,
      0, 0, 1, 0,
      0, 0, 0, 1
    ),
    4, 4,
    byrow = TRUE
  )
  make_custom_dmg(M1, M2, V)
}

# Run the oracle on G's own mu-separation tests and report whether it recovers
# the maximal element of [G].
oracle_recovers_maximal <- function(G, max_size = NROW(G$M1) - 2) {
  V <- rownames(G$M1)
  tests <- compute_oracle_separations_summary_graph(G, max_size)
  O <- dmg_oracle_learn(tests, V, alpha = 0.001, potential_step = TRUE)
  list(
    O = O,
    me = is_markov_equivalent(G, O, max_size = max_size, method = "brute"),
    maximal = is_max_dmg(O, max_size = max_size)
  )
}

### Deterministic graphs ------------------------------------------------------

test_that("oracle recovers a self-edges-only graph", {
  G <- make_custom_dmg(
    matrix(c(1L, 0L, 0L, 0L, 1L, 0L, 0L, 0L, 1L), 3, 3),
    matrix(c(1L, 0L, 0L, 0L, 1L, 0L, 0L, 0L, 1L), 3, 3),
    letters[1:3]
  )
  r <- oracle_recovers_maximal(G, max_size = 1)
  expect_equal(r$O$M1, G$M1)
  expect_equal(r$O$M2, G$M2)
})

test_that("oracle recovers the maximal element of a DAG", {
  G <- make_custom_dmg(
    matrix(c(1L, 1L, 0L, 0L, 1L, 1L, 0L, 0L, 1L), 3, 3),
    matrix(c(1L, 0L, 0L, 0L, 1L, 0L, 0L, 0L, 1L), 3, 3),
    letters[1:3]
  )
  r <- oracle_recovers_maximal(G, max_size = 1)
  expect_true(r$me)
  expect_true(r$maximal)
})

test_that("oracle recovers the maximal element of a confounded graph", {
  G <- make_custom_dmg(
    matrix(c(1L, 0L, 0L, 1L), 2, 2),
    matrix(c(1L, 1L, 1L, 1L), 2, 2),
    letters[1:2]
  )
  r <- oracle_recovers_maximal(G, max_size = 0)
  expect_true(r$me)
  expect_true(r$maximal)
})

test_that("oracle handles a directed 2-cycle with a bidirected edge", {
  G <- make_cyclic_counterexample()
  r <- oracle_recovers_maximal(G, max_size = 2)
  # Regression: this used to return a graph that was neither Markov equivalent
  # to G nor maximal (an extra X2 <-> X4 survived).
  expect_true(r$me)
  expect_true(r$maximal)
  expect_false(r$O$M2["X2", "X4"] == 1L)
  # The maximal element must coincide with the brute-force maximal graph.
  N <- find_max_dmg(G, max_size = 2)
  expect_equal(r$O$M1, N$M1)
  expect_equal(r$O$M2, N$M2)
})

### Random graphs (regression battery) ---------------------------------------

test_that("oracle recovers maximal elements of random DMGs with cycles and confounders", {
  skip_if_not_installed("igraph")
  V <- paste0("X", 1:4)
  set.seed(2024)
  n_checked <- 0L
  for (i in seq_len(8L)) {
    G <- random_dmg(4, M1prob = 0.4, M2prob = 0.3, diag = TRUE, V = V)
    r <- oracle_recovers_maximal(G, max_size = 2)
    expect_true(r$me)
    n_checked <- n_checked + 1L
  }
  expect_gt(n_checked, 0L)
})

### Step toggles --------------------------------------------------------------

test_that("separation + pruning only returns a supergraph of the maximal element", {
  G <- make_cyclic_counterexample()
  tests <- compute_oracle_separations_summary_graph(G, max_size = 2)
  O <- dmg_oracle_learn(tests, rownames(G$M1), alpha = 0.001,
    potential_step = FALSE
  )
  N <- find_max_dmg(G, max_size = 2)
  # Every edge of N must survive: pruning outputs a supergraph of N.
  expect_true(all(N$M1[N$M1 == 1L] <= O$M1[N$M1 == 1L]))
  expect_true(all(N$M2[N$M2 == 1L] <= O$M2[N$M2 == 1L]))
})

test_that("oracle with all steps disabled returns the complete DMG", {
  G <- make_cyclic_counterexample()
  tests <- compute_oracle_separations_summary_graph(G, max_size = 2)
  d <- nrow(G$M1)
  O <- dmg_oracle_learn(tests, rownames(G$M1), alpha = 0.001,
    separation_step = FALSE, pruning_step = FALSE, potential_step = FALSE
  )
  expect_true(all(O$M1 == 1L))
  expect_true(all(O$M2 == 1L))
})

### alpha handling ------------------------------------------------------------

test_that("oracle classifies p-values against alpha", {
  G <- make_cyclic_counterexample()
  tests <- compute_oracle_separations_summary_graph(G, max_size = 2)
  # Oracle p-values are 0/1: alpha = 0.5 and alpha = 0.001 must agree.
  O_low <- dmg_oracle_learn(tests, rownames(G$M1), alpha = 0.001)
  O_high <- dmg_oracle_learn(tests, rownames(G$M1), alpha = 0.5)
  expect_equal(O_low$M1, O_high$M1)
  expect_equal(O_low$M2, O_high$M2)
})
