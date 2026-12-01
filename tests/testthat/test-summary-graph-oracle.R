### Helpers ------------------------------------------------------------------

# Self-edges (diag = 1) are required for dmg_optim warmstarts to be feasible.
make_self_dmg <- function(d, V = letters[seq_len(d)]) {
  M0 <- matrix(0L, d, d, dimnames = list(V, V))
  M1 <- M0; diag(M1) <- 1L
  M2 <- M0; diag(M2) <- 1L
  list(M1 = M1, M2 = M2)
}

### compute_oracle_separations_summary_graph ---------------------------------

test_that("brute: self-edges-only graph has all mu-separations", {
  G <- make_self_dmg(3)
  t <- compute_oracle_separations_summary_graph(G, max_size = 1, method = "brute")
  expect_true(all(t$p.value == 1))
  expect_true(nrow(t) > 0)
})

test_that("brute: output has required columns and valid p.values", {
  set.seed(1)
  G <- random_dmg(3, M1prob = 0.4)
  t <- compute_oracle_separations_summary_graph(G, max_size = 1, method = "brute")
  expect_named(t, c("from", "to", "given", "size", "p.value"), ignore.order = FALSE)
  expect_true(all(t$p.value %in% c(0L, 1L)))
  expect_false(anyNA(t$p.value))
  expect_true(nrow(t) > 0)
})

test_that("mip and brute give identical results on a random graph", {
  set.seed(2)
  G <- random_dmg(3, M1prob = 0.4)
  t_brute <- compute_oracle_separations_summary_graph(G, max_size = 1, method = "brute")
  t_mip   <- compute_oracle_separations_summary_graph(G, max_size = 1, method = "mip")
  expect_equal(t_brute$from,    t_mip$from)
  expect_equal(t_brute$to,      t_mip$to)
  expect_equal(t_brute$given,   t_mip$given)
  expect_equal(t_brute$p.value, t_mip$p.value)
})

test_that("mip: no NAs in p.value", {
  set.seed(3)
  G <- random_dmg(3, M1prob = 0.3)
  t <- compute_oracle_separations_summary_graph(G, max_size = 1, method = "mip")
  expect_false(anyNA(t$p.value))
})

### is_markov_equivalent -----------------------------------------------------

test_that("brute: a graph is Markov equivalent to itself", {
  set.seed(4)
  G <- random_dmg(3, M1prob = 0.4)
  expect_true(is_markov_equivalent(G, G, max_size = 1, method = "brute"))
})

test_that("mip: a graph is Markov equivalent to itself", {
  set.seed(5)
  G <- random_dmg(3, M1prob = 0.4)
  expect_true(is_markov_equivalent(G, G, max_size = 1, method = "mip"))
})

test_that("adding a directed edge changes the Markov equivalence class", {
  G1 <- make_self_dmg(3)
  G2 <- G1
  G2$M1["a", "b"] <- 1L  # add directed edge a -> b
  expect_false(is_markov_equivalent(G1, G2, max_size = 1, method = "brute"))
})

test_that("brute and mip agree on non-equivalent graphs", {
  G1 <- make_self_dmg(3)
  G2 <- G1
  G2$M1["a", "b"] <- 1L
  expect_equal(
    is_markov_equivalent(G1, G2, max_size = 1, method = "brute"),
    is_markov_equivalent(G1, G2, max_size = 1, method = "mip")
  )
})

test_that("mip + granger=FALSE throws an informative error", {
  set.seed(6)
  G <- random_dmg(3, M1prob = 0.4)
  expect_error(
    is_markov_equivalent(G, G, max_size = 1, method = "mip", granger = FALSE),
    "granger"
  )
})
