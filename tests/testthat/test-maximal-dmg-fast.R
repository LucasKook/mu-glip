### find_max_dmg() (closed form and fast greedy) and mu_connection_bank()
### against the brute-force references: exhaustive over all 512 three-node
### DMGs, random four-node DMGs, and restricted banks for the greedy search.

graph_from_index <- function(k, d) {
  V <- paste0("X", seq_len(d))
  nd <- d * (d - 1)
  bits <- as.integer(intToBits(k))[seq_len(nd + d * (d - 1) / 2)]
  M1 <- diag(d)
  M1[row(M1) != col(M1)] <- bits[seq_len(nd)]
  M2 <- diag(d)
  M2[upper.tri(M2)] <- bits[nd + seq_len(d * (d - 1) / 2)]
  M2 <- M2 + t(M2) - diag(diag(M2))
  dimnames(M1) <- dimnames(M2) <- list(V, V)
  list(M1 = M1, M2 = M2)
}

same_graph <- function(a, b) {
  identical(unname(a$M1) * 1, unname(b$M1) * 1) &&
    identical(unname(a$M2) * 1, unname(b$M2) * 1)
}

test_that("bank agrees with the brute-force oracle", {
  set.seed(1)
  for (k in sample(0:511, 40)) {
    G <- graph_from_index(k, 3)
    z <- mu_connection_bank(G)
    CC <- attr(z, "CC")
    key <- vapply(CC, \(x) paste(sort(x), collapse = ","), "")
    bank <- compute_oracle_separations_summary_graph(G, 1, method = "brute")
    V <- rownames(G$M1)
    for (r in seq_len(nrow(bank))) {
      g <- if (nzchar(bank$given[r])) strsplit(bank$given[r], ",")[[1]] else character(0)
      C <- sort(match(c(g, bank$to[r]), V))
      con <- z[match(bank$from[r], V), match(bank$to[r], V), match(paste(C, collapse = ","), key)]
      expect_equal(con, 1L - as.integer(bank$p.value[r]))
    }
  }
})

test_that("closed form and greedy equal the legacy search on all 3-node DMGs", {
  for (k in 0:511) {
    G <- graph_from_index(k, 3)
    ref <- find_max_dmg_legacy(G)
    expect_true(same_graph(find_max_dmg(G), ref))
    expect_true(same_graph(find_max_dmg(G, method = "greedy"), ref))
  }
})

test_that("closed form and greedy equal the legacy search on random 4-node DMGs", {
  set.seed(2)
  for (k in sample(0:(2^18 - 1), 30)) {
    G <- graph_from_index(k, 4)
    ref <- find_max_dmg_legacy(G)
    expect_true(same_graph(find_max_dmg(G), ref))
    expect_true(same_graph(find_max_dmg(G, method = "greedy"), ref))
  }
})

test_that("restricted banks use the greedy search, equal to the legacy search", {
  set.seed(3)
  for (k in sample(0:(2^18 - 1), 30)) {
    G <- graph_from_index(k, 4)
    expect_true(same_graph(find_max_dmg(G, max_size = 0), find_max_dmg_legacy(G, max_size = 0)))
    expect_true(same_graph(find_max_dmg(G, max_size = 1), find_max_dmg_legacy(G, max_size = 1)))
  }
  expect_error(find_max_dmg(graph_from_index(5, 4), max_size = 1, method = "closed"))
})

test_that("the input object keeps its names and other elements", {
  G <- graph_from_index(77, 3)
  G$extra <- "kept"
  N <- find_max_dmg(G)
  expect_identical(dimnames(N$M1), dimnames(G$M1))
  expect_identical(N$extra, "kept")
})
