### Background knowledge in dmg_optim() --------------------------------------

V <- c("a", "b", "c")
cdir <- file.path(tempdir(), "cache-bk")

chain <- function() {
  M1 <- matrix(0, 3, 3, dimnames = list(V, V))
  diag(M1) <- 1
  M1["a", "b"] <- M1["b", "c"] <- 1
  M2 <- matrix(0, 3, 3, dimnames = list(V, V))
  diag(M2) <- 1
  list(M1 = M1, M2 = M2)
}

oracle <- function(G = chain(), max_size = 1) {
  compute_oracle_separations_summary_graph(G, max_size = max_size)
}

fit <- function(..., tests = oracle(), max_size = 1) {
  invisible(capture.output(res <- dmg_optim(tests,
    d = 3, max_size = max_size, V = V, cache_dir = cdir,
    gurobi_args = list(OutputFlag = 0, Threads = 1), ...
  )))
  res
}

### Graph on which the knowledge holds: the member found (member semantics,
### default) or the returned maximal graph (maximal semantics)
kg <- function(res) {
  m <- attr(res, "knowledge_member")
  if (is.null(m)) res else m
}

mbin <- function(x) {
  x <- round(x)
  dimnames(x) <- list(V, V)
  x
}

reach <- function(M1) {
  A <- mbin(M1)
  diag(A) <- 0
  R <- A
  for (k in seq_len(nrow(A))) R <- 1 * ((R + R %*% A) > 0)
  R
}

zero_mat <- function(...) {
  M <- matrix(0, 3, 3, dimnames = list(V, V))
  for (p in list(...)) M[p[1], p[2]] <- 1
  M
}

### Validation (no solver needed) --------------------------------------------

test_that("invalid background knowledge raises errors", {
  t <- oracle()
  mm <- \(...) dmg_optim(t, d = 3, max_size = 1, V = V,
    return_model_only = TRUE, cache_dir = cdir, ...)
  expect_error(mm(forbidden = zero_mat(c("a", "b")),
    required = zero_mat(c("a", "b"))), "both forbidden and required")
  expect_error(mm(forbidden_anc = zero_mat(c("a", "c")),
    required = zero_mat(c("a", "c"))), "ancestral relation")
  expect_error(mm(forbidden = matrix(0, 2, 2)), "3 by 3")
  expect_error(mm(forbidden = matrix(2, 3, 3)), "0/1")
  expect_error(mm(forbidden_undirected = zero_mat(c("a", "b"))),
    "no undirected edges")
  expect_error(mm(edge_penalty = -1), "non-negative")
  expect_error(mm(edge_constraints = list(coef_x = diag(3), sense = "<=",
    rhs = 1)), "not supported")
  bad <- zero_mat(c("a", "b"))
  dimnames(bad) <- list(c("x", "y", "z"), c("x", "y", "z"))
  expect_error(mm(forbidden = bad), "match `V`")
})

test_that("without background knowledge the model is unchanged", {
  t <- oracle()
  m0 <- dmg_optim(t, d = 3, max_size = 1, V = V, return_model_only = TRUE,
    cache_dir = cdir)
  m1 <- dmg_optim(t, d = 3, max_size = 1, V = V, return_model_only = TRUE,
    cache_dir = cdir, forbidden = matrix(0, 3, 3), edge_penalty = 0)
  expect_identical(dim(m0$A), dim(m1$A))
  expect_identical(m0$lb, m1$lb)
  expect_identical(m0$ub, m1$ub)
  expect_identical(m0$obj, m1$obj)
})

test_that("bounds, rows and columns land on the right variables", {
  t <- oracle()
  m0 <- dmg_optim(t, d = 3, max_size = 1, V = V, return_model_only = TRUE,
    cache_dir = cdir)
  m <- dmg_optim(t, d = 3, max_size = 1, V = V, return_model_only = TRUE,
    cache_dir = cdir, forbidden = zero_mat(c("a", "b")),
    required_bi = zero_mat(c("c", "a")), edge_penalty = 0.5,
    forbidden_anc = zero_mat(c("c", "a")),
    required_anc = zero_mat(c("b", "a")),
    edge_constraints = list(coef = zero_mat(c("a", "c")), sense = "<=", rhs = 0))
  dx <- grep("^dxij", names(m0$obj))
  bx <- grep("^bxij", names(m0$obj))
  ## column-major: a->b is (i = 1, j = 2), position 4
  expect_equal(m$ub[dx[4]], 0)
  expect_equal(sum(m$ub[dx] == 0), 1)
  ## bidirected lower triangle (col-major, with diagonal): (c, a) is position 3
  expect_equal(m$lb[bx[3]], 1)
  expect_equal(sum(m$lb[bx] == 1), 1) # self-edges are fixed by rows
  expect_equal(sum(m$obj[dx]), 0.5 * 6)
  expect_equal(sum(m$obj[bx]), 0.5 * 3)
  ## 3 reachability + 6 flow columns; 6 reach + 6 capacity + 3 flow + 1 rows
  expect_equal(NCOL(m$A) - NCOL(m0$A), 3 + 6)
  expect_equal(NROW(m$A) - NROW(m0$A), 6 + 6 + 3 + 1)
  expect_equal(length(m$obj), NCOL(m$A))
  expect_equal(length(m$rhs), NROW(m$A))
  expect_equal(length(m$start), NCOL(m$A))
})

### Learning with Gurobi -------------------------------------------------------

test_that("unconstrained learning recovers the chain", {
  skip_if_not_installed("gurobi")
  res <- fit()
  expect_equal(mbin(res$M1), chain()$M1)
  expect_equal(attr(res, "optim")$objval, 0)
})

test_that("forbidden and required edges are respected", {
  skip_if_not_installed("gurobi")
  res <- fit(forbidden = zero_mat(c("a", "b")))
  expect_equal(mbin(kg(res)$M1)["a", "b"], 0)
  expect_gt(attr(res, "optim")$objval, 0)

  res <- fit(required = zero_mat(c("c", "a")))
  expect_equal(mbin(kg(res)$M1)["c", "a"], 1)
  expect_gt(attr(res, "optim")$objval, 0)

  res <- fit(required_bi = zero_mat(c("a", "c")))
  expect_equal(mbin(kg(res)$M2)["a", "c"], 1)
  expect_equal(mbin(kg(res)$M2)["c", "a"], 1)

  res <- fit(forbidden_bi = matrix(1, 3, 3))
  M2 <- mbin(kg(res)$M2)
  diag(M2) <- 0
  expect_equal(sum(M2), 0)
})

test_that("ancestral relations are respected", {
  skip_if_not_installed("gurobi")
  ## a is an ancestor of c in the chain; forbidding it changes the graph
  res <- fit(forbidden_anc = zero_mat(c("a", "c")))
  expect_equal(reach(kg(res)$M1)["a", "c"], 0)
  expect_gt(attr(res, "optim")$objval, 0)

  res <- fit(required_anc = zero_mat(c("c", "a")))
  expect_equal(reach(kg(res)$M1)["c", "a"], 1)
  expect_gt(attr(res, "optim")$objval, 0)

  ## knowledge consistent with the truth leaves the optimum unchanged
  res <- fit(required_anc = zero_mat(c("a", "c")),
    forbidden_anc = zero_mat(c("c", "a")))
  expect_equal(mbin(res$M1), chain()$M1)
  expect_equal(attr(res, "optim")$objval, 0)
})

test_that("forbidden ancestry excludes all listed paths", {
  skip_if_not_installed("gurobi")
  ## all-dependent tests make the complete graph optimal; forbidding
  ## ancestry for several pairs must still yield a graph without those paths
  t <- oracle()
  t$p.value <- 0
  fa <- zero_mat(c("a", "b"), c("b", "c"))
  res <- fit(tests = t, forbidden_anc = fa)
  R <- reach(kg(res)$M1)
  expect_equal(R["a", "b"], 0)
  expect_equal(R["b", "c"], 0)
})

test_that("edge constraints and edge penalty", {
  skip_if_not_installed("gurobi")
  t <- oracle()
  t$p.value <- 0
  ## complete graph is optimal; allow at most one directed non-self edge
  C <- matrix(1, 3, 3, dimnames = list(V, V))
  res <- fit(tests = t, edge_constraints = list(coef = C, sense = "<=", rhs = 1))
  M1 <- mbin(kg(res)$M1)
  diag(M1) <- 0
  expect_lte(sum(M1), 1)

  ## two constraints at once, with bidirected coefficients
  res <- fit(tests = t, edge_constraints = list(
    list(coef = C, sense = "<=", rhs = 2),
    list(coef_bi = C, sense = "=", rhs = 0)
  ))
  M2 <- mbin(kg(res)$M2)
  diag(M2) <- 0
  expect_equal(sum(M2), 0)

  ## penalty: objective includes the penalty for every edge of the solution
  res <- fit(edge_penalty = 0.1)
  M1 <- mbin(res$M1)
  diag(M1) <- 0
  M2 <- mbin(res$M2)
  diag(M2) <- 0
  expect_equal(attr(res, "optim")$objval, 0.1 * (sum(M1) + sum(M2) / 2),
    tolerance = 1e-6)
})

test_that("infeasible background knowledge returns no graph", {
  skip_if_not_installed("gurobi")
  res <- fit(
    forbidden = zero_mat(c("a", "b")),
    edge_constraints = list(coef = zero_mat(c("a", "b")), sense = ">=", rhs = 1)
  )
  expect_null(res$M1)
  expect_null(res$M2)
  expect_output(print(res), "No graph")
})

test_that("weak learning (max_size = 0) supports background knowledge", {
  skip_if_not_installed("gurobi")
  t <- oracle(max_size = 0)
  res <- suppressWarnings(fit(tests = t, max_size = 0,
    forbidden = zero_mat(c("a", "b")), maximal_element_only = FALSE))
  expect_equal(mbin(kg(res)$M1)["a", "b"], 0)
})

test_that("constrained optimum equals brute force over all maximal DMGs", {
  skip_if_not_installed("gurobi")
  off <- which(row(diag(3)) != col(diag(3)))
  up <- which(upper.tri(diag(3)))
  graphs <- list()
  all_graphs <- list()
  for (k in 0:511) {
    bits <- as.integer(intToBits(k))[1:9]
    M1 <- diag(3)
    M1[off] <- bits[1:6]
    M2 <- diag(3)
    M2[up] <- bits[7:9]
    M2 <- M2 + t(M2) - diag(3)
    dimnames(M1) <- dimnames(M2) <- list(V, V)
    G <- list(M1 = M1, M2 = M2)
    gs <- list(G = G, sep = oracle(G)$p.value)
    all_graphs[[length(all_graphs) + 1]] <- gs
    if (is_max_dmg(G, max_size = 1)) graphs[[length(graphs) + 1]] <- gs
  }
  expect_gt(length(graphs), 10)
  set.seed(42)
  bks <- list(
    list(forbidden_anc = zero_mat(c("a", "c"))),
    list(required_anc = zero_mat(c("c", "a"))),
    list(required = zero_mat(c("b", "a")), forbidden_bi = matrix(1, 3, 3)),
    list(edge_constraints = list(coef = matrix(1, 3, 3), sense = "<=", rhs = 1))
  )
  ok <- function(G, bk) {
    M1 <- G$M1
    R <- reach(M1)
    all(c(
      is.null(bk[["forbidden_anc"]]) || all(R[bk[["forbidden_anc"]] == 1] == 0),
      is.null(bk[["required_anc"]]) || all(R[bk[["required_anc"]] == 1] == 1),
      is.null(bk[["required"]]) || all(M1[bk[["required"]] == 1] == 1),
      is.null(bk[["forbidden_bi"]]) || all(G$M2[row(G$M2) != col(G$M2)] == 0),
      is.null(bk[["edge_constraints"]]) || sum(M1) - 3 <= 1
    ))
  }
  for (rep in 1:3) {
    t <- oracle()
    t$p.value <- rbinom(nrow(t), 1, 0.5)
    for (bk in bks) {
      brute <- \(gl) min(vapply(gl, \(g) {
        if (ok(g$G, bk)) sum(g$sep != t$p.value) else Inf
      }, numeric(1)))
      ## maximal semantics: knowledge holds in the maximal element
      res <- do.call(fit, c(list(tests = t, knowledge_target = "maximal"), bk))
      expect_equal(attr(res, "optim")$objval, brute(graphs), tolerance = 1e-6)
      expect_true(ok(list(M1 = mbin(res$M1), M2 = mbin(res$M2)), bk))
      ## member semantics: knowledge holds in some member of the class
      res <- do.call(fit, c(list(tests = t), bk))
      expect_equal(attr(res, "optim")$objval, brute(all_graphs), tolerance = 1e-6)
      m <- kg(res)
      expect_true(ok(list(M1 = mbin(m$M1), M2 = mbin(m$M2)), bk))
      ## the returned graph is maximal and equivalent to the member
      G <- list(M1 = mbin(res$M1), M2 = mbin(res$M2))
      expect_true(is_max_dmg(G, max_size = 1))
      expect_equal(oracle(G)$p.value, oracle(list(M1 = mbin(m$M1),
        M2 = mbin(m$M2)))$p.value)
    }
  }
})

test_that("confounding is compatible with forbidden directed edges (member)", {
  skip_if_not_installed("gurobi")
  ## truth: a <-> b only; its maximal element contains a -> b and b -> a
  M1 <- diag(3)
  M2 <- diag(3)
  M2[1, 2] <- M2[2, 1] <- 1
  dimnames(M1) <- dimnames(M2) <- list(V, V)
  t <- oracle(list(M1 = M1, M2 = M2))
  Fb <- zero_mat(c("a", "b"), c("b", "a"))
  res <- fit(tests = t, forbidden = Fb)
  expect_equal(attr(res, "optim")$objval, 0)
  expect_equal(mbin(kg(res)$M1)["a", "b"], 0)
  expect_equal(mbin(kg(res)$M2)["a", "b"], 1)
  expect_equal(mbin(res$M1)["a", "b"], 1) # maximal element of the class
  res <- fit(tests = t, forbidden = Fb, knowledge_target = "maximal")
  expect_gt(attr(res, "optim")$objval, 0)
})
