### Experimental strengthening of the dmg_optim() encoding (branch
### improve-encoding). Both are off by default and append to the model after
### the cached constraint matrix, so caches are unaffected.
###
### mu-connection is monotone in the edge set: a supergraph has a superset of
### mu-connecting walks. This gives
###   (A2) short valid inequalities that restate the walk recursion without
###        big-M (z = 1 means mu-connected), and
###   (A4) edge fixing: an edge whose inclusion contradicts separated decisions
###        of total weight above an upper bound U on the optimal objective
###        cannot be in any optimal graph.

### A2. Rows (i not in C, so z_ijC is a real query variable):
###   direct:     x_ij <= z_ijC; b_ij <= z_ijC
###   start:      z_ijC >= x_ki + z_kjC - 1            (k not in C, k != i, j)
###   noncollider z_ijC >= z_ikC + x_kj - 1            (k not in C, k != i, j)
###   collider    z_ijC >= z_ikC + b_kj - 1            (k in C, k != i, j)
### `zcol`, `dcol`, `bcol` give model columns of z (d x d x n_C), directed
### (i -> j) and bidirected (symmetric) edge indicators.
.enc_valid_inequalities <- function(model, iInC, zcol, dcol, bcol) {
  d <- NROW(iInC)
  n_C <- NCOL(iInC)
  nmax <- n_C * d * d * (2 + 2 * d)
  ri <- ci <- integer(3 * nmax)
  vx <- numeric(3 * nmax)
  rhs <- numeric(nmax)
  r <- 0L
  ptr <- 0L
  add <- function(cols, vals, b) {
    r <<- r + 1L
    idx <- ptr + seq_along(cols)
    ri[idx] <<- r
    ci[idx] <<- cols
    vx[idx] <<- vals
    ptr <<- ptr + length(cols)
    rhs[r] <<- b
  }
  for (C in seq_len(n_C)) {
    inC <- iInC[, C]
    for (i in which(!inC)) {
      for (j in seq_len(d)) {
        if (j == i) next
        z <- zcol[i, j, C]
        ### z - x >= 0, z - b >= 0
        add(c(z, dcol[i, j]), c(1, -1), 0)
        add(c(z, bcol[i, j]), c(1, -1), 0)
        for (k in seq_len(d)) {
          ### Skip rows through loop variables z_ii / z_jj
          if (!inC[k] && k != i && k != j) {
            ### z_ij - x_ki - z_kj >= -1
            add(c(z, dcol[k, i], zcol[k, j, C]), c(1, -1, -1), -1)
          }
          if (k == j || k == i) next
          if (!inC[k]) {
            ### z_ij - z_ik - x_kj >= -1
            add(c(z, zcol[i, k, C], dcol[k, j]), c(1, -1, -1), -1)
          } else {
            ### z_ij - z_ik - b_kj >= -1
            add(c(z, zcol[i, k, C], bcol[k, j]), c(1, -1, -1), -1)
          }
        }
      }
    }
  }
  keep <- seq_len(ptr)
  model$A <- rbind(model$A, Matrix::sparseMatrix(
    i = ri[keep], j = ci[keep], x = vx[keep], dims = c(r, NCOL(model$A))
  ))
  model$rhs <- c(model$rhs, rhs[seq_len(r)])
  model$sense <- c(model$sense, rep(">=", r))
  attr(model, "enc_valid_rows") <- r
  model
}

### A4. w, p: per-z weights and binary decisions (1 = dependence) in the
### order of zcol. Separated decisions (p = 0) on (i, j, C) with i not in C
### are all violated when i -> j is present; for i <-> j those on (i, j, C),
### i not in C, and (j, i, C), j not in C. If that weight exceeds `upper`
### (an upper bound on the optimal objective, e.g. the warm start's), the edge
### is fixed to 0. Returns the model with the fixed edges in attributes.
.enc_fix_edges <- function(model, w, p, iInC, zidx, dcol, bcol, upper,
                           tol = 1e-9) {
  d <- NROW(iInC)
  sep_w <- matrix(0, d, d)
  for (i in seq_len(d)) {
    for (j in seq_len(d)) {
      if (i == j) next
      q <- zidx[i, j, !iInC[i, ]]
      sep_w[i, j] <- sum(w[q] * (p[q] == 0))
    }
  }
  off <- row(sep_w) != col(sep_w)
  fix_d <- off & sep_w > upper + tol
  bi_w <- sep_w + t(sep_w)
  fix_b <- off & bi_w > upper + tol & upper.tri(bi_w)
  model$ub[dcol[fix_d]] <- 0
  model$ub[bcol[fix_b]] <- 0
  attr(model, "enc_fixed_directed") <- sum(fix_d)
  attr(model, "enc_fixed_bidirected") <- sum(fix_b)
  model
}
