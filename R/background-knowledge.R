### Background knowledge for dmg_optim() -------------------------------------
###
### Ported from glip (NEWS 0.0-1.9000, R/helpers.R) and adapted to the
### mu-separation encoding of dmg_optim(). All constraints are imposed after
### the cached constraint matrix is loaded (bounds, objective coefficients,
### appended rows and columns), so the caches are unaffected.
###
### Conventions: B[i, j] = 1 refers to the directed edge i -> j (M1[i, j]),
### the bidirected edge i <-> j (M2, symmetric), or the ancestral relation
### "i is an ancestor of j" (a directed path i -> ... -> j). Diagonal entries
### are ignored (self-edges are always present in a DMG).


### Arguments of glip that DMGs cannot use (no undirected edges)
.bk_args_dmg_unsupported <- c("forbidden_undirected", "required_undirected")

### Check dimensions of a d x d matrix and order rows and columns as in V
.bk_align <- function(B, V, name) {
  d <- length(V)
  B <- as.matrix(B)
  if (!identical(dim(B), c(d, d))) {
    stop("`", name, "` must be a ", d, " by ", d, " matrix.")
  }
  rn <- rownames(B)
  cn <- colnames(B)
  if (!is.null(rn) || !is.null(cn)) {
    if (!setequal(rn, V) || !setequal(cn, V)) {
      stop("Row and column names of `", name, "` must match `V`.")
    }
    B <- B[V, V, drop = FALSE]
  }
  if (!is.numeric(B) && !is.logical(B)) {
    stop("`", name, "` must be a numeric or logical matrix.")
  }
  B
}

### Check and normalize a d x d 0/1 background knowledge matrix
.bk_check <- function(B, V, name, symmetric = FALSE) {
  if (is.null(B)) {
    return(NULL)
  }
  B <- .bk_align(B, V, name)
  if (anyNA(B) || !all(B %in% c(0, 1))) {
    stop("`", name, "` must contain only 0/1 (or logical) entries.")
  }
  B <- 1 * B
  diag(B) <- 0
  if (symmetric) {
    B <- 1 * (B + t(B) > 0)
  }
  dimnames(B) <- list(V, V)
  if (!any(B == 1)) {
    return(NULL)
  }
  B
}

### Error if a pair is both forbidden and required
.bk_conflict <- function(Fb, Rq, what) {
  if (!is.null(Fb) && !is.null(Rq) && any(Fb == 1 & Rq == 1)) {
    stop(what, " cannot be both forbidden and required.")
  }
  invisible(NULL)
}

### Validate edge_penalty
.bk_penalty <- function(edge_penalty) {
  if (!is.numeric(edge_penalty) || length(edge_penalty) != 1 ||
    !is.finite(edge_penalty) || edge_penalty < 0) {
    stop("`edge_penalty` must be a single non-negative number.")
  }
  edge_penalty
}

### Validate and normalize all background knowledge arguments
.bk_validate <- function(V, forbidden = NULL, required = NULL,
                         forbidden_bi = NULL, required_bi = NULL,
                         forbidden_anc = NULL, required_anc = NULL,
                         edge_penalty = 0) {
  bk <- list(
    forbidden = .bk_check(forbidden, V, "forbidden"),
    required = .bk_check(required, V, "required"),
    forbidden_bi = .bk_check(forbidden_bi, V, "forbidden_bi", symmetric = TRUE),
    required_bi = .bk_check(required_bi, V, "required_bi", symmetric = TRUE),
    forbidden_anc = .bk_check(forbidden_anc, V, "forbidden_anc"),
    required_anc = .bk_check(required_anc, V, "required_anc"),
    edge_penalty = .bk_penalty(edge_penalty)
  )
  .bk_conflict(bk[["forbidden"]], bk[["required"]], "Edges")
  .bk_conflict(bk[["forbidden_bi"]], bk[["required_bi"]], "Bidirected edges")
  .bk_conflict(bk[["forbidden_anc"]], bk[["required_anc"]], "Ancestral relations")
  ### A required edge i -> j makes i an ancestor of j
  .bk_conflict(bk[["forbidden_anc"]], bk[["required"]], "An edge i -> j and the ancestral relation i to j")
  bk
}

### Is any hard background knowledge given (edge_penalty alone is not)?
.bk_any <- function(bk, edge_constraints) {
  hard <- bk[setdiff(names(bk), "edge_penalty")]
  any(!vapply(hard, is.null, logical(1))) || length(.ec_list(edge_constraints)) > 0
}

### Error for background knowledge arguments (passed via ...) that DMGs do
### not support
.bk_unsupported <- function(dots) {
  bad <- intersect(names(dots), .bk_args_dmg_unsupported)
  if (length(bad)) {
    stop(
      paste0("`", bad, "`", collapse = ", "),
      " not supported by dmg_optim(): DMGs have no undirected edges."
    )
  }
  invisible(NULL)
}

### Make a warm start adjacency matrix consistent with forbidden (zero) and
### required (one) edges
.bk_warmstart <- function(W, zero = NULL, one = NULL) {
  if (!is.matrix(W)) {
    return(W)
  }
  if (!is.null(zero)) W[zero == 1] <- 0
  if (!is.null(one)) W[one == 1] <- 1
  W
}

### Apply the edge background knowledge to a warm start DMG (list with M1, M2)
.bk_warmstart_dmg <- function(warmstart, bk) {
  if (is.null(warmstart)) {
    return(warmstart)
  }
  warmstart$M1 <- .bk_warmstart(warmstart$M1, bk[["forbidden"]], bk[["required"]])
  warmstart$M2 <- .bk_warmstart(warmstart$M2, bk[["forbidden_bi"]], bk[["required_bi"]])
  warmstart
}

### Append `n` columns to a Gurobi model list (all per-variable fields)
.bk_add_cols <- function(model, n, lb = 0, ub = 1, vtype = "C", obj = 0) {
  if (n == 0) {
    return(model)
  }
  model$A <- cbind(model$A, Matrix::sparseMatrix(
    i = integer(0), j = integer(0), x = numeric(0),
    dims = c(NROW(model$A), n)
  ))
  model$obj <- c(model$obj, rep(obj, n))
  model$lb <- c(model$lb, rep(lb, length.out = n))
  model$ub <- c(model$ub, rep(ub, length.out = n))
  model$vtype <- c(model$vtype, rep(vtype, n))
  for (f in c("start", "varhintval")) {
    if (!is.null(model[[f]])) model[[f]] <- c(model[[f]], rep(NA, n))
  }
  for (f in c("varhintpri", "branchpriority")) {
    if (!is.null(model[[f]])) model[[f]] <- c(model[[f]], rep(0L, n))
  }
  model
}

### Append rows (sparse triplets with columns indexing the full model)
.bk_add_rows <- function(model, i, j, x, rhs, sense) {
  if (!length(rhs)) {
    return(model)
  }
  model$A <- rbind(model$A, Matrix::sparseMatrix(
    i = i, j = j, x = x, dims = c(length(rhs), NCOL(model$A))
  ))
  model$rhs <- c(model$rhs, rhs)
  model$sense <- c(model$sense, sense)
  model
}

### Impose background knowledge on a dmg_optim() model. `dcol` and `bcol`
### are d x d matrices with the model column of the directed (i -> j) and
### bidirected (i <-> j, symmetric) edge indicators.
.bk_impose <- function(model, bk, edge_constraints, dcol, bcol, V) {
  d <- length(V)
  off <- row(dcol) != col(dcol)

  ### Fix edges by bounds
  .fix <- function(model, B, cols, which, value) {
    if (!is.null(B)) model[[which]][cols[B == 1 & off]] <- value
    model
  }
  model <- .fix(model, bk[["forbidden"]], dcol, "ub", 0)
  model <- .fix(model, bk[["required"]], dcol, "lb", 1)
  model <- .fix(model, bk[["forbidden_bi"]], bcol, "ub", 0)
  model <- .fix(model, bk[["required_bi"]], bcol, "lb", 1)
  if (any(model$lb > model$ub)) {
    stop("Background knowledge contradicts fixed variables of the encoding.")
  }

  ### Edge penalty on the non-self edge indicators (each bidirected edge once)
  if (bk[["edge_penalty"]] > 0) {
    model$obj[dcol[off]] <- model$obj[dcol[off]] + bk[["edge_penalty"]]
    bu <- unique(bcol[upper.tri(bcol)])
    model$obj[bu] <- model$obj[bu] + bk[["edge_penalty"]]
  }

  ### Ancestral relations: directed paths in the graph of directed edges
  arcs <- which(off, arr.ind = TRUE) # (k, l) with k != l
  narc <- NROW(arcs)

  ### Forbidden: i is not an ancestor of j. Reachability r_k from i with
  ### r_i = 1, r_l >= r_k + x_kl - 1 for all arcs, and r_j = 0; the least
  ### solution is the true reachability, so r_j = 0 is feasible iff there is
  ### no directed path from i to j.
  if (!is.null(bk[["forbidden_anc"]])) {
    src <- unique(which(bk[["forbidden_anc"]] == 1, arr.ind = TRUE)[, 1])
    for (i in src) {
      c0 <- NCOL(model$A)
      ub <- rep(1, d)
      ub[bk[["forbidden_anc"]][i, ] == 1] <- 0
      lb <- rep(0, d)
      lb[i] <- 1
      model <- .bk_add_cols(model, d, lb = lb, ub = ub, vtype = "C")
      rr <- rep(seq_len(narc), each = 3)
      cc <- as.vector(rbind(c0 + arcs[, 2], c0 + arcs[, 1], dcol[arcs]))
      xx <- rep(c(1, -1, -1), narc)
      model <- .bk_add_rows(model, rr, cc, xx, rep(-1, narc), rep(">=", narc))
    }
  }

  ### Required: i is an ancestor of j. A unit flow from i to j through arcs
  ### with capacity x_kl exists iff there is a directed path from i to j.
  if (!is.null(bk[["required_anc"]])) {
    req <- which(bk[["required_anc"]] == 1, arr.ind = TRUE)
    for (r in seq_len(NROW(req))) {
      i <- req[r, 1]
      j <- req[r, 2]
      c0 <- NCOL(model$A)
      model <- .bk_add_cols(model, narc, lb = 0, ub = 1, vtype = "C")
      fcol <- c0 + seq_len(narc)
      ### Capacities f_kl <= x_kl
      model <- .bk_add_rows(
        model, rep(seq_len(narc), 2), c(fcol, dcol[arcs]),
        rep(c(1, -1), each = narc), rep(0, narc), rep("<=", narc)
      )
      ### Flow conservation: out - in = 1 at i, -1 at j, 0 elsewhere
      rr <- c(arcs[, 1], arcs[, 2])
      cc <- c(fcol, fcol)
      xx <- rep(c(1, -1), each = narc)
      rhs <- numeric(d)
      rhs[i] <- 1
      rhs[j] <- -1
      model <- .bk_add_rows(model, rr, cc, xx, rhs, rep("=", d))
    }
  }

  ### General linear constraints on the edge indicators
  cons <- .ec_list(edge_constraints)
  if (length(cons)) {
    ii <- jj <- xx <- list()
    for (k in seq_along(cons)) {
      ck <- cons[[k]]
      if (!is.list(ck)) {
        stop("Edge constraint ", k, " must be a list.")
      }
      fields <- setdiff(names(ck), c("sense", "rhs"))
      bad <- setdiff(fields, c("coef", "coef_bi"))
      if (length(bad)) {
        stop(
          "Edge constraint ", k, ": ", paste0("`", bad, "`", collapse = ", "),
          " not supported (supported: `coef`, `coef_bi`)."
        )
      }
      if (!length(fields)) {
        stop("Edge constraint ", k, " has no coefficient matrix.")
      }
      if (length(ck$sense) != 1 || !ck$sense %in% c("<=", ">=", "=")) {
        stop("Edge constraint ", k, ": `sense` must be one of \"<=\", \">=\", \"=\".")
      }
      if (!is.numeric(ck$rhs) || length(ck$rhs) != 1 || !is.finite(ck$rhs)) {
        stop("Edge constraint ", k, ": `rhs` must be a single finite number.")
      }
      for (f in fields) {
        cf <- 1 * .bk_align(ck[[f]], V, f)
        if (anyNA(cf) || any(!is.finite(cf))) {
          stop("Edge constraint ", k, ": `", f, "` must be finite.")
        }
        if (f == "coef") {
          sel <- off & cf != 0
          cols <- dcol[sel]
        } else {
          if (!isSymmetric(unname(cf))) {
            stop("Edge constraint ", k, ": `coef_bi` must be symmetric.")
          }
          sel <- upper.tri(cf) & cf != 0
          cols <- bcol[sel]
        }
        ii <- c(ii, list(rep(k, sum(sel))))
        jj <- c(jj, list(cols))
        xx <- c(xx, list(cf[sel]))
      }
    }
    model <- .bk_add_rows(
      model, unlist(ii), unlist(jj), unlist(xx),
      vapply(cons, \(x) as.numeric(x$rhs), numeric(1)),
      vapply(cons, \(x) x$sense, character(1))
    )
  }
  model
}

### Normalize edge_constraints to a list of constraints
.ec_list <- function(cons) {
  if (!length(cons)) {
    return(list())
  }
  if (!is.list(cons)) {
    stop("`edge_constraints` must be a list of constraints.")
  }
  if (!is.null(cons$sense)) {
    cons <- list(cons)
  }
  cons
}
