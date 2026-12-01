dmg_optim <- function(
  tests, d = 3, max_size = 1, V = letters[1:d],
  trafo = \(x) as.numeric(x <= 0.05),
  warmstart = NULL, edgehints = NULL,
  maximal_element_only = TRUE,
  gurobi_args = list(),
  verbose = FALSE,
  cache = TRUE,
  cache_dir = "./.cache",
  return_model_only = FALSE,
  weight_type = c("const", "log"),
  forbidden = NULL, required = NULL,
  forbidden_bi = NULL, required_bi = NULL,
  forbidden_anc = NULL, required_anc = NULL,
  edge_constraints = NULL, edge_penalty = 0,
  knowledge_target = c("member", "maximal"),
  valid_inequalities = FALSE, fix_edges_upper = NULL,
  ...
) {
  knowledge_target <- match.arg(knowledge_target)
  weight_type <- match.arg(weight_type)
  if (!return_model_only && !requireNamespace("gurobi", quietly = TRUE)) {
    stop("Solver `gurobi` not available.")
  }
  ### Background knowledge (hard constraints, see ?learn_dmg)
  .bk_unsupported(list(...))
  bk <- .bk_validate(V,
    forbidden = forbidden, required = required,
    forbidden_bi = forbidden_bi, required_bi = required_bi,
    forbidden_anc = forbidden_anc, required_anc = required_anc,
    edge_penalty = edge_penalty
  )
  warmstart <- .bk_warmstart_dmg(warmstart, bk)
  ### Knowledge about the true graph constrains some member of the Markov
  ### equivalence class: search without maximality constraints (so the
  ### warm start with forbidden edges removed stays feasible) and return the
  ### maximal element of the class found (see ?learn_dmg)
  member <- knowledge_target == "member" && .bk_any(bk, edge_constraints)
  if (member) {
    maximal_element_only <- FALSE
    if (is.null(gurobi_args$PoolSolutions)) gurobi_args$PoolSolutions <- 1
    if (is.null(gurobi_args$PoolSearchMode)) gurobi_args$PoolSearchMode <- 0
  }
  full_bank <- max_size >= d - 2

  fn <- file.path(
    cache_dir,
    paste0(
      c("lhs", "rhs", "dmin", "bmin", "lmin"), "dim", d, "max",
      max_size, c(".mtx", ".rds", ".rds", ".rds", ".rds")
    )
  )

  ### COMPUTE DIMENSIONS

  max_size <- max_size + 1
  CC <- unlist(sapply(0:max_size, \(x) utils::combn(d, x, simplify = FALSE)),
    recursive = FALSE
  )

  n_d <- d^2 # Number of directed edges (including self-edges)
  n_b <- d * (d - 1) / 2 + d # Number of bidirected edges (including self-edges)
  n_C <- length(CC) # Number of conditioning sets
  n_z <- d^2 * n_C # Number of possible mu-separation statements
  n_l <- d^2 * n_C # Number of possible mu-separation statements
  n_tilde <- ifelse(d < 4, d, 2 * d - 3)

  nI1 <- d^2 * sum(sapply(0:max_size, \(k) choose(d - 1, k)))
  nI2 <- d^3 * sum(sapply(0:max_size, \(k) choose(d - 1, k)))
  nI3 <- d * (d - 1) * d^2 * sum(sapply(0:(max_size - 1), \(k) choose(d - 2, k)))
  nI4 <- d * (d - 1) * d * sum(sapply(0:max_size, \(k) choose(d - 2, k))) +
    d * d * sum(sapply(0:max_size, \(k) choose(d - 1, k)))
  ncd <- nI2 + nI3 + nI4

  nI5 <- nI1
  nI6 <- nI1
  nI7 <- d^3 * sum(sapply(0:(max_size - 1), \(k) choose(d - 1, k)))
  nI8 <- nI7
  ncb <- nI7 + nI8

  nL1 <- nI1
  nL2 <- nI2
  nL3 <- nI3
  nL4 <- nI4
  nL5 <- nI5
  nL6 <- nI7
  nlc <- c(nL1, nL2, nL3, nL4, nL5, nL6)

  ### VECTORIZED INDEX INITIALIZATION

  # Fill column-major (i fastest, then j, then C)
  zijc <- array(seq_len(d * d * n_C), dim = c(d, d, n_C))
  xij <- matrix(n_z + seq_len(d^2), nrow = d, ncol = d)

  # Bidirected edge indices (unchanged)
  bxij <- lower.tri(xij, diag = TRUE)
  bxij[lower.tri(xij, diag = TRUE)] <- n_z + 1:n_b
  dd <- diag(bxij)
  bxij <- bxij + t(bxij)
  diag(bxij) <- dd

  # Lookup table for p-values
  lookup <- lapply(1:d, \(from) {
    lapply(1:d, \(to) {
      lapply(1:length(CC), \(given) {
        if (from != to && all(!(from %in% CC[[given]])) && all(to %in% CC[[given]])) {
          gg <- setdiff(V[CC[[given]]], V[to])
          data.frame(
            from = V[from], to = V[to], given = paste0(gg, collapse = ","),
            array_index = zijc[from, to, given]
          )
        }
      }) |> do.call("rbind", args = _)
    }) |> do.call("rbind", args = _)
  }) |> do.call("rbind", args = _)

  w <- rep(0, n_z)
  p <- rep(0, n_z)
  merged <- dplyr::left_join(tests, lookup, by = c("from", "to", "given"))
  if (anyNA(merged$array_index) || anyDuplicated(merged$array_index)) {
    stop("Invalid or duplicate DMG query keys")
  }
  # Log weights use the raw p-values when the table also carries adjusted ones.
  weight_p <- if ("raw_p_value" %in% names(merged)) {
    merged$raw_p_value
  } else {
    merged$p.value
  }
  valid_p <- function(x) all(is.finite(x) & x >= 0 & x <= 1)
  if (!valid_p(merged$p.value) || !valid_p(weight_p)) {
    stop("DMG p-values must be finite and between zero and one")
  }
  p[merged$array_index] <- merged$p.value
  # Only supplied queries receive weights; missing queries stay unpenalized.
  w[merged$array_index] <- if (weight_type == "const") {
    1
  } else {
    -log2(pmax(weight_p, 2 * .Machine$double.eps)) + 0.1
  }
  merged$weight <- w[merged$array_index]
  p <- trafo(p)

  ### SETUP GUROBI MODEL

  model <- list()
  model$obj <- c(
    w,
    "zijc" = rep(0, n_z),
    "dxij" = rep(0, n_d),
    "bxij" = rep(0, n_b),
    rep(0, ncd),
    rep(0, ncb),
    rep(0, n_l),
    rep(0, sum(nlc))
  )
  model$branchpriority <- rep(0, length(model$obj))
  model$branchpriority[.multigrep(c("xij", "bxij"), names(model$obj))] <- 1

  ### Warm start and edge hints
  guess <- ws_xij <- numeric(n_d)
  bguess <- ws_bxij <- numeric(n_b)
  for (i in seq_len(d)) {
    for (j in seq_len(d)) {
      zidx <- zijc[i, j, , drop = TRUE]
      xidx <- xij[i, j] - n_z
      bidx <- bxij[i, j] - n_z
      if (is.null(edgehints)) {
        guess[xidx] <- as.integer(max(p[zidx]))
        bguess[bidx] <- as.integer(max(p[zidx]))
      } else {
        guess[xidx] <- edgehints[i, j]
        bguess[bidx] <- 1 * (edgehints[i, j] | edgehints[j, i])
      }
      if (is.null(warmstart)) {
        ws_xij[xidx] <- ifelse(i == j, 1, 0)
        ws_bxij[bidx] <- ifelse(i == j, 1, 0)
      } else {
        ws_xij[xidx] <- warmstart$M1[i, j]
        ws_bxij[bidx] <- warmstart$M2[i, j]
      }
    }
  }
  model$varhintval <- rep(NA, length(model$obj))
  model$varhintval[grep("zijc", names(model$obj))] <- p
  model$varhintval[grep("dxij", names(model$obj))] <- guess
  model$varhintval[grep("bxij", names(model$obj))] <- bguess
  model$varhintpri <- rep(0, length(model$obj))
  model$varhintpri[grep("zijc", names(model$obj))] <- 2
  model$varhintpri[grep("dxij", names(model$obj))] <- 2 - guess
  model$varhintpri[grep("bxij", names(model$obj))] <- 2 - bguess
  model$varhintpri <- as.integer(model$varhintpri)
  model$start <- rep(NA, length(model$obj))
  model$start[.multigrep(c("dxij", "bxij"), names(model$obj))] <- c(ws_xij, ws_bxij)
  model$modelsense <- "min"
  model$vtype <- rep(c("C", "B", "I"), c(n_z, n_z + n_b + n_d, ncd + ncb + n_l + sum(nlc)))
  model$lb <- rep(c(0, 0, 0, 1, 1), c(n_z, n_z + n_b + n_d, ncd + ncb, n_l, sum(nlc)))
  model$ub <- rep(c(Inf, 1, 3, n_tilde + 1, Inf), c(n_z, n_z + n_b + n_d, ncd + ncb, n_l, sum(nlc)))
  model$rhs <- c(
    -p,
    p,
    "dmin" = rep(0, ncd),
    "bmin" = rep(0, ncb),
    rep(1, d),
    rep(0, n_z),
    rep(1, d),
    rep(n_tilde + 1, n_l),
    rep(-n_tilde - 1, n_l),
    "lmin" = rep(0, sum(nlc))
  )
  model$sense <- c(
    rep(">=", 2 * n_z),
    rep("=", ncd),
    rep("=", ncb),
    rep("=", d),
    rep("=", n_z),
    rep("=", d),
    rep("<=", n_l),
    rep("<=", n_l),
    rep("=", sum(nlc))
  )

  ### PRECOMPUTE MEMBERSHIP MASK
  # iInC[i, C] = TRUE iff i %in% CC[[C]]
  iInC <- matrix(FALSE, nrow = d, ncol = n_C)
  for (C in seq_len(n_C)) iInC[CC[[C]], C] <- TRUE

  if (cache && all(file.exists(fn))) {
    cat("\nUsing cached constraint matrix and RHS...")
    A <- Matrix::readMM(fn[1])
    rhs <- readRDS(fn[2])
    rhs[1:(2 * n_z)] <- c(-p, p)
    dir_genconmin <- readRDS(fn[3])
    bid_genconmin <- readRDS(fn[4])
    lz_genconmin <- readRDS(fn[5])
    model$rhs <- rhs
  } else {
    A <- MatrixExtra::emptySparse(
      nrow = length(model$rhs),
      ncol = length(model$obj),
      format = "C"
    )

    colnames(A) <- make.unique(rep(
      c("tijC", "zijC", "dxij", "bxij", "wijklC", "vijklC", "lijC", "mijklC"),
      c(n_z, n_z, n_d, n_b, ncd, ncb, n_l, sum(nlc))
    ))
    rownames(A) <- make.unique(c(
      rep("labs", 2 * n_z),
      rep(c("Cmin1d", "Cmin2d", "Cmin3d"), c(nI2, nI3, nI4)),
      rep(c("Cmin1b", "Cmin2b"), c(nI7, nI8)),
      rep("dirself", d),
      rep("trivialmusep", n_z),
      rep("bidself", d),
      rep("ZLcons1", n_l),
      rep("ZLcons2", n_l),
      rep(c("Lmin1d", "Lmin2d", "Lmin3d", "Lmin4d", "Lmin1b", "Lmin2b"), nlc)
    ))

    ### L CONSTRAINTS (L1-L6)

    if (verbose) cat("\nWorking on constraint L1-6")

    # Upper bound on non-zeros: 2 per L1/L5 row, 3 per L2/L4/L6 row, 4 per L3 row
    nnz_L <- 2L * (nL1 + nL5) + 3L * (nL2 + nL4 + nL6) + 4L * nL3
    ci_L <- integer(nnz_L)
    cj_L <- integer(nnz_L)
    cv_L <- numeric(nnz_L)
    ptr <- 1L

    rhs_l <- numeric(sum(nlc))
    # lmin_from_* records which (i,j,C) each L-constraint row belongs to,
    # for building lmin_arr after the loop via split()
    lmin_from_i <- integer(sum(nlc))
    lmin_from_j <- integer(sum(nlc))
    lmin_from_C <- integer(sum(nlc))

    skip <- n_l + n_d + n_b # offset to mijklC columns within the L submatrix
    cntr <- 1L

    rn_L <- .multigrep(c("Lmin1d", "Lmin2d", "Lmin3d", "Lmin4d", "Lmin1b", "Lmin2b"), rownames(A))
    cn_L <- .multigrep(c("lijC", "dxij", "bxij", "mijklC"), colnames(A))

    for (i in seq_len(d)) {
      for (j in seq_len(d)) {
        for (C in seq_len(n_C)) {
          ### L1: !iInC[i,C]
          if (!iInC[i, C]) {
            ci_L[ptr:(ptr + 1L)] <- cntr
            cj_L[ptr:(ptr + 1L)] <- c(skip + cntr, xij[i, j])
            cv_L[ptr:(ptr + 1L)] <- c(1, n_tilde)
            ptr <- ptr + 2L
            rhs_l[cntr] <- n_tilde + 1
            lmin_from_i[cntr] <- i
            lmin_from_j[cntr] <- j
            lmin_from_C[cntr] <- C
            cntr <- cntr + 1L
          }
          for (k in seq_len(d)) {
            ### L2: !iInC[k,C]
            if (!iInC[k, C]) {
              ci_L[ptr:(ptr + 2L)] <- cntr
              cj_L[ptr:(ptr + 2L)] <- c(skip + cntr, xij[k, j], zijc[i, k, C])
              cv_L[ptr:(ptr + 2L)] <- c(1, n_tilde - 1, -1)
              ptr <- ptr + 3L
              rhs_l[cntr] <- n_tilde
              lmin_from_i[cntr] <- i
              lmin_from_j[cntr] <- j
              lmin_from_C[cntr] <- C
              cntr <- cntr + 1L
            }
            ### L3: !iInC[k,C] & iInC[l,C]
            for (l in seq_len(d)) {
              if (!iInC[k, C] && iInC[l, C]) {
                ci_L[ptr:(ptr + 3L)] <- cntr
                cj_L[ptr:(ptr + 3L)] <- c(skip + cntr, xij[k, l], zijc[i, l, C], zijc[k, j, C])
                cv_L[ptr:(ptr + 3L)] <- c(1, n_tilde - 2, -1, -1)
                ptr <- ptr + 4L
                rhs_l[cntr] <- n_tilde - 1
                lmin_from_i[cntr] <- i
                lmin_from_j[cntr] <- j
                lmin_from_C[cntr] <- C
                cntr <- cntr + 1L
              }
            }
            ### L4: !iInC[i,C] & !iInC[k,C]
            if (!iInC[i, C] && !iInC[k, C]) {
              ci_L[ptr:(ptr + 2L)] <- cntr
              cj_L[ptr:(ptr + 2L)] <- c(skip + cntr, xij[k, i], zijc[k, j, C])
              cv_L[ptr:(ptr + 2L)] <- c(1, n_tilde - 1, -1)
              ptr <- ptr + 3L
              rhs_l[cntr] <- n_tilde
              lmin_from_i[cntr] <- i
              lmin_from_j[cntr] <- j
              lmin_from_C[cntr] <- C
              cntr <- cntr + 1L
            }
            ### L6: iInC[k,C]
            if (iInC[k, C]) {
              ci_L[ptr:(ptr + 2L)] <- cntr
              cj_L[ptr:(ptr + 2L)] <- c(skip + cntr, zijc[i, k, C], n_d + bxij[j, k])
              cv_L[ptr:(ptr + 2L)] <- c(1, -1, n_tilde - 1)
              ptr <- ptr + 3L
              rhs_l[cntr] <- n_tilde
              lmin_from_i[cntr] <- i
              lmin_from_j[cntr] <- j
              lmin_from_C[cntr] <- C
              cntr <- cntr + 1L
            }
          }
          ### L5: !iInC[i,C]
          if (!iInC[i, C]) {
            ci_L[ptr:(ptr + 1L)] <- cntr
            cj_L[ptr:(ptr + 1L)] <- c(skip + cntr, n_d + bxij[i, j])
            cv_L[ptr:(ptr + 1L)] <- c(1, n_tilde)
            ptr <- ptr + 2L
            rhs_l[cntr] <- n_tilde + 1
            lmin_from_i[cntr] <- i
            lmin_from_j[cntr] <- j
            lmin_from_C[cntr] <- C
            cntr <- cntr + 1L
          }
        }
      }
    }

    nnz_used <- ptr - 1L
    A[rn_L, cn_L] <- Matrix::sparseMatrix(
      i = ci_L[seq_len(nnz_used)],
      j = cj_L[seq_len(nnz_used)],
      x = cv_L[seq_len(nnz_used)],
      dims = c(length(rn_L), length(cn_L))
    )
    model$rhs[grep("lmin", names(model$rhs))] <- rhs_l

    # Build lmin_arr (d x d x n_C list) for O(1) lookup in M1
    lmin_key <- lmin_from_i + d * (lmin_from_j - 1L) + d^2L * (lmin_from_C - 1L)
    lmin_groups <- split(seq_len(sum(nlc)), lmin_key)
    lmin_arr <- array(list(), dim = c(d, d, n_C))
    for (nm in names(lmin_groups)) {
      key <- as.integer(nm) - 1L
      ii <- (key %% d) + 1L
      jj <- (key %/% d %% d) + 1L
      CC_ <- (key %/% d^2L) + 1L
      lmin_arr[[ii, jj, CC_]] <- lmin_groups[[nm]]
    }

    ### CONSTRAINTS FOR Z and L CONSISTENCY

    # Each block has O(n_z) nonzeros. Dense identities allocate gigabytes
    # for d10 restricted models before the solver even starts.
    D <- Matrix::Diagonal(n_z)
    cmat_zl <- rbind(cbind(D, D), cbind(-D * n_tilde, -D))
    A[
      .multigrep(c("ZLcons1", "ZLcons2"), rownames(A)),
      .multigrep(c("zijC", "lijC"), colnames(A))
    ] <- cmat_zl

    ### CONSTRAINT: dir. self-edges = 1 (vectorized)

    A[
      grep("dirself", rownames(A)),
      grep("dxij", colnames(A))
    ] <- Matrix::sparseMatrix(
      i = seq_len(d), j = diag(xij) - n_z, x = rep(1, d),
      dims = c(d, n_d)
    )

    ### CONSTRAINT: bid. self-edges = 1 (vectorized)

    A[
      grep("bidself", rownames(A)),
      grep("bxij", colnames(A))
    ] <- Matrix::sparseMatrix(
      i = seq_len(d), j = diag(bxij) - n_z, x = rep(1, d),
      dims = c(d, n_b)
    )

    ### CONSTRAINT: zijC = 0 when i in C (vectorized)

    trivial_ijC <- unlist(lapply(seq_len(n_C), \(C) {
      ii <- CC[[C]]
      if (length(ii) > 0L) as.integer(zijc[ii, , C]) else integer(0L)
    }))
    if (length(trivial_ijC) > 0L) {
      tmp <- A[grep("trivialmusep", rownames(A)), grep("zijC", colnames(A))]
      tmp[cbind(trivial_ijC, trivial_ijC)] <- 1
      A[grep("trivialmusep", rownames(A)), grep("zijC", colnames(A))] <- tmp
    }

    ### CONSTRAINTS FOR LINEARIZING THE OBJECTIVE

    cmat_t <- rbind(cbind(D, -D), cbind(D, D))
    A[
      grep("labs", rownames(A)),
      .multigrep(c("tijC", "zijC"), colnames(A))
    ] <- cmat_t

    ### I2-4 CONSTRAINTS

    if (verbose) cat("\nWorking on constraint I2-4")

    nnz_I <- 3L * nI2 + 4L * nI3 + 3L * nI4
    ci_I <- integer(nnz_I)
    cj_I <- integer(nnz_I)
    cv_I <- numeric(nnz_I)
    ptr <- 1L

    rhs_d <- numeric(ncd)
    dmin_from_i <- integer(ncd)
    dmin_from_j <- integer(ncd)

    skip <- n_z # offset to wijklC columns within the I2-4 submatrix
    cntr <- 1L

    rn_I <- .multigrep(c("Cmin1d", "Cmin2d", "Cmin3d"), rownames(A))
    cn_I <- .multigrep(c("zijC", "wijklC"), colnames(A))

    for (i in seq_len(d)) {
      for (j in seq_len(d)) {
        for (C in seq_len(n_C)) {
          for (k in seq_len(d)) {
            ### I2: !iInC[i,C]
            if (!iInC[i, C]) {
              ci_I[ptr:(ptr + 2L)] <- cntr
              cj_I[ptr:(ptr + 2L)] <- c(skip + cntr, zijc[k, i, C], zijc[k, j, C])
              cv_I[ptr:(ptr + 2L)] <- c(1, 1, -1)
              ptr <- ptr + 3L
              rhs_d[cntr] <- 1
              dmin_from_i[cntr] <- i
              dmin_from_j[cntr] <- j
              cntr <- cntr + 1L
            }
            ### I3: !iInC[i,C] & iInC[j,C]
            if (!iInC[i, C] && iInC[j, C]) {
              for (l in seq_len(d)) {
                ci_I[ptr:(ptr + 3L)] <- cntr
                cj_I[ptr:(ptr + 3L)] <- c(skip + cntr, zijc[k, j, C], zijc[i, l, C], zijc[k, l, C])
                cv_I[ptr:(ptr + 3L)] <- c(1, 1, 1, -1)
                ptr <- ptr + 4L
                rhs_d[cntr] <- 2
                dmin_from_i[cntr] <- i
                dmin_from_j[cntr] <- j
                cntr <- cntr + 1L
              }
            }
            ### I4: !iInC[i,C] & !iInC[j,C]
            if (!iInC[i, C] && !iInC[j, C]) {
              ci_I[ptr:(ptr + 2L)] <- cntr
              cj_I[ptr:(ptr + 2L)] <- c(skip + cntr, zijc[i, k, C], zijc[j, k, C])
              cv_I[ptr:(ptr + 2L)] <- c(1, 1, -1)
              ptr <- ptr + 3L
              rhs_d[cntr] <- 1
              dmin_from_i[cntr] <- i
              dmin_from_j[cntr] <- j
              cntr <- cntr + 1L
            }
          }
        }
      }
    }

    nnz_used <- ptr - 1L
    A[rn_I, cn_I] <- Matrix::sparseMatrix(
      i = ci_I[seq_len(nnz_used)],
      j = cj_I[seq_len(nnz_used)],
      x = cv_I[seq_len(nnz_used)],
      dims = c(length(rn_I), length(cn_I))
    )
    model$rhs[grep("dmin", names(model$rhs))] <- rhs_d

    # Build dmin_arr (d x d list) for O(1) lookup in J1
    dmin_key <- dmin_from_i + d * (dmin_from_j - 1L)
    dmin_groups <- split(seq_len(ncd), dmin_key)
    dmin_arr <- array(list(), dim = c(d, d))
    for (nm in names(dmin_groups)) {
      key <- as.integer(nm) - 1L
      ii <- (key %% d) + 1L
      jj <- (key %/% d) + 1L
      dmin_arr[[ii, jj]] <- dmin_groups[[nm]]
    }

    ### I7-8 CONSTRAINTS

    if (verbose) cat("\nWorking on constraint I7-8")

    nnz_B <- 3L * ncb
    ci_B <- integer(nnz_B)
    cj_B <- integer(nnz_B)
    cv_B <- numeric(nnz_B)
    ptr <- 1L

    rhs_b <- numeric(ncb)
    bmin_from_i <- integer(ncb)
    bmin_from_j <- integer(ncb)

    skip <- n_z
    cntr <- 1L

    rn_B <- .multigrep(c("Cmin1b", "Cmin2b"), rownames(A))
    cn_B <- .multigrep(c("zijC", "vijklC"), colnames(A))

    for (i in seq_len(d)) {
      for (j in seq_len(d)) {
        for (C in seq_len(n_C)) {
          for (k in seq_len(d)) {
            ### I7: iInC[j,C]
            if (iInC[j, C]) {
              ci_B[ptr:(ptr + 2L)] <- cntr
              cj_B[ptr:(ptr + 2L)] <- c(skip + cntr, zijc[k, j, C], zijc[k, i, C])
              cv_B[ptr:(ptr + 2L)] <- c(1, 1, -1)
              ptr <- ptr + 3L
              rhs_b[cntr] <- 1
              bmin_from_i[cntr] <- i
              bmin_from_j[cntr] <- j
              cntr <- cntr + 1L
            }
            ### I8: iInC[i,C]
            if (iInC[i, C]) {
              ci_B[ptr:(ptr + 2L)] <- cntr
              cj_B[ptr:(ptr + 2L)] <- c(skip + cntr, zijc[k, j, C], zijc[k, i, C])
              cv_B[ptr:(ptr + 2L)] <- c(1, -1, 1)
              ptr <- ptr + 3L
              rhs_b[cntr] <- 1
              bmin_from_i[cntr] <- i
              bmin_from_j[cntr] <- j
              cntr <- cntr + 1L
            }
          }
        }
      }
    }

    nnz_used <- ptr - 1L
    A[rn_B, cn_B] <- Matrix::sparseMatrix(
      i = ci_B[seq_len(nnz_used)],
      j = cj_B[seq_len(nnz_used)],
      x = cv_B[seq_len(nnz_used)],
      dims = c(length(rn_B), length(cn_B))
    )
    model$rhs[grep("bmin", names(model$rhs))] <- rhs_b

    # Build bmin_arr (d x d list) for O(1) lookup in J2
    bmin_key <- bmin_from_i + d * (bmin_from_j - 1L)
    bmin_groups <- split(seq_len(ncb), bmin_key)
    bmin_arr <- array(list(), dim = c(d, d))
    for (nm in names(bmin_groups)) {
      key <- as.integer(nm) - 1L
      ii <- (key %% d) + 1L
      jj <- (key %/% d) + 1L
      bmin_arr[[ii, jj]] <- bmin_groups[[nm]]
    }

    ### Min constraint J1 — vectorized C-loop via iInC

    if (verbose) cat("\nWorking on constraint J1")

    dir_genconmin <- vector("list", d * (d - 1L))
    idx <- 1L
    for (i in seq_len(d)) {
      Cs_valid <- which(!iInC[i, ])
      for (j in seq_len(d)) {
        if (i != j) {
          zidx <- as.integer(zijc[i, j, Cs_valid])
          dir_genconmin[[idx]] <- list(
            resvar = n_z + xij[i, j],
            vars = sort(c(
              n_z + zidx,
              2L * n_z + n_d + n_b + unlist(dmin_arr[[i, j]])
            ))
          )
          idx <- idx + 1L
        }
      }
    }

    ### Min constraint J2
    if (verbose) cat("\nWorking on constraint J2")

    bid_genconmin <- vector("list", d * (d - 1L) / 2L)
    idx <- 1L
    for (i in seq_len(d)) {
      Cs_valid_i <- which(!iInC[i, ])
      for (j in seq_len(d)) {
        if (i < j) {
          Cs_valid_j <- which(!iInC[j, ])
          zidx1 <- as.integer(zijc[i, j, Cs_valid_i])
          zidx2 <- as.integer(zijc[j, i, Cs_valid_j])
          bid_genconmin[[idx]] <- list(
            resvar = n_z + n_d + bxij[i, j],
            vars = sort(c(
              n_z + zidx1,
              n_z + zidx2,
              2L * n_z + n_d + n_b + ncd + unlist(bmin_arr[[i, j]])
            ))
          )
          idx <- idx + 1L
        }
      }
    }

    ### Min constraint M1

    if (verbose) cat("\nWorking on constraint M1")

    n_lz <- sum(!iInC) * d
    lz_genconmin <- vector("list", n_lz)
    idx <- 1L
    for (i in seq_len(d)) {
      Cs_valid <- which(!iInC[i, ])
      for (j in seq_len(d)) {
        for (C in Cs_valid) {
          lz_genconmin[[idx]] <- list(
            resvar = 2L * n_z + n_d + n_b + ncd + ncb + zijc[i, j, C],
            vars = sort(
              2L * n_z + n_d + n_b + ncd + ncb + n_l + unlist(lmin_arr[[i, j, C]])
            )
          )
          idx <- idx + 1L
        }
      }
    }
    lz_genconmin <- lz_genconmin[seq_len(idx - 1L)]

    if (cache) {
      if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)
      Matrix::writeMM(A, fn[1])
      saveRDS(model$rhs, fn[2])
      saveRDS(dir_genconmin, fn[3])
      saveRDS(bid_genconmin, fn[4])
      saveRDS(lz_genconmin, fn[5])
    }
  }

  if (maximal_element_only) {
    model$genconmin <- c(dir_genconmin, bid_genconmin, lz_genconmin)
  } else {
    if (is.null(gurobi_args$PoolSolutions)) {
      warning("Setting gurobi arguments `PoolSolutions` to 5.")
      gurobi_args$PoolSolutions <- 5
    }
    if (is.null(gurobi_args$PoolSearchMode)) {
      warning("Setting gurobi arguments `PoolSearchMode` to 2.")
      gurobi_args$PoolSearchMode <- 2
    }
    model$genconmin <- lz_genconmin
  }

  model$A <- A

  ### Background knowledge as bounds, objective coefficients and appended
  ### rows/columns (after the cached constraint matrix, so caches are unaffected)
  dcol <- n_z + xij
  bcol <- n_z + n_d + bxij
  model <- .bk_impose(model, bk, edge_constraints, dcol, bcol, V)

  ### Experimental strengthening (see R/encoding-cuts.R); off by default
  enc_info <- list(valid_rows = 0L, fixed_directed = 0L, fixed_bidirected = 0L)
  if (isTRUE(valid_inequalities)) {
    model <- .enc_valid_inequalities(model, iInC, n_z + zijc, dcol, bcol)
    enc_info$valid_rows <- attr(model, "enc_valid_rows")
  }
  if (!is.null(fix_edges_upper)) {
    model <- .enc_fix_edges(model, w, p, iInC, zijc, dcol, bcol, fix_edges_upper)
    enc_info$fixed_directed <- attr(model, "enc_fixed_directed")
    enc_info$fixed_bidirected <- attr(model, "enc_fixed_bidirected")
  }
  attr(model, "enc_info") <- enc_info

  if (return_model_only) {
    return(model)
  }

  if (verbose) cat("\nModel setup done. Solving now...\n")

  ### SOLVE
  sol <- gurobi::gurobi(model, gurobi_args)

  ### No incumbent (infeasible background knowledge, or the solver stopped
  ### before finding a feasible solution): return the solver output only
  if (is.null(sol$x)) {
    return(structure(list(M1 = NULL, M2 = NULL),
      class = "dmg", optim = sol, tests = merged
    ))
  }

  ### Convert solution to DMG
  .to_dmg <- function(x) {
    mucon <- x[n_z + 1:n_z]
    lpath <- x[2 * n_z + n_d + n_b + ncd + ncb + 1:n_l]
    M1 <- M2 <- matrix(0, nrow = d, ncol = d)
    dimnames(M1) <- dimnames(M2) <- list(V, V)
    M1[] <- x[2 * n_z + 1:n_d]
    M2[lower.tri(diag(d), diag = TRUE)] <- x[2 * n_z + n_d + 1:n_b]
    dd <- diag(M2)
    M2 <- M2 + t(M2)
    diag(M2) <- dd
    tmp <- zijc
    tmp[] <- mucon
    structure(list(M1 = M1, M2 = M2),
      class = "dmg",
      mucon = tmp, lpath = lpath
    )
  }

  pool <- lapply(sol$pool, function(x) {
    xs <- if (!is.null(x$poolnx)) x$poolnx else if (!is.null(x$xn)) x$xn else x$x
    .to_dmg(xs)
  })
  mucon <- sol$x[n_z + 1:n_z]
  lpath <- sol$x[2 * n_z + n_d + n_b + ncd + ncb + 1:n_l]
  merged$mucon <- mucon[merged$array_index]
  merged$lpath <- lpath[merged$array_index]

  dimnames(zijc) <- list(V, V, sapply(CC, \(x) paste0(V[x], collapse = ",")))
  zijc[] <- sol$x[n_z + 1:n_z]

  ltmp <- zijc
  ltmp[] <- lpath

  G <- .to_dmg(sol$x)
  knowledge_member <- NULL
  if (member) {
    knowledge_member <- G
    if (full_bank) {
      plain <- list(M1 = round(unclass(G)$M1), M2 = round(unclass(G)$M2))
      Gmax <- find_max_dmg(plain, max_size = d - 2)
      G$M1 <- Gmax$M1
      G$M2 <- Gmax$M2
    }
  }

  structure(
    G,
    class = "dmg", optim = sol, tests = merged, pool = pool,
    knowledge_member = knowledge_member, enc_info = enc_info,
    z = mucon, xd = sol$x[2 * n_z + 1:n_d],
    xb = sol$x[2 * n_z + n_d + 1:n_b], zijc = zijc, lijc = ltmp,
    CC = CC, variable_names = colnames(A)
  )
}
