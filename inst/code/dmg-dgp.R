### Data-generating process for the DMG simulations: a stationary VAR on the
### latent-augmented graph, observed processes only.
### Sourced by dmg-sim.R and dmg-case-preparation.R.

# Simulate n observations from a VAR(max(lags)) process corresponding to G.
#
# Effects:
#   ar_own    observed own-lag persistence,
#   ar_coef   directed (observed -> observed) cross-lag coefficient,
#   ar_conf   latent confounder -> observed coefficient (bidirected edges),
#   ar_lat    latent confounder own-lag persistence,
#   noise_sd  innovation standard deviation.
# The graph structure is applied at every lag in `lags` so that the tests (which
# condition on all of those lags) can pick up every edge.
#
# The graph is represented via createD0(), which adds one exogenous latent node
# per bidirected edge.  A persistent, strongly coupled latent makes the
# confounding-induced (apparent) Granger effects comparable in size to the
# direct ones, so the mu-separation oracle is recoverable from the data.  A
# common scale for the *observed* sub-system is found by bisection so its
# companion matrix has spectral radius <= 0.9; random graphs are otherwise
# sometimes explosive.  The latent nodes are exogenous sources and are excluded
# from that check, so their (stronger) coupling is not scaled away.
#
# Returns the observed data; with return_model = TRUE a list with the data, the
# (scaled) augmented VAR(1) coefficient matrix A and the augmented node names.
#
# With lag_weights (one weight per lag in `lags`), the observed processes get
# the coefficients times the lag's weight at each lag (e.g. lags = 1:2,
# lag_weights = c(.5, .5) splits each effect equally over lags 1 and 2), while
# the latent processes keep their own persistence at lag 1 only. A is then the
# companion matrix of the augmented VAR(max(lags)); its first block of rows and
# columns is the current state, so V_aug names that block. Without lag_weights
# the original code path (same coefficient at every lag) is used unchanged.
dgp <- function(G, n, ar_own, ar_coef, lags, ar_conf = ar_coef, ar_lat = ar_own,
                noise_sd = 1, burnin = 200L, return_model = FALSE,
                lag_weights = NULL) {
  if (!is.null(lag_weights)) {
    return(dgp_weighted(G, n, ar_own, ar_coef, lags, ar_conf, ar_lat,
                        noise_sd, burnin, return_model, lag_weights))
  }
  V <- rownames(G$M1)
  lags <- sort(unique(as.integer(lags)))
  max_lag <- max(lags)

  G_aug <- createD0(G)
  V_aug <- rownames(G_aug$M1)
  d <- length(V)
  d_aug <- length(V_aug)
  is_lat <- seq_len(d_aug) > d

  A <- matrix(0, d_aug, d_aug)
  diag(A) <- ifelse(is_lat, ar_lat, ar_own)
  for (i in seq_len(d_aug)) {
    for (j in seq_len(d_aug)) {
      if (i != j && G_aug$M1[j, i] == 1L) {
        A[i, j] <- if (is_lat[j]) ar_conf else ar_coef
      }
    }
  }

  # Companion matrix of the observed sub-system under VAR(lags).
  obs <- !is_lat
  B <- A[obs, obs, drop = FALSE]
  make_comp <- function(scale) {
    C <- matrix(0, d * max_lag, d * max_lag)
    for (l in lags) {
      C[seq_len(d), (l - 1L) * d + seq_len(d)] <- B * scale
    }
    if (max_lag > 1L) {
      C[d + seq_len(d * (max_lag - 1L)),
        seq_len(d * (max_lag - 1L))] <- diag(d * (max_lag - 1L))
    }
    C
  }
  spec_radius <- function(scale) {
    max(Mod(eigen(make_comp(scale), only.values = TRUE)$values))
  }
  rho <- spec_radius(1)
  if (is.finite(rho) && rho > 0.9) {
    lo <- 0
    hi <- 1
    for (i in seq_len(50L)) {
      mid <- (lo + hi) / 2
      if (spec_radius(mid) > 0.9) hi <- mid else lo <- mid
    }
    A[obs, obs] <- A[obs, obs] * lo
  }

  total <- n + burnin
  X <- matrix(0, total + max_lag, d_aug)
  for (t in seq.int(max_lag + 1L, total + max_lag)) {
    val <- noise_sd * rnorm(d_aug)
    for (l in lags) val <- val + as.numeric(A %*% X[t - l, ])
    X[t, ] <- val
  }
  out <- as.data.frame(X[seq.int(max_lag + burnin + 1L, total + max_lag), , drop = FALSE])
  colnames(out) <- V_aug
  data <- out[, V, drop = FALSE]
  if (return_model) {
    return(list(data = data, A = A, V_aug = V_aug))
  }
  data
}

# VAR(max(lags)) with lag-specific weights on the observed processes; see dgp().
dgp_weighted <- function(G, n, ar_own, ar_coef, lags, ar_conf, ar_lat,
                         noise_sd, burnin, return_model, lag_weights) {
  V <- rownames(G$M1)
  lags <- as.integer(lags)
  if (length(lag_weights) != length(lags) || anyDuplicated(lags) ||
      any(lags < 1L) || any(!is.finite(lag_weights)) || any(lag_weights < 0)) {
    stop("One nonnegative weight per distinct positive lag required")
  }
  p <- max(lags)

  G_aug <- createD0(G)
  V_aug <- rownames(G_aug$M1)
  d <- length(V)
  d_aug <- length(V_aug)
  is_lat <- seq_len(d_aug) > d
  obs <- !is_lat

  # Base coefficients as in dgp(); A[i, j] is the effect of j on i.
  A <- matrix(0, d_aug, d_aug)
  diag(A) <- ifelse(is_lat, ar_lat, ar_own)
  for (i in seq_len(d_aug)) {
    for (j in seq_len(d_aug)) {
      if (i != j && G_aug$M1[j, i] == 1L) {
        A[i, j] <- if (is_lat[j]) ar_conf else ar_coef
      }
    }
  }

  # Lag matrices: observed rows weighted per lag; latent rows AR(1) only.
  lag_matrix <- function(l, scale) {
    w <- if (l %in% lags) lag_weights[match(l, lags)] else 0
    M <- matrix(0, d_aug, d_aug)
    M[obs, ] <- A[obs, ] * w
    M[obs, obs] <- M[obs, obs] * scale
    if (l == 1L) M[is_lat, ] <- A[is_lat, ]
    M
  }
  companion <- function(mats) {
    k <- nrow(mats[[1L]])
    C <- matrix(0, k * p, k * p)
    for (l in seq_len(p)) C[seq_len(k), (l - 1L) * k + seq_len(k)] <- mats[[l]]
    if (p > 1L) C[k + seq_len(k * (p - 1L)), seq_len(k * (p - 1L))] <- diag(k * (p - 1L))
    C
  }
  # Common scale for the observed sub-system, as in dgp().
  spec_radius <- function(scale) {
    mats <- lapply(seq_len(p), function(l) lag_matrix(l, scale)[obs, obs, drop = FALSE])
    max(Mod(eigen(companion(mats), only.values = TRUE)$values))
  }
  scale <- 1
  if (is.finite(spec_radius(1)) && spec_radius(1) > 0.9) {
    lo <- 0
    hi <- 1
    for (i in seq_len(50L)) {
      mid <- (lo + hi) / 2
      if (spec_radius(mid) > 0.9) hi <- mid else lo <- mid
    }
    scale <- lo
  }
  mats <- lapply(seq_len(p), function(l) lag_matrix(l, scale))

  total <- n + burnin
  X <- matrix(0, total + p, d_aug)
  for (t in seq.int(p + 1L, total + p)) {
    val <- noise_sd * rnorm(d_aug)
    for (l in seq_len(p)) val <- val + as.numeric(mats[[l]] %*% X[t - l, ])
    X[t, ] <- val
  }
  out <- as.data.frame(X[seq.int(p + burnin + 1L, total + p), , drop = FALSE])
  colnames(out) <- V_aug
  data <- out[, V, drop = FALSE]
  if (return_model) {
    return(list(data = data, A = companion(mats), V_aug = V_aug,
                lag_matrices = mats, noise_dim = d_aug))
  }
  data
}

# Stationary VAR(1) on the latent-augmented graph with a prescribed spectral
# radius (the large-radius panels). Every edge of the augmented graph (each
# node's own lag, observed -> observed and latent -> observed) gets a random
# coefficient, magnitude uniform on [coef_low, coef_high], drawn after
# set.seed(coef_seed); own-lag coefficients are positive, all others have a
# random sign (so the radius comes from a real positive or a complex root,
# not from an alternating one); the matrix is then scaled to spectral
# radius `radius` (< 1), latent processes included. The initial state is drawn
# from the exact stationary distribution (Sigma = A Sigma A' + noise_sd^2 I),
# so the series is stationary from the first observation; `burnin` further
# steps are discarded. Data draws use the current RNG state (the caller sets
# the data seed) and leave the coefficients unchanged, so a graph has the same
# coefficient pattern at every radius and n.
#
# With lags = p > 1 (VAR(p) large-radius panels) each observed row of the
# coefficient matrix is divided by p and used at every lag 1..p (as in
# dgp_weighted()), latent processes stay AR(1), and a common factor on all lag
# matrices is found by bisection so that the companion matrix has spectral
# radius `radius`. The initial p states are drawn from the exact stationary
# distribution of the companion form. lags = 1 is the VAR(1) code path above,
# unchanged.
dgp_radius <- function(G, n, radius, coef_seed, coef_low = .2, coef_high = .8,
                       noise_sd = 1, burnin = 200L, return_model = FALSE,
                       lags = 1L) {
  if (length(radius) != 1L || !is.finite(radius) || radius <= 0 || radius >= 1 ||
      !is.finite(coef_low) || !is.finite(coef_high) || coef_low <= 0 ||
      coef_high < coef_low) {
    stop("Invalid radius or coefficient range")
  }
  V <- rownames(G$M1)
  G_aug <- createD0(G)
  V_aug <- rownames(G_aug$M1)
  d <- length(V)
  d_aug <- length(V_aug)

  # Support: A[i, j] != 0 for j -> i in the augmented graph and on the diagonal.
  S <- t(G_aug$M1) != 0
  diag(S) <- TRUE
  idx <- which(S)
  data_state <- .Random.seed
  set.seed(coef_seed)
  magnitude <- stats::runif(length(idx), coef_low, coef_high)
  sign <- ifelse(stats::runif(length(idx)) < .5, -1, 1)
  assign(".Random.seed", data_state, envir = globalenv())
  B <- matrix(0, d_aug, d_aug)
  B[idx] <- magnitude * sign
  diag(B) <- abs(diag(B))
  rho_B <- max(Mod(eigen(B, only.values = TRUE)$values))
  if (!is.finite(rho_B) || rho_B <= 0) stop("Coefficient matrix has spectral radius 0")
  if (length(lags) != 1L || !lags %in% 1:4) stop("lags must be one order in 1:4")
  if (lags > 1L) {
    return(dgp_radius_varp(B, V, V_aug, n, radius, as.integer(lags), noise_sd,
                           burnin, return_model))
  }
  A <- radius * B / rho_B

  # Exact stationary covariance: vec(Sigma) = (I - A %x% A)^{-1} vec(Q).
  Q <- diag(noise_sd^2, d_aug)
  Sigma <- matrix(solve(diag(d_aug^2) - kronecker(A, A), as.vector(Q)), d_aug)
  Sigma <- (Sigma + t(Sigma)) / 2
  x <- as.numeric(t(chol(Sigma)) %*% stats::rnorm(d_aug))

  total <- n + burnin
  X <- matrix(0, total, d_aug)
  for (t in seq_len(total)) {
    x <- as.numeric(A %*% x) + noise_sd * stats::rnorm(d_aug)
    X[t, ] <- x
  }
  out <- as.data.frame(X[seq.int(burnin + 1L, total), , drop = FALSE])
  colnames(out) <- V_aug
  data <- out[, V, drop = FALSE]
  if (return_model) {
    return(list(data = data, A = A, V_aug = V_aug, B = B, Sigma = Sigma))
  }
  data
}

# VAR(p) branch of dgp_radius(): B holds the drawn coefficients (effect of j
# on i in B[i, j]); see dgp_radius().
dgp_radius_varp <- function(B, V, V_aug, n, radius, p, noise_sd, burnin,
                            return_model) {
  d <- length(V)
  d_aug <- length(V_aug)
  is_lat <- seq_len(d_aug) > d
  base <- lapply(seq_len(p), function(l) {
    M <- matrix(0, d_aug, d_aug)
    M[!is_lat, ] <- B[!is_lat, ] / p
    if (l == 1L) M[is_lat, ] <- B[is_lat, ]
    M
  })
  k <- d_aug * p
  companion <- function(mats) {
    C <- matrix(0, k, k)
    for (l in seq_len(p)) C[seq_len(d_aug), (l - 1L) * d_aug + seq_len(d_aug)] <- mats[[l]]
    C[d_aug + seq_len(k - d_aug), seq_len(k - d_aug)] <- diag(k - d_aug)
    C
  }
  rho <- function(scale) {
    max(Mod(eigen(companion(lapply(base, `*`, scale)), only.values = TRUE)$values))
  }
  # Bisection for the factor giving the radius (rho(0) = 0; double the upper
  # end until it exceeds the radius).
  hi <- 1
  while (rho(hi) < radius) {
    hi <- 2 * hi
    if (hi > 1e6) stop("Cannot reach the spectral radius")
  }
  lo <- 0
  for (i in seq_len(200L)) {
    mid <- (lo + hi) / 2
    if (rho(mid) < radius) lo <- mid else hi <- mid
    if (hi - lo < 1e-15 * hi) break
  }
  mats <- lapply(base, `*`, hi)
  A <- companion(mats)
  if (abs(max(Mod(eigen(A, only.values = TRUE)$values)) - radius) > 1e-9) {
    stop("Spectral radius not reached")
  }

  # Exact stationary covariance of the companion state; innovations enter the
  # first d_aug coordinates only.
  Q <- diag(c(rep(noise_sd^2, d_aug), rep(0, k - d_aug)), k)
  Sigma <- matrix(solve(diag(k^2) - kronecker(A, A), as.vector(Q)), k)
  Sigma <- (Sigma + t(Sigma)) / 2
  z <- as.numeric(t(chol(Sigma)) %*% stats::rnorm(k))

  # Rows 1..p hold the initial states (row p is the latest).
  total <- n + burnin
  X <- matrix(0, total + p, d_aug)
  for (l in seq_len(p)) X[p + 1L - l, ] <- z[(l - 1L) * d_aug + seq_len(d_aug)]
  for (t in seq.int(p + 1L, total + p)) {
    val <- noise_sd * stats::rnorm(d_aug)
    for (l in seq_len(p)) val <- val + as.numeric(mats[[l]] %*% X[t - l, ])
    X[t, ] <- val
  }
  out <- as.data.frame(X[seq.int(p + burnin + 1L, total + p), , drop = FALSE])
  colnames(out) <- V_aug
  data <- out[, V, drop = FALSE]
  if (return_model) {
    return(list(data = data, A = A, V_aug = V_aug, B = B, Sigma = Sigma,
                lag_matrices = mats, noise_dim = d_aug))
  }
  data
}
