### p-value quality of the F-tests (GLIP/mu-FCI) and of LPCMCI's partial-correlation
### test (tigramite ParCorr, analytic) under increasing persistence: VAR(1),
### fully observed, d = 3, 4, n = 400/1600/6400, graphs 1-50 of the E2 design,
### for the original fixed-coefficient DGP (coefficients 0.2, observed
### subsystem scaled to spectral radius <= 0.9) and the large-radius DGP
### (random coefficients) at spectral radius 0.9, 0.95 and 0.99. Data and tests
### only, no learning.
###   F-tests: all queries |Z| <= d - 2, lags 1-10 of source, target and Z.
###   Partial-correlation tests: X(t - tau) _||_ Y(t) | S for tau = 1..10, every
###     target Y and every set S of at most two other lagged variables (lags
###     1-10, as LPCMCI with tau_min = 1, tau_max = 10). Exactly tigramite's
###     ParCorr(significance = "analytic") as called by LPCMCI: standardized OLS
###     residuals, Pearson correlation, Student t with T - 2 - |S| degrees of
###     freedom, T = n - 2 tau_max (tigramite's default cut_off "2xtau_max");
###     checked against tigramite to 1e-13.
### Calibration is measured on exact nulls only (population effect zero:
### partial R^2 of the lag block < 1e-10 for an F-test, |partial correlation|
### < 1e-10 for a ParCorr test, from the stationary covariance), so the
### finite-history approximation of the oracle does not count as test error.
### Writes rates per data set, calibration curves (share of null p-values below
### thresholds q) and summaries.
###   Rscript inst/code/appendix/pvalue-quality.R <out_dir> [cores]
### (Appendix B.3 of the paper; figure via paper-figures.R pq <out_dir>/summary.csv)
suppressMessages(devtools::load_all(quiet = TRUE))
for (f in c("dmg-dgp.R", "dmg-evaluation.R", "dmg-test-decisions.R",
            "dmg-case-preparation.R")) source(file.path("inst/code", f))
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
if (is.na(out)) stop("Usage: Rscript inst/code/appendix/pvalue-quality.R <out_dir> [cores]")
cores <- if (length(args) > 1L) as.integer(args[2]) else max(1L, parallel::detectCores() - 1L)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
alphas <- c(.01, .001)
tau_max <- 10L
null_tol <- 1e-10
qgrid <- 10^seq(-4, 0, by = .1)

# Population covariance of (X_t, X_{t-1}, ..., X_{t-L}) for X_t = A X_{t-1} + e.
var1_stacked_cov <- function(A, sigma, L) {
  d <- nrow(A)
  G0 <- matrix(solve(diag(d * d) - kronecker(A, A), as.vector(sigma^2 * diag(d))), d, d)
  S <- matrix(0, d * (L + 1), d * (L + 1))
  Ah <- diag(d)
  blocks <- vector("list", L + 1)
  for (h in 0:L) { blocks[[h + 1]] <- Ah %*% G0; Ah <- A %*% Ah }
  for (a in 0:L) for (b in a:L) {
    # cov(X_{t-a}, X_{t-b}) = A^(b-a) G0
    C <- blocks[[b - a + 1]]
    S[a * d + 1:d, b * d + 1:d] <- C
    S[b * d + 1:d, a * d + 1:d] <- t(C)
  }
  S
}

# All partial correlations rho(s, j | S) for targets j, lagged sources s and
# sets S of at most two other lagged variables, from a correlation matrix R
# whose first d columns are the targets and the rest the lagged variables.
partial_corrs <- function(R, d) {
  m <- ncol(R)
  lag_idx <- (d + 1):m
  rows <- list()
  # order 0 and 1
  for (j in 1:d) {
    r0 <- R[lag_idx, j]
    rows[[length(rows) + 1]] <- data.frame(target = j, source = lag_idx, a = NA, b = NA,
                                           size = 0L, r = r0)
  }
  for (a in lag_idx) {
    den <- sqrt(pmax(1 - R[, a]^2, 0))
    P <- (R - outer(R[, a], R[, a])) / outer(den, den)  # first-order partials given a
    src <- setdiff(lag_idx, a)
    for (j in 1:d) {
      rows[[length(rows) + 1]] <- data.frame(target = j, source = src, a = a, b = NA,
                                             size = 1L, r = P[src, j])
    }
    for (b in lag_idx[lag_idx > a]) {
      src2 <- setdiff(lag_idx, c(a, b))
      den_s <- sqrt(pmax(1 - P[src2, b]^2, 0))
      for (j in 1:d) {
        r2 <- (P[src2, j] - P[src2, b] * P[j, b]) / (den_s * sqrt(max(1 - P[j, b]^2, 0)))
        rows[[length(rows) + 1]] <- data.frame(target = j, source = src2, a = a, b = b,
                                               size = 2L, r = r2)
      }
    }
  }
  do.call(rbind, rows)
}

# Population partial R^2 of the lags of `from` in the F-test regression of
# `to` (lag 0) on lags 1..L of `to`, `given` and `from`; S is the stacked
# covariance of (X_t, ..., X_{t-L}) with variables V.
f_partial_r2 <- function(S, V, from, to, given, L) {
  d <- length(V)
  idx <- function(v, lags) as.vector(outer(match(v, V), lags * d, "+"))
  y <- match(to, V)
  resvar <- function(W) {
    S[y, y] - S[y, W, drop = FALSE] %*% solve(S[W, W], S[W, y, drop = FALSE])
  }
  base <- idx(c(to, given), 1:L)
  full <- c(base, idx(from, 1:L))
  r0 <- resvar(base)
  max(0, (r0 - resvar(full)) / r0)
}


settings <- data.frame(setting = c("fixed", "r0.9", "r0.95", "r0.99"),
                       radius = c(NA, .9, .95, .99))
grid <- expand.grid(graph_id = 1:50, d = 3:4, n = c(400L, 1600L, 6400L),
                    setting = settings$setting, KEEP.OUT.ATTRS = FALSE,
                    stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  radius <- settings$radius[settings$setting == g$setting]
  config <- list(d = g$d, n = g$n, graph_seed = 10000L + 1000L * g$graph_id + 1L,
    data_seed = 600000L + g$graph_id, M1prob = .3, M2prob = 0)
  config <- c(config, if (is.na(radius)) {
    list(ar_own = .2, ar_coef = .2, ar_conf = .2, ar_lat = .9, noise_sd = .3)
  } else {
    list(dgp_radius = radius, coef_seed = 700000L + g$graph_id, coef_low = .2,
         coef_high = .8, noise_sd = 1)
  }, list(burnin = 200L, test_lags = 1:10, alpha = .01, take_diff = "none",
          p_adjust_method = "none", max_size = g$d - 2L))
  case <- dmg_prepare_case(config)
  stopifnot(nrow(case$A) == g$d)  # fully observed: no latent processes
  Sig <- var1_stacked_cov(case$A, config$noise_sd, tau_max)
  V <- colnames(case$data)
  # F-tests: exact nulls by population partial R^2.
  f_r2 <- vapply(seq_len(nrow(case$tests)), function(k) {
    tk <- case$tests[k, ]
    given <- if (nzchar(tk$given)) strsplit(tk$given, ",")[[1]] else character(0)
    f_partial_r2(Sig, V, tk$from, tk$to, given, tau_max)
  }, 0)
  key <- function(x) paste(x$from, x$to, x$given)
  sep <- case$oracle$p.value[match(key(case$tests), key(case$oracle))] == 1
  # F-tests whose conditioning set holds all other processes (|Z| = d - 2)
  # have the true innovation as regression error; the others omit a process.
  f_rows <- data.frame(family = "F", null = f_r2 < null_tol, p = case$tests$p.value,
                       pop_r = sqrt(f_r2),
                       zset = ifelse(case$tests$size == g$d - 2L, "complete", "incomplete"))
  # ParCorr tests on LPCMCI's sample: rows t = 2 tau_max + 1, ..., n.
  X <- as.matrix(case$data)
  rows_t <- (2L * tau_max + 1L):g$n
  M <- X[rows_t, , drop = FALSE]
  for (tau in 1:tau_max) M <- cbind(M, X[rows_t - tau, , drop = FALSE])
  Tn <- length(rows_t)
  ts <- partial_corrs(cor(M), g$d)
  tp <- partial_corrs(cov2cor(Sig), g$d)
  stopifnot(nrow(ts) == nrow(tp), all(ts$source == tp$source), all(ts$size == tp$size))
  df <- Tn - 2 - ts$size
  tstat <- ts$r * sqrt(df / pmax(1 - ts$r^2, 1e-300))
  t_rows <- data.frame(family = "ParCorr", null = abs(tp$r) < null_tol,
                       p = 2 * pt(-abs(tstat), df), pop_r = abs(tp$r), zset = "all")
  base <- data.frame(graph_id = g$graph_id, d = g$d, n = g$n, setting = g$setting)
  rate1 <- function(x, zset) do.call(rbind, lapply(alphas, function(al) cbind(base, data.frame(
    family = x$family[1], zset = zset, alpha = al, tests = nrow(x), nulls = sum(x$null),
    type1 = if (any(x$null)) mean(x$p[x$null] <= al) else NA_real_,
    type2 = if (any(!x$null)) mean(x$p[!x$null] > al) else NA_real_))))
  # All tests of a family, and the F-tests split by the conditioning set.
  rate <- function(x) {
    out <- rate1(x, "all")
    if (x$family[1] == "F") for (z in c("complete", "incomplete")) {
      if (any(x$zset == z)) out <- rbind(out, rate1(x[x$zset == z, ], z))
    }
    out
  }
  calib <- function(x) if (any(x$null)) cbind(base, family = x$family[1], q = qgrid,
    share = vapply(qgrid, function(q) mean(x$p[x$null] <= q), 0), nulls = sum(x$null))
  list(rates = rbind(rate(f_rows), rate(t_rows)),
       calib = rbind(calib(f_rows), calib(t_rows)),
       oracle_nonexact = sum(sep & f_r2 >= null_tol), oracle_sep = sum(sep),
       rho = case$full_system_rho)
}, mc.cores = cores)
bad <- vapply(res, inherits, TRUE, "try-error")
if (any(bad)) { print(res[bad][[1]]); stop("failed cases: ", sum(bad)) }
rates <- do.call(rbind, lapply(res, `[[`, "rates"))
calib <- do.call(rbind, lapply(res, `[[`, "calib"))
write.csv(rates, file.path(out, "rates-per-dataset.csv"), row.names = FALSE)
write.csv(calib, file.path(out, "calibration-per-dataset.csv"), row.names = FALSE)
nonexact <- cbind(grid, oracle_sep = vapply(res, `[[`, 0, "oracle_sep"),
                  oracle_nonexact = vapply(res, `[[`, 0, "oracle_nonexact"),
                  rho = vapply(res, `[[`, 0, "rho"))
write.csv(nonexact, file.path(out, "oracle-nulls.csv"), row.names = FALSE)

# Means over data sets (type I among exact nulls; type II among dependences),
# with standard errors over the 50 graphs.
keys <- c("family", "zset", "setting", "d", "n", "alpha")
summ <- aggregate(cbind(tests, nulls, type1, type2) ~ family + zset + setting + d + n + alpha,
                  rates, function(v) mean(v, na.rm = TRUE), na.action = na.pass)
se <- aggregate(cbind(type1_se = type1, type2_se = type2) ~ family + zset + setting + d + n + alpha,
                rates, function(v) sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v))),
                na.action = na.pass)
summ <- merge(summ, se, by = keys)
summ <- summ[order(-summ$alpha, summ$family, summ$zset, summ$d, summ$n, summ$setting), ]
write.csv(summ, file.path(out, "summary.csv"), row.names = FALSE)
cal <- aggregate(share ~ family + setting + d + n + q, calib, mean)
write.csv(cal, file.path(out, "calibration.csv"), row.names = FALSE)
print(summ[summ$alpha == .01, c(keys, "type1", "type1_se", "type2")], digits = 3, row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "session-info.txt"))
