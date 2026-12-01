### Population varsortability and R2-sortability of the E2 data-generating
### processes (spectral radius 0.95, VAR(1)-VAR(4), fully observed and
### bidirected 0.1, d = 3..5, 50 graphs; same seeds as the panels). Uses the
### exact stationary covariance of each process (no sampling, n-independent).
### Pairs: (i, j) with i an ancestor of j in the observed directed graph and j
### not an ancestor of i (pairs in a feedback loop have no causal order and are
### excluded). varsortability = share of pairs with var(i) < var(j) (ties 1/2);
### R2-sortability = the same with the R2 of regressing each observed process on
### all other observed processes at the same time point. 0.5 = no sortability.
### Usage (repository root): Rscript inst/code/appendix/sortability.R <out_dir>

suppressMessages(devtools::load_all(quiet = TRUE))
source("inst/code/dmg-dgp.R")
out <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(out)) stop("Usage: Rscript inst/code/appendix/sortability.R <out_dir>")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Ancestor relation (i ancestor of j) of a directed graph, self-loops ignored.
ancestors <- function(M1) {
  A <- (M1 != 0) * 1
  diag(A) <- 0
  R <- A
  repeat {
    R2 <- ((R + R %*% A) > 0) * 1
    if (all(R2 == R)) break
    R <- R2
  }
  R == 1
}

share_sorted <- function(x, pairs) {
  if (!nrow(pairs)) return(NA_real_)
  a <- x[pairs[, 1]]; b <- x[pairs[, 2]]
  mean((a < b) + .5 * (a == b))
}

rows <- list()
for (d in 3:5) for (bid in c(0, .1)) for (g in 1:50) {
  V <- paste0("X", seq_len(d))
  set.seed(10000L + 1000L * g + 1L)
  G <- random_dmg(d, .3, bid, diag = TRUE, V = V)
  anc <- ancestors(G$M1)
  ordered <- anc & !t(anc) # i -> ... -> j and no path back
  pairs <- which(ordered, arr.ind = TRUE)
  n_anc <- sum(anc) # all ancestor pairs, including those in feedback loops
  for (p in 1:4) {
    set.seed(600000L + g)
    m <- dgp_radius(G, n = 10, radius = .95, coef_seed = 700000L + g,
                    coef_low = .2, coef_high = .8, noise_sd = 1, burnin = 0L,
                    return_model = TRUE, lags = p)
    S <- m$Sigma[seq_len(d), seq_len(d)] # observed processes at time t
    v <- diag(S)
    r2 <- 1 - 1 / (diag(S) * diag(solve(S)))
    rows[[length(rows) + 1L]] <- data.frame(
      d = d, bid = bid, graph = g, p = p, ordered_pairs = nrow(pairs),
      feedback_pairs = n_anc - nrow(pairs),
      varsortability = share_sorted(v, pairs),
      r2sortability = share_sorted(r2, pairs))
  }
}
x <- do.call(rbind, rows)
write.csv(x, file.path(out, "per-graph.csv"), row.names = FALSE)

# Pooled over pairs (each pair counts once) and mean over graphs with pairs.
pooled <- function(z, col) sum(z[[col]] * z$ordered_pairs, na.rm = TRUE) /
  sum(z$ordered_pairs[!is.na(z[[col]])])
summ <- do.call(rbind, lapply(split(x, list(x$d, x$bid, x$p)), function(z) {
  ok <- !is.na(z$varsortability)
  data.frame(d = z$d[1], bid = z$bid[1], p = z$p[1], graphs = nrow(z),
             graphs_with_pairs = sum(ok), pairs = sum(z$ordered_pairs),
             feedback_pairs = sum(z$feedback_pairs),
             var_pooled = pooled(z, "varsortability"),
             var_mean = mean(z$varsortability[ok]),
             var_se = sd(z$varsortability[ok]) / sqrt(sum(ok)),
             r2_pooled = pooled(z, "r2sortability"),
             r2_mean = mean(z$r2sortability[ok]),
             r2_se = sd(z$r2sortability[ok]) / sqrt(sum(ok)))
}))
summ <- summ[order(summ$bid, summ$p, summ$d), ]
write.csv(summ, file.path(out, "summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
print(transform(summ, var_pooled = round(var_pooled, 3), var_mean = round(var_mean, 3),
                var_se = round(var_se, 3), r2_pooled = round(r2_pooled, 3),
                r2_mean = round(r2_mean, 3), r2_se = round(r2_se, 3)), row.names = FALSE)
