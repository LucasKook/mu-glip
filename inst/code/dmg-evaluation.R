### Shared evaluation metrics for summary DMGs: structural Hamming distance
### (SHD), separation disagreement (SEP) and test/oracle disagreement.
### Usage: source("inst/code/dmg-evaluation.R") after devtools::load_all().
### No fitting, optimization or protocol defaults. SHD compares the graph
### representatives supplied by the caller; it does not maximalize them.

# ---- Graph validation --------------------------------------------------------

# Validate a named binary DMG and return its M1/M2 matrices ordered by V.
dmg_metric_graph <- function(G, V = colnames(G$M1)) {
  if (!is.list(G) || !all(c("M1", "M2") %in% names(G)) ||
      length(V) < 2L || anyNA(V) || anyDuplicated(V) || any(!nzchar(V))) {
    stop("Invalid named DMG")
  }
  out <- lapply(G[c("M1", "M2")], function(M) {
    if (!is.matrix(M) || !is.numeric(M) || anyNA(M) || any(!M %in% 0:1) ||
        nrow(M) != length(V) || ncol(M) != length(V) ||
        anyDuplicated(rownames(M)) || anyDuplicated(colnames(M)) ||
        !setequal(rownames(M), V) || !setequal(colnames(M), V)) {
      stop("Invalid named binary adjacency")
    }
    M[V, V, drop = FALSE]
  })
  if (!isTRUE(all.equal(out$M2, t(out$M2)))) {
    stop("Bidirected adjacency must be symmetric")
  }
  out
}

# ---- Structural Hamming distance ---------------------------------------------

# SHD between G and reference: off-diagonal M1 differences (directed edges)
# plus upper-triangle M2 differences (bidirected edges). A reversed directed
# edge therefore counts twice. Also returns the number of possible positions.
dmg_shd_components <- function(G, reference) {
  H <- dmg_metric_graph(reference)
  G <- dmg_metric_graph(G, colnames(H$M1))
  directed_diff <- abs(G$M1 - H$M1)
  diag(directed_diff) <- 0
  bidirected_diff <- abs(G$M2 - H$M2)
  directed <- sum(directed_diff)
  bidirected <- sum(bidirected_diff[upper.tri(bidirected_diff)])
  d <- nrow(directed_diff)
  list(
    directed = directed,
    bidirected = bidirected,
    total = directed + bidirected,
    n_possible = d * (d - 1L) + choose(d, 2L)
  )
}

# ---- Query-bank alignment ----------------------------------------------------

# Validate a query table and return one canonical key per ordered query
# (from, to, sorted conditioning set). Duplicates are rejected.
dmg_metric_keys <- function(tests) {
  cols <- c("from", "to", "given", "p.value")
  if (!is.data.frame(tests) || !all(cols %in% names(tests)) ||
      !nrow(tests) || anyNA(tests[cols]) ||
      !is.numeric(tests$p.value) || any(!is.finite(tests$p.value)) ||
      any(tests$p.value < 0 | tests$p.value > 1)) {
    stop("Invalid query table or p-values")
  }
  from <- as.character(tests$from)
  to <- as.character(tests$to)
  given <- as.character(tests$given)
  if (any(grepl("(^,|,$|,,)", given))) stop("Invalid conditioning set")
  if (any(!nzchar(from) | !nzchar(to) | from == to) ||
      any(grepl("[\t\r\n,]", c(from, to))) || any(grepl("[\t\r\n]", given))) {
    stop("Invalid query endpoints")
  }
  sets <- strsplit(given, ",", fixed = TRUE)
  for (i in seq_along(sets)) {
    if (any(!nzchar(sets[[i]])) || anyDuplicated(sets[[i]]) ||
        any(sets[[i]] %in% c(from[i], to[i]))) {
      stop("Invalid conditioning set")
    }
  }
  sorted_sets <- vapply(sets, function(z) paste(sort(z), collapse = ","), "")
  key <- paste(from, to, sorted_sets, sep = "\t")
  if (anyDuplicated(key)) stop("Duplicate queries")
  key
}

# Return the p-values of `tests` in the query order of `reference`. Both
# tables must cover exactly the same query bank; nothing is silently dropped.
dmg_align_metric_table <- function(tests, reference) {
  test_keys <- dmg_metric_keys(tests)
  reference_keys <- dmg_metric_keys(reference)
  if (length(test_keys) != length(reference_keys) ||
      !setequal(test_keys, reference_keys)) {
    stop("Query banks differ")
  }
  tests$p.value[match(reference_keys, test_keys)]
}

# ---- Separation and test disagreement ----------------------------------------

# SEP: number and fraction of queries whose binary mu-separation decision
# differs between two graph separation tables.
dmg_separation_distance <- function(tests, reference) {
  p <- dmg_align_metric_table(tests, reference)
  if (any(!p %in% 0:1) || any(!reference$p.value %in% 0:1)) {
    stop("Graph separation tables must be binary")
  }
  n <- length(p)
  count <- sum(p != reference$p.value)
  list(count = count, n_possible = n, fraction = count / n)
}

# Fraction of statistical decisions (p > alpha means separated) that disagree
# with the binary oracle separation table. Mixes false positives and negatives.
dmg_test_disagreement <- function(tests, oracle, alpha) {
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("Invalid alpha")
  }
  p <- dmg_align_metric_table(tests, oracle)
  if (any(!oracle$p.value %in% 0:1)) {
    stop("Oracle separation table must be binary")
  }
  list(sep = mean((p > alpha) != oracle$p.value), n_tests = length(p))
}
