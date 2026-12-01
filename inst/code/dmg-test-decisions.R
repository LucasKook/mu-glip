### Shared complete-bank test decisions for paired PC/GLIP experiments.
### Usage: source("inst/code/dmg-evaluation.R") first, then this file.
### alpha and the across-query adjustment are explicit; there are no
### scientific defaults. The default bank uses full conditioning (d - 2);
### restricted banks require an explicit max_size. No test estimation or
### graph fitting happens here; raw p-values are preserved.

# Validate a raw query table against the variable bank and conditioning limit,
# canonicalize it, and attach adjusted p-values and rejection decisions.
# The decision settings are recorded in attr(, "decision_config").
dmg_test_decisions <- function(tests, V, alpha, adjustment,
                               max_size = length(V) - 2L) {
  dmg_metric_keys(tests)
  if (length(V) < 2L || anyNA(V) || anyDuplicated(V) || any(!nzchar(V)) ||
      any(grepl("[\t\r\n,]", V))) {
    stop("Invalid variable names")
  }
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("Invalid alpha")
  }
  if (length(adjustment) != 1L || is.na(adjustment) ||
      !adjustment %in% c("none", "holm")) {
    stop("Select explicit adjustment: none or holm")
  }
  if (any(!tests$from %in% V) || any(!tests$to %in% V)) {
    stop("Endpoints outside variable bank")
  }
  sets <- strsplit(as.character(tests$given), ",", fixed = TRUE)
  if (any(!unlist(sets) %in% V)) stop("Conditioning variable outside bank")

  # Unique keys, valid endpoints/subsets and this cardinality together prove
  # complete coverage of the ordered query bank.
  d <- length(V)
  if (length(max_size) != 1L || !is.numeric(max_size) ||
      !is.finite(max_size) || max_size < 0 || max_size > d - 2L ||
      max_size != as.integer(max_size)) {
    stop("Invalid explicit conditioning limit")
  }
  if (any(lengths(sets) > max_size)) stop("Query exceeds conditioning limit")
  expected_n <- d * (d - 1L) * sum(choose(d - 2L, 0:max_size))
  if (nrow(tests) != expected_n) {
    stop(if (max_size == d - 2L) {
      "Expected full ordered query bank"
    } else {
      "Expected complete restricted ordered query bank"
    })
  }
  if ("raw_p_value" %in% names(tests) ||
      "reject_noncausality" %in% names(tests)) {
    stop("Decisions already attached; supply the raw evidence table")
  }

  result <- tests
  result$given <- vapply(sets, function(z) {
    paste(V[V %in% z], collapse = ",")
  }, "")
  sizes <- lengths(sets)
  if ("size" %in% names(tests) &&
      (anyNA(tests$size) || any(tests$size != sizes))) {
    stop("Conditioning size metadata differs")
  }
  result$size <- sizes

  # Stable canonical ordering keeps all numerical tie behaviour reproducible.
  order_idx <- order(dmg_metric_keys(result))
  result <- result[order_idx, , drop = FALSE]
  rownames(result) <- NULL
  result$raw_p_value <- result$p.value
  result$p.value <- stats::p.adjust(result$raw_p_value, method = adjustment)
  result$reject_noncausality <- result$p.value <= alpha
  attr(result, "decision_config") <- list(
    alpha = alpha,
    adjustment = adjustment,
    family = "All ordered queries within this single supplied window/case",
    n_queries = nrow(result),
    variables = V,
    max_size = as.integer(max_size),
    learning_scope = if (max_size == d - 2L) "full" else "weak"
  )
  result
}
