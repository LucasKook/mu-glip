#' Apply gnc_test on a rolling window
#'
#' @param ... Arguments passed to \code{\link{gnc_test}}.
#' @param data Time series, data frame or list containing the data.
#' @param min_size Minimum size of the rolling window.
#' @param increment Size of the increment in the rolling window.
#' @param type Type of rolling window, which can be \code{"rolling"}
#'    for a true rolling window (the default), \code{"disjoint"} for disjoint
#'    windows of size (at least) min_size (ignoring the \code{increment}
#'    argument), or \code{"cumulative"} which each window contains the indices
#'    of previous windows.
#'
#' @return A list of p-values (numeric vector) and the tests (objects of class
#'    "\code{htest}").
#'
rolling <- function(
    ..., data, min_size = 300, increment = 150, type = c("rolling", "disjoint", "cumulative")) {
  args <- list(...)
  n <- NROW(data)
  folds <- .generate_idx(n, min_size, increment, type)
  res <- lapply(seq_along(folds), \(tf) {
    idx <- folds[[tf]]
    train <- data[idx, , drop = FALSE]
    if (stats::is.ts(data)) {
      train <- stats::ts(train)
    }
    do.call("gnc_test", c(list(data = train), args))
  })
  pvs <- unlist(lapply(res, `[[`, "p.value"))
  list(p.values = pvs, tests = res)
}

# Examples:
# (folds <- .generate_idx(20, 5, 2, type = "rolling"))
# (folds <- .generate_idx(20, 5, 2, type = "disjoint"))
# (folds <- .generate_idx(20, 5, 2, type = "cumulative"))
.generate_idx <- function(
    n, min_size = 300, increment = 150, type = c("rolling", "disjoint", "cumulative")) {
  type <- match.arg(type)
  remaining <- n - min_size

  create_folds <- function(indices) {
    if (n - max(indices) < min_size) {
      return(min(indices):n)
    }
    indices
  }

  if (type == "rolling") {
    fold_count <- ceiling(remaining / increment)
    if (fold_count <= 1) {
      return(list(1:n))
    }
    folds <- lapply(1:fold_count, function(x) {
      idx <- unique(pmin((x - 1) * increment + 1:min_size, n))
      create_folds(idx)
    })
  } else {
    fold_count <- ceiling(n / min_size)
    if (fold_count <= 1) {
      return(list(1:n))
    }
    fold_assignments <- rep(1:fold_count, each = min_size)[1:n]

    folds <- lapply(1:fold_count, function(x) {
      idx <- which(fold_assignments == x)
      if (type == "cumulative") {
        idx <- which(fold_assignments <= x)
      }
      create_folds(idx)
    })
  }

  # Filter out small folds
  folds <- folds[sapply(folds, length) >= min_size]

  # Remove duplicate last fold if it fully overlaps with the previous one
  if (length(folds) >= 2 && identical(setdiff(
    folds[[length(folds)]],
    folds[[length(folds) - 1]]
  ), integer(0))) {
    folds <- folds[-length(folds)]
  }

  # Ensure the last fold covers until 'n'
  if (length(unique(unlist(folds))) < n) {
    folds[[length(folds)]] <- min(folds[[length(folds)]]):n
  }

  folds
}

.list_tests <- function(vars, max_size, naive = FALSE, ...) {
  pairs <- utils::combn(vars, 2)
  pairs <- cbind(pairs, pairs[2:1, ])
  if (naive) {
    sets <- apply(pairs, 2, \(pair) {
      out <- utils::combn(setdiff(vars, pair), length(vars) - 2)
      apply(out, 2, \(x) {
        list(X = pair[1], Y = pair[2], Z = x)
      })
    }, simplify = FALSE) |> unlist(recursive = FALSE)
  } else {
    sets <- apply(pairs, 2, \(pair) {
      lapply(0:max_size, \(x) {
        out <- utils::combn(setdiff(vars, pair), x)
        apply(out, 2, \(x) {
          list(X = pair[1], Y = pair[2], Z = x)
        })
      })
    }, simplify = FALSE) |>
      unlist(recursive = FALSE) |>
      unlist(recursive = FALSE)
  }
  fml <- lapply(sets, \(set) {
    .to_formula(set[["Y"]], set[["X"]], c(set[["Y"]], set[["Z"]]), ...)
  })
  list(sets = sets, formulas = fml)
}
