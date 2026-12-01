#' Specifying lags in formulas
#'
#' @param x Numeric vector or time series
#' @param k Number of lags
#'
#' @importFrom data.table shift
#' @export
lags <- function(x, k = 1) {
  ret <- data.table::shift(x, k, fill = NA)
  if (is.list(ret)) {
    ret <- do.call("cbind", ret)
  }
  ret
}

#' Specifying differences in formulas
#'
#' @param x Numeric vector or time series
#' @param k Order of difference
#'
#' @export
d <- function(x, k = 1) {
  ret <- data.table::shift(x, k, fill = NA)
  if (is.list(ret)) {
    do.call("cbind", lapply(ret, \(i) x - i))
  } else {
    x - ret
  }
}

# Character to formula ----------------------------------------------------

.to_lags <- Vectorize(Vectorize(function(x, l) {
  paste0(paste0("lags(", x, ",", l, ")"), collapse = "+")
}, "x"), "l")

#' @importFrom stats reformulate
.to_formula <- function(Y, X, Z, lX = 1, lZ = 1, take_diff = c("response", "all", "none")) {
  take_diff <- match.arg(take_diff)
  if (take_diff == "response") {
    Y <- paste0("d(", Y, ")")
  } else if (take_diff == "all") {
    Y <- paste0("d(", Y, ")")
    X <- paste0("d(", X, ")")
    Z <- paste0("d(", Z, ")")
  }
  tX <- .to_lags(X, lX)
  tZ <- .to_lags(Z, lZ)
  reformulate(paste0(.add(tX), "|", .add(tZ)), Y)
}

.add <- function(x) paste0(x, collapse = "+")


.rm_int <- function(x) {
  if (all(x[, 1] == 1)) {
    return(x[, -1L, drop = FALSE])
  }
  x
}

### Helper for handling args
darg <- function(x, d) {
  if (is.na(x)) {
    return(d)
  } else {
    x
  }
}

.multigrep <- function(patterns, x, ...) {
  unlist(lapply(patterns, \(p) {
    grep(p, x, ...)
  }))
}
