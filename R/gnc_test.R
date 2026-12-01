#' Tests of Granger non-causality
#' @param formula Formula of the form \code{Y ~ X | Z} for testing the null
#'     hypothesis X is Granger non-causal for Y given Z. The formula can
#'     contain lags specified via \code{\link{lags}()}.
#' @param data Data.frame containing the variables in \code{formula} which
#'     can be of class '\code{ts}'.
#' @param test Character string specifying the covariance measure test,
#'     default is \code{"arima"} (F-test of the lag coefficients in a
#'     linear regression).
#' @param ... Additional arguments passed to \code{test}.
#'
#' @examples
#' d <- cbind(X = ts(rnorm(1e2), start = 0), Y = ts(rnorm(1e2), start = 2))
#' gnc_test(d(Y) ~ lags(X, 1:2) | lags(Y, 1), data = d)
#'
#' @return Object of class '\code{comet}', see \code{\link[comets]{comet}}
#' for details.
#'
#' @importFrom comets gcm pcm wgcm
#' @importFrom stats model.frame model.response
#'
#' @export
gnc_test <- function(formula, data, test = "arima", ...) {
  call <- match.call()
  fm <- Formula::as.Formula(formula)
  mf <- model.frame(fm, data)
  Y <- model.response(mf)
  nX <- attr(stats::terms(formula(fm, rhs = 1, lhs = 0)), "term.labels")
  X <- .rm_int(model.matrix(~., data = mf[nX]))
  nZ <- attr(stats::terms(formula(fm, rhs = 2, lhs = 0)), "term.labels")
  Z <- if (length(nZ) == 0) {
    matrix(nrow = nrow(mf), ncol = 0)
  } else {
    .rm_int(model.matrix(~., data = mf[nZ]))
  }
  tst <- do.call(test, c(list(Y = Y, X = X, Z = Z), list(...)))
  tst$data.name <- paste0(deparse(call), collapse = "\n")
  # tst$method <- paste0(tst$method, " of Granger non-causality")
  tst
}

