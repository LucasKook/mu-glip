#' ARIMA-based test of Granger non-causality
#'
#' Tests whether \code{X} is Granger non-causal for \code{Y} given \code{Z}
#' by comparing regression models with and without \code{X}. Two testing
#' strategies are available: a classical F-test via ANOVA on the full sample
#' (\code{sample_split = FALSE}), or a split-sample t-test on squared
#' out-of-sample residuals (\code{sample_split = TRUE}). The regression method
#' used for the split-sample path is controlled by \code{regression}.
#'
#' When \code{regression = "auto_arima"}, \code{sample_split} is ignored with
#' a warning. The null model order is selected via \code{\link{auto_arima}};
#' the alternative is refitted with \code{\link[forecast]{Arima}} at the same
#' fixed order with \code{X} added as external regressors, ensuring nested
#' models and a valid LRT with \code{NCOL(X)} degrees of freedom.
#'
#' @param Y Numeric vector of response values.
#' @param X Matrix of predictors whose Granger causality for \code{Y} is being
#'   tested.
#' @param Z Matrix of conditioning variables (e.g. lagged values of \code{Y}).
#'   May be a zero-column matrix when using \code{regression = "auto_arima"},
#'   since the ARIMA model captures the temporal structure of \code{Y}
#'   internally.
#' @param sample_split Logical; if \code{TRUE} (default) the sample is split
#'   into training and test sets. The regression specified by \code{regression}
#'   is fitted on the training set and squared residuals are compared on the
#'   test set via a one-sided t-test. If \code{FALSE}, both models are fitted
#'   on the full sample and compared via \code{\link[stats]{anova}}, yielding
#'   the classical parametric Granger causality F-test.
#' @param regression Character string naming the regression method. Must match
#'   a function that accepts arguments \code{y} (response) and \code{x}
#'   (predictors) and returns an object with a
#'   \code{residuals(object, response, data)} method. Built-in options include
#'   \code{"lrm"} (default, linear regression), \code{"rf"} (random forest),
#'   and \code{"auto_arima"} (ARIMA with automatic order selection, requires
#'   \pkg{forecast}; only valid with \code{sample_split = FALSE}).
#' @param return_fitted_models Logical; if \code{TRUE}, the fitted null model
#'   \code{m1} (Y on Z) and alternative model \code{m2} (Y on X and Z) are
#'   returned in the \code{models} component of the result. Useful for
#'   inspecting which ARIMA order was selected or for residual diagnostics.
#'   Default is \code{FALSE}.
#' @param ... Additional arguments passed to the regression function specified
#'   by \code{regression}.
#'
#' @return An object of class \code{"arima_test"} and \code{"htest"} with
#'   components:
#'   \item{statistic}{The test statistic: an F-statistic (\code{"F"}) when
#'     \code{sample_split = FALSE} with an \code{lm}-based regression, a
#'     likelihood ratio statistic (\code{"LRT"}) when \code{sample_split = FALSE}
#'     with other methods (e.g. \code{"auto_arima"}), or a Z-statistic
#'     (\code{"Z"}) when \code{sample_split = TRUE}.}
#'   \item{p.value}{The p-value of the test.}
#'   \item{method}{A character string describing the test variant used.}
#'   \item{data.name}{A character string giving the call.}
#'   \item{models}{A list with elements \code{m1} and \code{m2} (the fitted
#'     null and alternative models) if \code{return_fitted_models = TRUE},
#'     otherwise \code{NULL}.}
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' X <- arima.sim(n = n, list(ar = 0.4))
#' Y <- arima.sim(n = n, list(ar = 0.4)) + 0.5 * dplyr::lag(X)
#' d <- na.omit(cbind(X = ts(X), Y = ts(Y)))
#'
#' # Classical parametric GC test (no sample splitting)
#' gnc_test(d(Y) ~ lags(X, 1) | lags(Y, 1),
#'   data = d,
#'   test = "arima", sample_split = FALSE
#' )
#'
#' # Split-sample test with linear regression
#' gnc_test(d(Y) ~ lags(X, 1) | lags(Y, 1),
#'   data = d,
#'   test = "arima", sample_split = TRUE
#' )
#'
#' @importFrom stats lm anova t.test residuals
#' @export
arima <- function(Y, X, Z, sample_split = FALSE, regression = "lrm",
                  return_fitted_models = FALSE, ...) {
  call <- match.call()
  Y <- .check_data(Y, "Y", "pcm")
  X <- .check_data(X, "X", "pcm")
  Z <- .check_data(Z, "Z", "pcm")

  if (sample_split && identical(regression, "auto_arima")) {
    warning("'auto_arima' does not support sample_split; ignoring sample_split.")
    sample_split <- FALSE
  }

  if (!sample_split) {
    m1 <- do.call(regression, c(list(y = Y, x = if (NCOL(Z) == 0) NULL else Z), list(...)))
    if (inherits(m1, "auto_arima")) {
      # Pin the ARIMA order selected for the null model and refit the
      # alternative at the same order with X added to xreg. This ensures
      # the two models are nested and the LRT df = NCOL(X).
      a    <- m1$arma  # slots: p q P Q period d D
      ord  <- c(p = a[1], d = a[6], q = a[2])
      seas <- c(P = a[3], D = a[7], Q = a[4])
      per  <- a[5]
      inc  <- isTRUE(m1$include.mean) || isTRUE(m1$include.drift)
      xreg2 <- if (NCOL(Z) == 0) as.matrix(X) else cbind(as.matrix(X), as.matrix(Z))
      if (per > 1L && any(seas != 0L)) {
        m2 <- forecast::Arima(Y, order = ord,
                              seasonal = list(order = seas, period = per),
                              xreg = xreg2, include.constant = inc)
      } else {
        m2 <- forecast::Arima(Y, order = ord, xreg = xreg2,
                              include.constant = inc)
      }
    } else {
      m2 <- do.call(regression, c(list(y = Y, x = if (NCOL(Z) == 0) X else cbind(X, Z)), list(...)))
    }
    if (inherits(m1, "lm")) {
      class(m1) <- "lm"
      class(m2) <- "lm"
      av <- stats::anova(m1, m2)
      stat <- c("F" = av$F[2])
      pval <- av$`Pr(>F)`[2]
      method_str <- "Granger causality test (ANOVA)"
    } else {
      ll1 <- stats::logLik(m1)
      ll2 <- stats::logLik(m2)
      lrt <- -2 * (as.numeric(ll1) - as.numeric(ll2))
      df_diff <- attr(ll2, "df") - attr(ll1, "df")
      stat <- c("LRT" = lrt)
      pval <- stats::pchisq(lrt, df = df_diff, lower.tail = FALSE)
      if (is.nan(pval)) pval <- 0
      method_str <- paste0("Granger causality test (LRT, ", regression, ")")
    }
  } else {
    spl <- comets:::.split_sample(Y, X, Z)
    m1 <- do.call(regression, c(list(y = spl$Ytr, x = spl$Ztr), list(...)))
    m2 <- do.call(regression, c(list(y = spl$Ytr, x = cbind(spl$Xtr, spl$Ztr)), list(...)))
    r1 <- residuals(m1, response = spl$Yte, data = spl$Zte)^2
    r2 <- residuals(m2, response = spl$Yte, data = cbind(spl$Xte, spl$Zte))^2
    tst <- t.test(r1 - r2, alternative = "greater")
    stat <- c("Z" = unname(tst$statistic))
    pval <- unname(tst$p.value)
    method_str <- paste0("ARIMA test (", regression, ")")
  }

  models <- if (return_fitted_models) list(m1 = m1, m2 = m2) else NULL

  structure(list(
    statistic = stat,
    p.value = pval,
    hypothesis = c("E[Y_t | G_{t-1}]" = "E[Y_t | F_{t-1}] for some t"),
    null.value = c("E[Y_t | G_{t-1}]" = "E[Y_t | F_{t-1}] for some t"),
    alternative = "two.sided",
    method = method_str,
    data.name = paste0(deparse(match.call()), collapse = "\n"),
    models = models
  ), class = c("arima_test", "htest"))
}


#' Auto-ARIMA regression method
#'
#' Fits an ARIMA model with automatically selected order via
#' \code{forecast::auto.arima}. Intended for use as the \code{regression}
#' argument in \code{\link{arima}} when the raw (un-lagged, un-differenced)
#' response \code{Y} is supplied in the formula, so that the ARIMA order
#' (including differencing) is chosen automatically. Requires the
#' \pkg{forecast} package.
#'
#' When used with \code{\link{gnc_test}}, the formula should omit the
#' conditioning part (or use \code{| 1}) since the autoregressive structure of
#' \code{Y} is captured internally by the ARIMA model:
#' \preformatted{gnc_test(Y ~ lags(X, 1) | 1, data = d,
#'          test = "arima", regression = "auto_arima")}
#'
#' @param y Numeric vector; the raw response time series.
#' @param x Matrix of external regressors passed as \code{xreg} to
#'   \code{forecast::auto.arima}, or \code{NULL}.
#' @param ... Additional arguments passed to \code{forecast::auto.arima}.
#'
#' @return An object of class \code{"auto_arima"} inheriting from the ARIMA
#'   classes of \pkg{forecast}. Can be inspected with \code{summary()},
#'   \code{forecast::checkresiduals()}, etc.
#'
#' @seealso \code{\link{arima}}, \code{\link[forecast]{auto.arima}}
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' y <- as.numeric(arima.sim(n = 100, list(ar = 0.5)))
#' x <- matrix(rnorm(100), ncol = 1)
#'
#' fit <- auto_arima(y, x)
#' summary(fit)
#' residuals(fit)
#' }
#'
#' @export
auto_arima <- function(y, x = NULL, ...) {
  if (!requireNamespace("forecast", quietly = TRUE)) {
    stop("Package 'forecast' is required for auto_arima.")
  }
  xreg <- if (!is.null(x) && NCOL(x) > 0) as.matrix(x) else NULL
  obj <- do.call(forecast::auto.arima, c(list(y, xreg = xreg), list(...)))
  class(obj) <- c("auto_arima", class(obj))
  obj
}

#' @describeIn auto_arima Compute in-sample or out-of-sample residuals.
#'   When \code{response} is \code{NULL}, returns the in-sample residuals
#'   stored in the fitted model. Otherwise forecasts \code{h = length(response)}
#'   steps ahead (passing \code{data} as \code{xreg}) and returns
#'   \code{response - forecast}.
#' @param object A fitted \code{"auto_arima"} model.
#' @param response Optional numeric vector of holdout response values.
#' @param data Optional matrix of holdout external regressors corresponding to
#'   \code{response}.
#' @export
residuals.auto_arima <- function(object, response = NULL, data = NULL, ...) {
  if (is.null(response)) {
    return(as.numeric(object$residuals))
  }
  xreg <- if (!is.null(data) && NCOL(data) > 0) as.matrix(data) else NULL
  fc <- forecast::forecast(object, xreg = xreg, h = NROW(response))
  as.numeric(response) - as.numeric(fc$mean)
}
