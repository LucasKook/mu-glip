marima <- function(n, ...) stats::arima.sim(n = n, list(...))

dgp_null <- function(n = 2e2) {
  X <- marima(n, ar = 0.4, ma = -0.2)
  Y <- marima(n, ar = 0.4, ma = -0.2)
  na.omit(cbind(X = ts(X), Y = ts(Y)))
}

dgp_alt <- function(n = 2e2, coef = 0.8) {
  X <- marima(n, ar = 0.4, ma = -0.2)
  Y <- marima(n, ar = 0.4, ma = -0.2) + coef * lags(X)
  na.omit(cbind(X = ts(X), Y = ts(Y)))
}

test_that("arima() sample_split=FALSE (ANOVA) runs and returns htest", {
  set.seed(1)
  d <- dgp_null()
  out <- gnc_test(d(Y) ~ lags(X, 1) | lags(Y, 1),
    data = d,
    test = "arima", sample_split = FALSE
  )
  expect_s3_class(out, "htest")
  expect_named(out$statistic, "F")
  expect_true(is.finite(out$statistic))
  expect_true(out$p.value >= 0 && out$p.value <= 1)
  expect_match(out$method, "ANOVA")
})

test_that("arima() sample_split=TRUE (default) runs and returns htest", {
  set.seed(1)
  d <- dgp_null()
  out <- gnc_test(d(Y) ~ lags(X, 1) | lags(Y, 1),
    data = d,
    test = "arima", sample_split = TRUE
  )
  expect_s3_class(out, "htest")
  expect_named(out$statistic, "Z")
  expect_true(is.finite(out$statistic))
  expect_true(out$p.value >= 0 && out$p.value <= 1)
})

test_that("arima() ANOVA rejects under a strong alternative", {
  set.seed(2)
  d <- dgp_alt(n = 3e2, coef = 0.8)
  out <- gnc_test(d(Y) ~ lags(X, 1) | lags(Y, 1),
    data = d,
    test = "arima", sample_split = FALSE
  )
  expect_lt(out$p.value, 0.05)
})

test_that("arima() split-sample rejects under a strong alternative", {
  set.seed(2)
  d <- dgp_alt(n = 3e2, coef = 0.8)
  out <- gnc_test(d(Y) ~ lags(X, 1) | lags(Y, 1),
    data = d,
    test = "arima", sample_split = TRUE
  )
  expect_lt(out$p.value, 0.05)
})

test_that("arima() sample_split=FALSE with auto_arima uses LRT", {
  skip_if_not_installed("forecast")
  set.seed(1)
  d <- dgp_null()
  out <- gnc_test(Y ~ lags(X, 1) | 1,
    data = d,
    test = "arima", sample_split = FALSE, regression = "auto_arima"
  )
  expect_s3_class(out, "htest")
  expect_named(out$statistic, "LRT")
  expect_true(is.finite(out$statistic))
  expect_true(out$p.value >= 0 && out$p.value <= 1)
})

test_that("return_fitted_models returns m1 and m2 for ANOVA path", {
  set.seed(1)
  d <- dgp_null()
  out <- gnc_test(d(Y) ~ lags(X, 1) | lags(Y, 1),
    data = d,
    test = "arima", sample_split = FALSE, return_fitted_models = TRUE
  )
  expect_named(out$models, c("m1", "m2"))
  expect_s3_class(out$models$m1, "lm")
  expect_s3_class(out$models$m2, "lm")
})

test_that("return_fitted_models returns m1 and m2 for split-sample path", {
  set.seed(1)
  d <- dgp_null()
  out <- gnc_test(d(Y) ~ lags(X, 1) | lags(Y, 1),
    data = d,
    test = "arima", sample_split = TRUE, return_fitted_models = TRUE
  )
  expect_named(out$models, c("m1", "m2"))
})

test_that("return_fitted_models=FALSE gives NULL models", {
  set.seed(1)
  d <- dgp_null()
  out <- gnc_test(d(Y) ~ lags(X, 1) | lags(Y, 1),
    data = d,
    test = "arima", sample_split = FALSE
  )
  expect_null(out$models)
})

test_that("auto_arima regression method works with forecast package", {
  skip_if_not_installed("forecast")
  set.seed(3)
  n <- 1e2
  y <- as.numeric(marima(n, ar = 0.5))
  x <- matrix(rnorm(n), ncol = 1)

  fit_null <- auto_arima(y = y)
  expect_s3_class(fit_null, "auto_arima")
  resid_insample <- residuals(fit_null)
  expect_true(length(resid_insample) <= n && length(resid_insample) > 0)

  fit_alt <- auto_arima(y = y, x = x)
  expect_s3_class(fit_alt, "auto_arima")

  # Out-of-sample residuals via forecast
  y_new <- as.numeric(marima(20, ar = 0.5))
  x_new <- matrix(rnorm(20), ncol = 1)
  resid_oos <- residuals(fit_alt, response = y_new, data = x_new)
  expect_length(resid_oos, 20)
  expect_true(all(is.finite(resid_oos)))
})

test_that("arima() with regression='auto_arima' runs end-to-end", {
  skip_if_not_installed("forecast")
  set.seed(4)
  d <- dgp_null()
  expect_no_error({
    gnc_test(Y ~ lags(X, 1) | lags(Y, 1),
      data = d,
      test = "arima", regression = "auto_arima"
    )
    gnc_test(Y ~ lags(X, 1) | 1,
      data = d,
      test = "arima", regression = "auto_arima"
    )
  })
  expect_warning(
    gnc_test(Y ~ lags(X, 1) | lags(Y, 1),
      data = d,
      test = "arima", regression = "auto_arima", sample_split = TRUE
    ),
    "ignoring sample_split"
  )
  expect_warning(
    gnc_test(Y ~ lags(X, 1) | 1,
      data = d,
      test = "arima", regression = "auto_arima", sample_split = TRUE
    ),
    "ignoring sample_split"
  )
})
