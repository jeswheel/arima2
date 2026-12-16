test_that("a stationary AR(1) keeps its first observation near the unit circle", {
  phi <- 0.99999
  y <- as.numeric(datasets::lh)
  fit <- arima(y, order = c(1, 0, 0), fixed = phi, method = "REML")
  skip_if_not_installed("nlme")
  gls <- nlme::gls(
    y ~ 1, data = data.frame(y),
    correlation = nlme::corAR1(value = phi, fixed = TRUE),
    method = "REML"
  )

  expect_equal(fit$loglik, as.numeric(stats::logLik(gls)), tolerance = 1e-7)
  expect_equal(unname(fit$coef["intercept"]), unname(stats::coef(gls)),
               tolerance = 1e-7)
})

test_that("integrated AR(1) only skips the diffuse direction, even with missing data", {
  phi <- 0.99999
  for (missing in list(integer(), c(1L, 8L))) {
    y <- as.numeric(datasets::lh)
    y[missing] <- NA_real_
    w <- matrix(seq_along(y) / length(y), ncol = 1L)
    model <- stats::makeARIMA(phi, numeric(), 1)
    result <- .Call(C_ARIMA_Like, y, model, 0L, FALSE, TRUE, w)

    expect_equal(result$values[3L], sum(!is.na(y)) - 1L)
  }
})

test_that("stationary AR(1) and ARMA(2,1) REML fits agree with GLS", {
  skip_if_not_installed("nlme")
  models <- list(
    list(ar = 0.7, ma = numeric()),
    list(ar = c(0.6, -0.3), ma = 0.4)
  )
  for (model in models) {
    p <- length(model$ar)
    q <- length(model$ma)
    set.seed(1)
    y <- 2 + as.numeric(stats::arima.sim(n = 80L, model = model))
    fit <- arima(y, order = c(p, 0L, q), method = "REML", max_iters = 10L)
    corr <- if (q == 0L) {
      nlme::corAR1(value = model$ar)
    } else {
      nlme::corARMA(value = c(model$ar, model$ma), p = p, q = q)
    }
    gls <- nlme::gls(y ~ 1, data = data.frame(y), correlation = corr, method = "REML")

    expect_equal(fit$loglik, as.numeric(stats::logLik(gls)), tolerance = 1e-6)
    expect_equal(unname(fit$coef["intercept"]), unname(stats::coef(gls)),
                 tolerance = 1e-4)
  }
})
