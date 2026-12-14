test_that("arima: REML has no unexpected conditions", {
  set.seed(123)

  tol <- 1e-6

  x1 <- 10 + stats::arima.sim(model = list(ar = c(0.3)), n = 100)
  x2 <- -11 + stats::arima.sim(model = list(ar = c(0.3, -0.1), ma = c(0.8)), n = 100)

  xreg <- rnorm(100)
  x3 <- 1.2*xreg + x2

  expect_no_condition(arima(x1, order = c(1, 0, 0), method = "REML"))
  expect_no_condition(arima(x1, order = c(0, 0, 1), method = "REML"))
  expect_warning(
    arima(x1, order = c(0, 1, 0), method = "REML"),
    "Using 'method = \"CSS-ML\"' because REML is equivalent to ML when no fixed effects are present."
  )
  expect_no_condition(arima(x2, order = c(2, 0, 1), method = "REML"))
  expect_no_condition(arima(x3, order = c(2, 0, 1), xreg = xreg, method = "REML"))
})

test_that("REML conditions work as expected", {
  x1 <- stats::arima.sim(model = list(ar = c(0.3)), n = 100)

  expect_warning(
    arima(x1, order = c(1, 0, 0), include.mean = FALSE, method = 'REML'),
    "Using 'method = \"CSS-ML\"' because REML is equivalent to ML when no fixed effects are present."
  )

  t <- seq(-49.5, 49.5, 1) / 100
  X <- cbind(t, 2 * t - 4)

  expect_error(
    arima(x1, order = c(1, 1, 0), xreg = X, method = "REML"),
    "Differenced regressors are not full-rank"
  )

})

test_that("Kalman REML objective matches exact dense matrix formula to machine precision", {
  y <- as.numeric(datasets::lh) # built-in deterministic series (n = 48)
  n <- length(y)
  phi <- 0.6
  theta <- -0.3

  # Exact dense matrix calculation in base R
  gamma0 <- (1 + 2 * phi * theta + theta^2) / (1 - phi^2)
  acf_vals <- stats::ARMAacf(ar = phi, ma = theta, lag.max = n - 1L)
  Sigma_unit <- stats::toeplitz(acf_vals) * gamma0 # Cov(y) / sigma_eps^2
  det_Sigma_unit <- as.numeric(determinant(Sigma_unit, logarithm = TRUE)$modulus)

  # --- 1. Intercept-only ARMA(1, 0, 1) ---
  ones <- rep(1, n)
  S_11 <- as.numeric(crossprod(ones, solve(Sigma_unit, ones)))
  S_X1 <- as.numeric(crossprod(ones, solve(Sigma_unit, y)))
  mu_hat <- S_X1 / S_11
  res_c <- y - mu_hat

  S_Y <- as.numeric(crossprod(res_c, solve(Sigma_unit, res_c)))
  sigma2_reml <- S_Y / (n - 1)

  exact_reml_loglik <- -0.5 * (
    (n - 1) * log(2 * pi * sigma2_reml) + det_Sigma_unit + log(S_11) + (n - 1)
  )

  fit_fixed <- arima(
    y, order = c(1, 0, 1), method = "REML", fixed = c(phi, theta)
  )

  expect_equal(fit_fixed$loglik, exact_reml_loglik, tolerance = 1e-12)
  expect_equal(unname(fit_fixed$coef["intercept"]), mu_hat, tolerance = 1e-12)
  expect_equal(fit_fixed$sigma2, sigma2_reml, tolerance = 1e-12)

  # --- 2. ARMAX(1, 0, 1) with xreg + intercept ---
  t_idx <- seq_len(n)
  X <- cbind(x1 = t_idx / n, x2 = sin(2 * pi * t_idx / 12))
  W <- cbind(intercept = 1, X)
  k_w <- ncol(W)

  Omega_inv_W <- solve(Sigma_unit, W)
  S_WW <- crossprod(W, Omega_inv_W)
  S_WY <- crossprod(Omega_inv_W, y)
  alpha_hat <- drop(solve(S_WW, S_WY))
  res_w <- y - drop(W %*% alpha_hat)

  S_res_w <- as.numeric(crossprod(res_w, solve(Sigma_unit, res_w)))
  df_w <- n - k_w
  sigma2_reml_w <- S_res_w / df_w
  det_S_WW <- as.numeric(determinant(S_WW, logarithm = TRUE)$modulus)

  exact_reml_loglik_w <- -0.5 * (
    df_w * log(2 * pi * sigma2_reml_w) + det_Sigma_unit + det_S_WW + df_w
  )

  fit_armax <- arima(
    y, order = c(1, 0, 1), xreg = X, method = "REML", fixed = c(phi, theta)
  )

  expect_equal(fit_armax$loglik, exact_reml_loglik_w, tolerance = 1e-12)
  expect_equal(
    unname(fit_armax$coef[c("intercept", "x1", "x2")]),
    unname(alpha_hat),
    tolerance = 1e-12
  )
  expect_equal(fit_armax$sigma2, sigma2_reml_w, tolerance = 1e-12)

  # --- 3. Cross-validation against nlme::gls() when installed ---
  if (requireNamespace("nlme", quietly = TRUE)) {
    fit_gls <- nlme::gls(
      y ~ x1 + x2,
      data = data.frame(y = y, X),
      correlation = nlme::corARMA(value = c(phi, theta), p = 1, q = 1, fixed = TRUE),
      method = "REML"
    )

    expect_equal(fit_armax$loglik, as.numeric(stats::logLik(fit_gls)), tolerance = 1e-11)
    expect_equal(
      unname(fit_armax$coef[c("intercept", "x1", "x2")]),
      unname(stats::coef(fit_gls)),
      tolerance = 1e-11
    )
    expect_equal(fit_armax$sigma2 * gamma0, fit_gls$sigma^2, tolerance = 1e-11)
  }
})


test_that("ARIMAX (d > 0) REML matches differenced dense matrix up to diffuse-prior tolerance", {
  y <- as.numeric(datasets::lh)
  n <- length(y)
  phi <- 0.6
  theta <- -0.3

  t_idx <- seq_len(n)
  X <- cbind(x1 = t_idx / n, x2 = sin(2 * pi * t_idx / 12))

  dy <- diff(y)
  dX <- diff(X)
  n_d <- length(dy)
  k_d <- ncol(dX)

  gamma0 <- (1 + 2 * phi * theta + theta^2) / (1 - phi^2)
  acf_vals <- stats::ARMAacf(ar = phi, ma = theta, lag.max = n_d - 1L)
  Sigma_unit_d <- stats::toeplitz(acf_vals) * gamma0
  det_Sigma_d <- as.numeric(determinant(Sigma_unit_d, logarithm = TRUE)$modulus)

  Omega_inv_dX <- solve(Sigma_unit_d, dX)
  S_WW_d <- crossprod(dX, Omega_inv_dX)
  S_WY_d <- crossprod(Omega_inv_dX, dy)
  alpha_hat_d <- drop(solve(S_WW_d, S_WY_d))
  res_d <- dy - drop(dX %*% alpha_hat_d)

  S_res_d <- as.numeric(crossprod(res_d, solve(Sigma_unit_d, res_d)))
  df_d <- n_d - k_d
  sigma2_reml_d <- S_res_d / df_d
  det_S_WW_d <- as.numeric(determinant(S_WW_d, logarithm = TRUE)$modulus)

  exact_reml_loglik_d <- -0.5 * (
    df_d * log(2 * pi * sigma2_reml_d) + det_Sigma_d + det_S_WW_d + df_d
  )

  # Default kappa = 1e6 leaves an O(1/kappa) diffuse-prior approximation error
  fit_default <- arima(
    y, order = c(1, 1, 1), xreg = X, method = "REML", fixed = c(phi, theta)
  )
  expect_equal(fit_default$loglik, exact_reml_loglik_d, tolerance = 1e-8)
  expect_equal(unname(fit_default$coef[c("x1", "x2")]), unname(alpha_hat_d), tolerance = 1e-5)
  expect_equal(fit_default$sigma2, sigma2_reml_d, tolerance = 1e-8)

  # Larger kappa confirms convergence to exact differenced REML
  fit_tight <- arima(
    y, order = c(1, 1, 1), xreg = X, method = "REML",
    fixed = c(phi, theta), kappa = 1e10
  )
  expect_equal(fit_tight$loglik, exact_reml_loglik_d, tolerance = 1e-11)
  expect_equal(unname(fit_tight$coef[c("x1", "x2")]), unname(alpha_hat_d), tolerance = 1e-9)
  expect_equal(fit_tight$sigma2, sigma2_reml_d, tolerance = 1e-11)
})
