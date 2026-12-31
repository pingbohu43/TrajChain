sim <- simulate_cohort(n = 500, visit_gaps = "unequal", seed = 301)
Y <- sim$Y
A <- sim$entry_age
v <- sim$visit_gaps
grid <- c(1e-6, 1e-5, 1e-4, 1e-3)
cvl <- function(...) cv_lambda(Y, A, v, 0, 1, lambda_grid = grid, seed = 4, ...)

test_that("kappa sets h = kappa * sd(A) * n^(-1/6)", {
  fit <- trajchain(Y, A, v, 0, 1, kappa = 1.5, lambda = 1e-5)
  expect_equal(fit$bandwidth[["ratio"]], 1.5 * sd(A) * length(A)^(-1 / 6))
  expect_equal(fit$bandwidth_constant, 1.5)
  fixed <- trajchain(Y, A, v, 0, 1, bandwidth = 1.5 * bw_rot(A), lambda = 1e-5)
  expect_equal(fit$curves, fixed$curves)
  expect_true(is.na(fixed$bandwidth_constant))
  # kappa = 1 is the rule of thumb
  expect_equal(cvl(kappa = 1)$scores, cvl()$scores)
})

test_that("kappa cannot be combined with another bandwidth", {
  expect_error(trajchain(Y, A, v, 0, 1, kappa = 1.5, bandwidth = 0.1), "either `kappa` or `bandwidth`")
  expect_error(trajchain(Y, A, v, 0, 1, kappa = 1.5, bandwidth = "cv"), "either `kappa` or `bandwidth`")
  expect_error(cvl(kappa = 1.5, bandwidth = 0.1), "either `kappa` or `bandwidth`")
  expect_error(trajchain(Y, A, v, 0, 1, kappa = 0), "positive")
  expect_error(trajchain(Y, A, v, 0, 1, kappa = c(1, 2)), "single")
})

test_that("a cross-validated constant is used like the same kappa", {
  cvb <- cv_bandwidth(Y, A, v, 0, 1, candidates = c(1.5, 2))
  a <- cvl(bandwidth = cvb)
  b <- cvl(kappa = cvb$constant)
  expect_equal(a$scores, b$scores)
  expect_equal(a$constant, cvb$constant)
  # the number cvb$bandwidth is a fixed bandwidth instead
  d <- cvl(bandwidth = cvb$bandwidth)
  expect_equal(d$bandwidth, a$bandwidth)
  expect_true(is.na(d$constant))
  expect_false(isTRUE(all.equal(d$scores, a$scores)))
})

test_that("trajchain() and cv_lambda() select the same penalty", {
  for (args in list(list(), list(kappa = 1.5), list(bandwidth = 0.15), list(bandwidth = "cv"))) {
    fit <- do.call(trajchain, c(list(Y, A, v, 0, 1), args))
    cv <- do.call(cv_lambda, c(list(Y, A, v, 0, 1), args))
    expect_equal(fit$lambda, cv$lambda)
    expect_equal(fit$cv$lambda$scores, cv$scores)
  }
})

test_that("fold bandwidths use the full-sample sd and the fold's sample size", {
  expect_equal(.fold_bandwidth(80, sd(A), h = 0.3, constant = 2), 2 * sd(A) * 80^(-1 / 6))
  expect_identical(.fold_bandwidth(80, sd(A), h = 0.3, constant = NA_real_), 0.3)
  # with all subjects it is the bandwidth of the final fit
  expect_equal(.fold_bandwidth(length(A), sd(A), h = NA_real_, constant = 1), bw_rot(A))
})

test_that("print() shows how the bandwidth was chosen", {
  expect_output(print(cvl(kappa = 1.5)), "kappa = 1.5")
  expect_output(print(cvl(bandwidth = 0.15)), "fixed")
})
