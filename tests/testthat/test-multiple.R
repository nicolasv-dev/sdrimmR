## Several sequences: fit_method ("sum", "mean") and model_length

E <- c("a", "c", "g", "t")
x1 <- lambda[1:3001]       # m_1 = 3000
x2 <- lambda[5001:7001]    # m_2 = 2000

test_that("model_length: common size or one size per sequence", {
  fs <- function(...) fit_sdmm(list(x1, x2), 1, E, N = 2, init_estim = "freq", ...)
  a <- fs()
  expect_equal(a$positions, "absolute")
  expect_equal(a$model.sizes, c(3000L, 3000L))
  expect_equal(fs(model_length = 3000)$coef, a$coef)
  expect_equal(fs(model_length = c(3000, 2000))$coef, fs(positions = "relative")$coef)
  big <- fs(model_length = 6000)
  expect_equal(big$length, 6000L)
  expect_false(isTRUE(all.equal(big$coef, a$coef)))
  b4 <- fs(model_length = c(4000, 2500))
  expect_equal(b4$positions, "given")
  expect_equal(b4$model.sizes, c(4000L, 2500L))
  expect_equal(b4$length, 4000L)
  # log-likelihood of each sequence with its size n_h
  ll <- attr(logLik(b4, list(x1, x2)), "by.sequence")
  y1 <- b4; y1$positions <- "absolute"; y1$length <- 4000L
  y2 <- b4; y2$positions <- "absolute"; y2$length <- 2500L
  expect_equal(ll, c(as.numeric(logLik(y1, list(x1))), as.numeric(logLik(y2, list(x2)))))
  expect_equal(b4$loglik, sum(ll))
  expect_error(logLik(b4, list(x2)), "same order")
  expect_error(fs(model_length = 2000), "at least")
  expect_error(fs(model_length = c(3000, 2000, 1000)), "one integer")
  expect_error(fs(model_length = 3000, positions = "relative"), "either")
})

test_that("fit_method = 'mean': mean of the coefficients of the fits of the sequences", {
  for (cfg in list(list(method = "bspline"), list(method = "global"),
                   list(method = "bspline", lambda = 10), list(method = "softmax", lambda = 1))) {
    f <- function(sq, ...) do.call(fit_sdmm, c(list(sq, 1, E, N = 2, init_estim = "freq"),
                                               cfg, list(...)))
    m <- f(list(x1, x2), fit_method = "mean")
    expect_equal(m$fit.method, "mean")
    expect_equal(m$positions, "relative")
    f1 <- f(list(x1)); f2 <- f(list(x2))
    expect_equal(m$coef, (f1$coef + f2$coef) / 2)
    expect_equal(m$loglik, as.numeric(logLik(m, list(x1, x2))))
    # mean with a common size (absolute positions)
    # (the second sequence stops at t = 2000: its spline is extrapolated beyond, with negative values)
    ma <- suppressWarnings(f(list(x1, x2), fit_method = "mean", model_length = 3000))
    g1 <- f(list(x1), model_length = 3000); g2 <- f(list(x2), model_length = 3000)
    expect_equal(ma$coef, (g1$coef + g2$coef) / 2)
  }
  # one sequence: mean = sum
  expect_equal(fit_sdmm(list(x1), 1, E, N = 2, fit_method = "mean")$coef,
               fit_sdmm(list(x1), 1, E, N = 2)$coef)
})

test_that("cross-validation and bootstrap with fit_method and model_length", {
  expect_no_error(cv_sdmm(list(x1, x2), 1, E, K = 3, N = 2, fit_method = "mean"))
  expect_no_error(cv_sdmm(list(x1, x2), 1, E, K = 3, N = 2, model_length = c(4000, 2500)))
  b4 <- fit_sdmm(list(x1, x2), 1, E, N = 2, model_length = c(4000, 2500))
  expect_no_error(boot_sdmm(b4, B = 2, seed = 1))
  mm <- fit_sdmm(list(x1, x2), 1, E, N = 2, fit_method = "mean")
  expect_no_error(boot_sdmm(mm, B = 2, seed = 1))
})
