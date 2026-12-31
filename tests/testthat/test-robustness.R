E <- c("a", "c", "g", "t")
data(lambda, package = "sdrimmR")
x <- lambda[1:3001]
quiet <- function(e) sdrimmR:::.muffle(e)

test_that("boot_sdmm() repeats the fit: size of the chain, initial law, options", {
  ## refit by hand of the first replicate, for each setting
  by_hand <- function(m, seed, ...) {
    b <- boot_sdmm(m, B = 2, type = "transitions", positions = c(0, 1000), seed = seed)
    set.seed(seed)
    f <- fit_sdmm(simulate(m, sequence_size = m$seqlengths), 1, E, N = 2, ...)
    expect_equal(unname(b$replicates[1, 2, , ]), unname(transition_matrix(f, 1000)))
    expect_equal(f$model.sizes, m$model.sizes)
  }
  ## sequence shorter than the chain, common size n
  m <- fit_sdmm(x, 1, E, N = 2, model_length = 6000)
  by_hand(m, 1, model_length = 6000)
  for (type in c("states", "stationary"))
    expect_equal(dim(boot_sdmm(m, B = 2, type = type, positions = c(0, 6000), seed = 1)$lower), c(2, 4))
  ## options of the EM algorithm
  e <- quiet(fit_sdmm(x, 1, E, N = 2, method = "em", control = list(maxit = 3)))
  expect_warning(b <- boot_sdmm(e, B = 2, type = "transitions", positions = 1000, seed = 4), "convergence")
  set.seed(4)
  f <- quiet(fit_sdmm(simulate(e), 1, E, N = 2, method = "em", control = list(maxit = 3)))
  expect_equal(unname(b$replicates[1, 1, , ]), unname(transition_matrix(f, 1000)))
  ## initial law: "mle" is a Dirac mass at the first letter, a given law is kept
  m <- fit_sdmm(x, 1, E, N = 2, init_estim = "mle")
  b <- boot_sdmm(m, B = 3, positions = 0, seed = 1)
  expect_equal(b$lower, b$estimate)
  mu <- c(0.1, 0.2, 0.3, 0.4)
  b <- boot_sdmm(fit_sdmm(x, 1, E, N = 2, init_estim = mu), B = 3, positions = 0, seed = 1)
  expect_equal(unname(b$lower[1, ]), mu)
  expect_equal(unname(b$upper[1, ]), mu)
})

test_that("contexts never observed: uniform rows and same number of parameters for all the methods", {
  y <- gsub("t", "a", x[1:1500])           # the state t is never observed
  for (method in c("bspline", "global", "hermite", "sequential", "em", "softmax")) {
    suppressWarnings(expect_warning(f <- fit_sdmm(y, 1, E, N = 1, method = method),
                                    "never observed.*: t$"))
    expect_equal(f$unseen, "t")
    expect_equal(unname(transition_matrix(f, 700)["t", ]), rep(0.25, 4))
    expect_equal(unname(rowSums(state_probabilities(f))), rep(1, 1500))
    if (method != "softmax") expect_equal(f$npar, 3 * 3 * 4)
    expect_output(print(f), "never observed")
  }
  ## context observed on a part of the sequence only: the rows sum to one everywhere
  z <- c(y, x[1501:1600])
  for (method in c("bspline", "global", "hermite", "sequential")) {
    f <- suppressWarnings(fit_sdmm(z, 1, E, N = 4, method = method))
    A <- sdrimmR:::.trans_array(f, c(0, 500, 1599), raw = TRUE)
    expect_equal(apply(A, 1:2, sum), matrix(1, 3, 4), tolerance = 1e-4)
    expect_equal(rowSums(state_probabilities(f)), rep(1, 1600), tolerance = 1e-8)
  }
  ## fit_method = "mean": mean over the sequences that contain the context
  s1 <- x[1:1500]
  f <- fit_sdmm(list(s1, y), 1, E, N = 1, fit_method = "mean", positions = "relative")
  expect_length(f$unseen, 0)
  expect_equal(transition_matrix(f, 700)["t", ], transition_matrix(fit_sdmm(s1, 1, E, N = 1), 700)["t", ])
  ## one warning only for the functions that fit several models
  expect_length(testthat::capture_warnings(select_sdmm(y, 1, E, N = 1:3)), 1)
  expect_length(testthat::capture_warnings(cv_sdmm(y, 1, E, N = 1, K = 3)), 1)
})

test_that("infinite log-likelihood and algorithms that have not converged give a warning", {
  expect_warning(f <- fit_sdmm(x, 2, E, N = 3), "-Inf")
  expect_equal(as.numeric(logLik(f)), -Inf)
  expect_warning(logLik(f, x), "-Inf")
  expect_warning(sel <- select_sdmm(x, 2, E, N = 1:3), "1 of the 3 fits")
  expect_equal(sel$best$N, 1)
  cv <- cv_sdmm(x, 2, E, N = 3, K = 3)
  expect_true(is.finite(cv$logscore) && sum(cv$by.fold$zeros) > 0)
  expect_output(print(cv), "1e-300")
  expect_warning(f <- fit_sdmm(x, 1, E, method = "em", control = list(maxit = 2)), "no convergence")
  expect_false(f$converged)
  expect_output(print(f), "not converged")
  expect_warning(fit_sdmm(x, 1, E, method = "softmax", control = list(maxit = 1)), "no convergence")
  expect_true(fit_sdmm(x, 1, E, method = "softmax")$converged)
})

test_that("the penalty of the softmax link depends on the reference state, not the unpenalized fit", {
  y <- lambda[1:10001]
  ll <- function(states, lambda) fit_sdmm(y, 1, states, N = 3, method = "softmax", lambda = lambda)$loglik
  expect_equal(ll(E, 0), ll(rev(E), 0), tolerance = 1e-7)
  expect_gt(abs(ll(E, 1000) - ll(rev(E), 1000)), 0.1)
})

test_that("arguments refused with a clear message", {
  m <- fit_sdmm(x, 1, E, N = 2)
  expect_error(fit_sdmm(x, 1, E, knots = NA), "knots")
  expect_error(fit_sdmm(x, 1, E, knots = c(0.2, NA)), "knots")
  for (p in list(2.5, "a", NULL, NA, 0, -1)) expect_error(fit_sdmm(x, 1, E, pen_order = p), "pen_order")
  expect_error(fit_sdmm(x, 1, E, subset = c(NA, rep(TRUE, 2999))), "missing")
  expect_error(fit_sdmm(x, 1, E, control = list(maxiter = 3)), "control")
  expect_error(fit_sdmm(x, 1, E, control = list(tol = -1)), "tol")
  expect_error(fit_sdmm(x, 1, E, init_estim = "other"), "init_estim")
  expect_error(fit_sdmm(x, 16, E), "too high")
  expect_error(fit_sdmm(x, 40, E), "too high")
  expect_warning(f <- fit_sdmm(x, 1, E, method = "global", lambda = 5), "not used")
  expect_equal(f$lambda, 0)
  expect_error(cv_sdmm(x, -1, E), "order")
  expect_error(cv_sdmm(x, 1.5, E), "order")
  expect_error(simulate(m, sequence_sze = 10), "sequence_sze")
  expect_error(logLik(m, other = 1), "unused")
  expect_error(boot_sdmm(m, B = 2, positions = c(0, NA)), "positions")
  expect_error(state_probabilities(m, init = c(2, -1, 0, 0)), "probability")
  expect_error(local_frequencies(x, E, 1, window = 5000), "window")
  expect_error(plot(m, compare = m), "compare")
  ## models given by their parameters
  P <- matrix(0.25, 4, 4)
  expect_error(fdmm(E, 1, 100, function(u) 2 * P), "stochastic")
  expect_error(fdmm(E, 1, 100, function(u) if (u > 0.5) P / 2 else P), "stochastic")
  expect_error(fdmm(E, 1, 100, function(u) P, init = rep(1, 4)), "init")
  expect_error(sdmm(E, 1, rep(list(P), 5), 100, N = 2, init = 1:4), "init")
  expect_error(sdmm(E, 1, rep(list(P), 5), 100, N = 2, degree = 2.5), "degree")
  expect_error(sdmm(E, 1, rep(list(P), 5), 100, N = 2, smoothness = 3), "smoothness")
  expect_error(sdmm(E, 1, rep(list(2 * P), 5), 100, N = 2), "sum to one")
})

test_that("models given by sdmm(): summary, bootstrap, coefficients", {
  P <- matrix(0.25, 4, 4)
  g <- sdmm(E, 1, rep(list(P), 5), 100, N = 2)
  expect_true(is.na(summary(g)$AIC))
  expect_output(print(summary(g)), "no training sequences")
  expect_error(boot_sdmm(g), "fitted by fit_sdmm")
  m <- fit_sdmm(lambda[1:10001], 1, E, N = 2, method = "em")
  expect_equal(pi_distance(sdmm(E, 1, coef(m), 10000, N = 2), m)$mean, 0)
  l <- fit_sdmm(x, 1, E, N = 1)
  expect_output(print(l), "Legendre")
  expect_equal(dimnames(coef(l))[[1]], paste0("L", 0:3))
  expect_error(sdmm(E, 1, coef(l), 3000, N = 1), "B-spline basis")
})

test_that("pi_distance() compares the same relative positions", {
  P1 <- matrix(0.25, 4, 4); P2 <- matrix(c(.7, .1, .1, .1), 4, 4, byrow = TRUE)
  g <- function(n) sdmm(E, 1, list(P1, P2, P1, P2, P1), n, N = 2)
  expect_lt(pi_distance(g(1000), g(5000))$mean, 1e-20)
  expect_equal(pi_distance(g(1000), g(5000), positions = 500)$by.position$t, 500)
  expect_error(pi_distance(g(1000), g(5000), positions = 2000), "positions")
  expect_equal(pi_distance(g(1000), g(1000), contexts = "a")$mean, 0)
  expect_error(pi_distance(g(1000), g(1000), contexts = "z"), "contexts")
})

test_that("select_sdmm() has a class and a print method", {
  sel <- select_sdmm(x, 1, E, N = 1:3)
  expect_s3_class(sel, "selectsdmm")
  expect_type(sel, "list")
  expect_output(print(sel), "<- best")
})

test_that("'seed' does not change the state of the random generator", {
  m <- fit_sdmm(x, 1, E, N = 2)
  set.seed(10); u <- runif(2)
  set.seed(10); y1 <- simulate(m, seed = 1); boot_sdmm(m, B = 2, seed = 2)
  expect_identical(runif(2), u)
  set.seed(1)
  expect_identical(simulate(m), y1)
})
