E <- c("a", "c", "g", "t")
data(lambda, package = "sdrimmR")
x <- lambda[1:6001]

test_that("B-splines form a partition of unity and have the right dimension", {
  u <- seq(0, 1, length.out = 101)
  for (d in 0:3) for (r in -1:(d - 1)) {
    B <- spline_basis(u, N = 3, degree = d, smoothness = r)
    expect_equal(ncol(B), d + 1 + 2 * (d - r))
    expect_equal(rowSums(B), rep(1, length(u)), tolerance = 1e-12)
  }
  H <- spline_basis(u, N = 3, type = "hermite")
  expect_equal(ncol(H), 8)
})

test_that("global and B-spline least squares coincide", {
  for (d in 1:3) {
    g <- fit_sdmm(x, 1, E, N = 3, degree = d, method = "global")
    b <- fit_sdmm(x, 1, E, N = 3, degree = d, method = "bspline")
    expect_lt(pi_distance(g, b)$mean, 1e-12)
    expect_equal(g$npar, b$npar)
    expect_equal(g$npar, 4 * 3 * (3 + d))
  }
})

test_that("rows of the least squares estimators sum to one", {
  for (m in c("global", "bspline", "hermite", "sequential")) {
    f <- fit_sdmm(x, 1, E, N = 3, method = m, nar = 2)
    A <- sdrimmR:::.trans_array(f, c(0, 1000, 3000, 6000), raw = TRUE)
    expect_equal(apply(A, c(1, 2), sum), matrix(1, 4, 4), tolerance = 1e-6)
  }
})

test_that("N = 1 gives the polynomial DMM and degree 0 the homogeneous chain", {
  h <- fit_sdmm(x, 1, E, N = 1, degree = 0, method = "bspline")
  dat <- table(head(x, -1), tail(x, -1))
  expect_equal(unname(transition_matrix(h, 100)), unname(unclass(dat / rowSums(dat))),
               tolerance = 1e-10)
  skip_if_not_installed("drimmR")
  p <- fit_sdmm(x, 1, E, N = 1, degree = 2, method = "global")
  d <- suppressWarnings(drimmR::fitdmm(x, 1, 2, E, init.estim = "freq", ncpu = 1))
  expect_equal(unname(transition_matrix(p, 3000)),
               unname(drimmR::getTransitionMatrix(d, 3000)), tolerance = 1e-3)
  ## (the conventions for the positions of drimmR and sdrimmR may differ by one)
})

test_that("polynomial DMMs are computed in the Legendre basis, well conditioned for any degree", {
  u <- (seq_len(4000) - 0.5) / 4000                     # midpoint rule on [0, 1]
  L <- spline_basis(u, degree = 6, type = "legendre")
  expect_lt(max(abs(crossprod(L) / length(u) - diag(7))), 1e-4)  # orthonormal on [0, 1]
  for (d in c(1, 3, 6)) {
    l <- fit_sdmm(x, 1, E, N = 1, degree = d)
    g <- fit_sdmm(x, 1, E, N = 1, degree = d, method = "global")
    expect_equal(l$basis$type, "legendre")
    expect_lt(pi_distance(l, g)$mean, 1e-12)        # same estimator as the power basis
    expect_identical(l$npar, g$npar)
  }
  for (d in c(20, 40)) {
    l <- fit_sdmm(x, 1, E, N = 1, degree = d)
    expect_gt(min(l$rcond), 0.01)
    A <- sdrimmR:::.trans_array(l, c(0, 1500, 3000, 6000), raw = TRUE)
    expect_equal(apply(A, c(1, 2), sum), matrix(1, 4, 4), tolerance = 1e-12)
  }
  l <- fit_sdmm(x, 1, E, N = 1, degree = 20)
  expect_equal(rowSums(state_probabilities(l)), rep(1, 6001), tolerance = 1e-10)
  expect_true(is.finite(as.numeric(logLik(l))))
  expect_length(simulate(l, seed = 1, sequence_size = 500), 500)
  ## with a penalty, the B-spline (Bernstein) basis is kept
  expect_equal(fit_sdmm(x, 1, E, N = 1, degree = 5, lambda = 1)$basis$type, "bspline")
  expect_warning(fit_sdmm(x, 1, E, N = 1, degree = 30, method = "global"), "ill-conditioned")
})

test_that("two-sided Hermite back-and-forth sweeps converge to the C1 least squares", {
  h <- fit_sdmm(x, 1, E, N = 3, method = "hermite", nar = 300, update = "two-sided")
  b <- fit_sdmm(x, 1, E, N = 3, degree = 3, smoothness = 1, method = "bspline")
  expect_lt(pi_distance(h, b)$mean, 1e-8)
  cr <- h$criterion[1, ]
  expect_true(all(diff(cr) <= 1e-8))
})

test_that("one-sided back-and-forth sweeps are unstable", {
  h <- suppressWarnings(fit_sdmm(x, 1, E, N = 4, method = "hermite", nar = 5, update = "one-sided"))
  cr <- h$criterion[1, ]
  expect_gt(cr[length(cr)], 100 * cr[1])
})

test_that("EM and softmax maximum likelihood", {
  e <- fit_sdmm(x, 1, E, N = 2, method = "em")
  expect_true(all(e$coef >= 0))
  expect_equal(unname(apply(e$coef, c(1, 3), sum)), matrix(1, dim(e$coef)[1], 4), tolerance = 1e-8)
  s <- fit_sdmm(x, 1, E, N = 2, method = "softmax")
  b <- fit_sdmm(x, 1, E, N = 2, method = "bspline")
  ## ML likelihoods are larger than the LS one
  expect_gt(e$loglik, b$loglik - 1e-6)
  expect_gt(s$loglik, b$loglik - 1e-6)
  ## softmax: compare with optim for the first context
  dat <- sdrimmR:::.prepare_data(list(x), E, 1)
  D <- spline_basis(dat$t / 6000, N = 2)
  i <- dat$ctx == 1
  nll <- function(b) {
    B <- cbind(matrix(b, ncol = 3), 0)
    eta <- D[i, ] %*% B
    -sum(eta[cbind(seq_len(sum(i)), dat$y[i])] - log(rowSums(exp(eta))))
  }
  o <- optim(rep(0, 15), nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-14))
  expect_equal(-o$value, sum(sdrimmR:::.trans_rows(s, dat$t[i] / 6000, dat$ctx[i]) |>
                               (\(P) log(P[cbind(seq_len(sum(i)), dat$y[i])]))()), tolerance = 1e-5)
})

test_that("penalty reduces the effective number of parameters", {
  f0 <- fit_sdmm(x, 1, E, N = 10, method = "bspline", lambda = 0)
  f1 <- fit_sdmm(x, 1, E, N = 10, method = "bspline", lambda = 1e4)
  expect_lt(f1$npar, f0$npar)
  s1 <- fit_sdmm(x, 1, E, N = 10, method = "softmax", lambda = 1e4)
  expect_lt(s1$npar, f0$npar)
})

test_that("simulation, distances and laws", {
  P1 <- matrix(0.25, 4, 4)
  P2 <- matrix(c(.7, .1, .1, .1), 4, 4, byrow = TRUE)
  m <- sdmm(E, 1, coef = list(P1, P2, P1, P2, P1), length = 20000, N = 2, degree = 3)
  z <- simulate(m, seed = 2)
  expect_length(z, 20001)
  f <- fit_sdmm(z, 1, E, N = 2, method = "em")
  expect_lt(pi_distance(f, m)$mean, 0.01)
  expect_equal(sum(stationary_law(m, 100)), 1)
  sp <- state_probabilities(m)
  expect_equal(rowSums(sp), rep(1, 20001), tolerance = 1e-10)
  Pi <- function(u) transition_matrix(m, round(u * 20000))
  fm <- fdmm(E, 1, 20000, Pi)
  expect_lt(pi_distance(fm, m)$mean, 1e-20)
  expect_equal(logLik(fm, z), logLik(m, z), ignore_attr = TRUE)
  sel <- select_sdmm(z, 1, E, N = 1:3, method = "bspline")
  expect_equal(nrow(sel$table), 3)
})

test_that("order 0 and order 2", {
  f0 <- fit_sdmm(x, 0, E, N = 2, method = "softmax")
  expect_equal(dim(transition_matrix(f0, 10)), c(1, 4))
  f2 <- fit_sdmm(x, 2, E, N = 2, method = "em")
  expect_equal(dim(transition_matrix(f2, 10)), c(16, 4))
  expect_true(is.finite(f2$loglik))
})

test_that("local frequencies are transition frequencies", {
  F <- local_frequencies(x, E, 1, window = 6000, positions = 3000)
  dat <- table(head(x, -1), tail(x, -1))
  expect_equal(unname(F[1, , ]), unname(unclass(dat / rowSums(dat))), tolerance = 1e-12)
})

test_that("two-sided sequential back-and-forth sweeps converge to the C1 least squares", {
  b <- fit_sdmm(x, 1, E, N = 3, degree = 3, smoothness = 1, method = "bspline")
  q <- fit_sdmm(x, 1, E, N = 3, method = "sequential", nar = 30, update = "two-sided")
  h <- fit_sdmm(x, 1, E, N = 3, method = "hermite", nar = 300, update = "two-sided")
  expect_lt(pi_distance(q, b)$mean, 1e-8)
  expect_lt(pi_distance(h, q)$mean, 1e-8)
})
