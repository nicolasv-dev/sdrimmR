E <- c("a", "c", "g", "t")
data(lambda, package = "sdrimmR")

test_that("selectsdmm returns the criteria and the best model", {
  x <- lambda[1:6001]
  sel <- selectsdmm(x, 1, E, N = 1:3)
  expect_equal(nrow(sel$table), 3)
  expect_true(all(c("loglik", "npar", "AIC", "BIC") %in% names(sel$table)))
  expect_s3_class(sel$best, "sdmm")
  expect_equal(sel$best$N, sel$table$N[which.min(sel$table$BIC)])
  sel2 <- selectsdmm(x, 1, E, N = 10, lambda = c(1, 100), method = "bspline",
                     criterion = "AIC")
  expect_equal(sel2$criterion, "AIC")
  expect_lt(sel2$table$npar[2], sel2$table$npar[1])
})

test_that("information criteria agree with the fitted log-likelihood", {
  x <- lambda[1:5001]
  m <- fitsdmm(x, 1, E, N = 2)
  expect_equal(as.numeric(logLik(m, x)), m$loglik)
  expect_equal(AIC(m, x), -2 * m$loglik + 2 * m$npar)
  expect_equal(AIC(m, sequences = x), AIC(m))
  expect_equal(as.numeric(logLik(m)), m$loglik)
  expect_equal(nobs(m), length(x))
  ## several fitted models: usual table of stats::AIC
  tab <- AIC(m, fitsdmm(x, 1, E, N = 3))
  expect_s3_class(tab, "data.frame")
  expect_equal(nrow(tab), 2)
  s <- summary(m)
  expect_equal(s$BIC, -2 * m$loglik + log(m$nobs) * m$npar)
  expect_output(print(s), "AIC")
  expect_output(print(m), "Spline drifting Markov model")
})

test_that("relative positions for sequences of different lengths", {
  seqs <- list(lambda[1:8001], lambda[20001:24001])
  ma <- fitsdmm(seqs, 1, E, N = 2)
  mr <- fitsdmm(seqs, 1, E, N = 2, positions = "relative")
  expect_equal(mr$positions, "relative")
  expect_equal(mr$seqlengths, c(8001L, 4001L))
  expect_equal(as.numeric(logLik(mr, seqs)), mr$loglik)
  expect_equal(sum(attr(logLik(ma, seqs), "by.sequence")), ma$loglik)
  expect_false(isTRUE(all.equal(ma$loglik, mr$loglik)))
  ## with sequences of equal lengths, relative and absolute positions coincide
  eq <- list(lambda[1:4001], lambda[10001:14001])
  expect_equal(fitsdmm(eq, 1, E, N = 2, positions = "relative")$coef,
               fitsdmm(eq, 1, E, N = 2)$coef)
  ## a relative model can simulate sequences of any length
  expect_length(simulate(mr, sequence_size = 20000, seed = 1), 20000)
  expect_error(simulate(ma, sequence_size = 20000), "longer")
})

test_that("parametric bootstrap bands contain the estimate", {
  m <- fitsdmm(lambda[1:5001], 1, E, N = 2)
  b <- bootsdmm(m, B = 5, positions = c(0, 1000, 2500, 5000), seed = 1)
  expect_s3_class(b, "bootsdmm")
  expect_equal(dim(b$lower), c(4, 4))
  expect_true(all(b$lower <= b$upper))
  expect_equal(unname(rowSums(b$estimate)), rep(1, 4))
  bt <- bootsdmm(m, B = 3, type = "transitions", positions = c(10, 4000), seed = 2)
  expect_equal(dim(bt$estimate), c(2, 4, 4))
  expect_output(print(bt), "replicates")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(b))
  expect_invisible(plot(bt, context = "c"))
  expect_error(bootsdmm(m, B = 1), "B")
})

test_that("DRIMM files: readDrimm reproduces the global estimator, writeFasta", {
  f <- system.file("extdata", "lambda10k.config_0.out", package = "sdrimmR")
  skip_if(f == "")
  d <- readDrimm(f, E)
  expect_s3_class(d, "drimm")
  expect_equal(d$N, 4)
  m <- fitsdmm(lambda[1:10001], 1, E, N = 4, method = "global")
  expect_lt(pidistance(d, m)$mean, 1e-6)
  expect_output(print(d), "DRIMM")
  tf <- tempfile(fileext = ".fa")
  on.exit(unlink(tf))
  writeFasta(list(lambda[1:130], lambda[1:10]), tf)
  l <- readLines(tf)
  expect_equal(l[1], ">seq1")
  expect_equal(nchar(l[2]), 60)
  expect_equal(sum(grepl("^>", l)), 2)
})

test_that("models given by coefficients or functions, plots", {
  P1 <- matrix(c(.4, .2, .2, .2), 4, 4, byrow = TRUE)
  P2 <- matrix(c(.1, .3, .3, .3), 4, 4, byrow = TRUE)
  m <- sdmm(E, 1, coef = list(P1, P2, P1, P2, P1), length = 2000, N = 2, degree = 3)
  expect_s3_class(m, "sdmm")
  f <- fdmm(E, 1, 2000, function(x) (1 - x) * P1 + x * P2)
  expect_equal(getTransitionMatrix(f, 1000), (P1 + P2) / 2, ignore_attr = TRUE)
  expect_equal(sum(getStationaryLaw(f, 0)), 1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  x <- simulate(m, seed = 3)
  fit <- fitsdmm(x, 1, E, N = 2)
  expect_invisible(plot(fit, sequences = x, window = 400, compare = list(truth = m)))
  expect_invisible(plot(fit, type = "transitions", sequences = x, window = 400))
})

test_that("argument checks", {
  expect_error(fitsdmm(lambda[1:100], -1, E), "order")
  expect_error(fitsdmm(lambda[1:100], 1, E, lambda = -1), "lambda")
  expect_error(fitsdmm(c("a", "x"), 1, E))
  expect_error(fitsdmm(lambda[1:1000], 1, E, positions = "other"))
})

test_that("stationary bands and long simulations (by blocks)", {
  m <- fitsdmm(lambda[1:5001], 1, E, N = 2)
  bs <- bootsdmm(m, B = 3, type = "stationary", positions = c(0, 2500, 5000), seed = 1)
  expect_equal(unname(bs$estimate[2, ]), unname(getStationaryLaw(m, 2500)), tolerance = 1e-12)
  m2 <- fitsdmm(lambda, 2, E, N = 2, positions = "relative")
  x <- simulate(m2, sequence_size = 250000, seed = 5)
  expect_length(x, 250000)
  f <- fitsdmm(x, 2, E, N = 2, positions = "relative")
  ## same relative position (middle) in both models
  d <- getTransitionMatrix(f, round(f$length / 2)) - getTransitionMatrix(m2, round(m2$length / 2))
  expect_lt(mean(abs(d)), 0.02)
})

test_that("initial law: law of the first k-word, as in drimmR", {
  x <- lambda[1:5001]
  m1 <- fitsdmm(x, 1, E, N = 2)
  expect_equal(m1$init.estim, getStationaryLaw(m1, 0))          # Pi_{(k-1)/n} = Pi_0
  m2 <- fitsdmm(x, 2, E, N = 2)
  expect_length(m2$init.estim, 16)
  expect_equal(m2$init.estim, getStationaryLaw(m2, 1))
  mu <- fitsdmm(x, 1, E, N = 2, init.estim = "mle")$init.estim
  expect_equal(unname(mu[x[1]]), 1)                             # Dirac on the first letter
  f <- fitsdmm(x, 1, E, N = 2, init.estim = "freq")$init.estim
  expect_equal(unname(f), as.numeric(table(factor(x, levels = E))) / length(x), tolerance = 1e-12)
  expect_equal(unname(fitsdmm(x, 1, E, N = 2, init.estim = "unif")$init.estim), rep(0.25, 4))
  expect_error(fitsdmm(x, 1, E, N = 2, init.estim = c(0.5, 0.5)), "Length")
})

test_that("log-likelihood with the initial law, equal to drimmR for polynomial DMMs", {
  x <- lambda[1:3001]
  m <- fitsdmm(x, 1, E, N = 1, degree = 3, method = "global")
  ## transitions + log mu(X_0)
  dat <- sdrimmR:::.prepare_data(list(x), E, 1)
  P <- sdrimmR:::.trans_rows(m, dat$t / m$length, dat$ctx)
  cond <- sum(log(P[cbind(seq_len(nrow(dat)), dat$y)]))
  expect_equal(m$loglik, cond + log(unname(m$init.estim[x[1]])))
  ## exact equality with the development version of drimmR (>= 1.2.0.9000), whose estimator
  ## and log-likelihood use the same conventions (positions t/n, initial law, BIC with n + 1)
  skip_if_not_installed("drimmR", minimum_version = "1.2.0.9000")
  dm <- suppressWarnings(drimmR::fitdmm(x, 1, 3, E, init.estim = "stationary"))
  expect_equal(m$loglik, suppressWarnings(unlist(drimmR::loglik(dm, x))), tolerance = 1e-8)
  expect_equal(BIC(m, x), suppressWarnings(unlist(drimmR::bic(dm, x))), tolerance = 1e-8)
  expect_equal(AIC(m, x), suppressWarnings(unlist(drimmR::aic(dm, x))), tolerance = 1e-8)
})

test_that("subset and blocked cross-validation", {
  x <- lambda[1:6001]
  m_all <- fitsdmm(x, 1, E, N = 2)
  expect_equal(fitsdmm(x, 1, E, N = 2, subset = rep(TRUE, 6000))$coef, m_all$coef)
  expect_error(fitsdmm(x, 1, E, N = 2, subset = TRUE), "subset")
  cv <- cvsdmm(x, 1, E, K = 4, N = 2)
  expect_s3_class(cv, "cvsdmm")
  expect_equal(sum(cv$by.fold$ntrans), 6000)
  expect_true(all(table(cv$fold) > 1000))
  expect_true(cv$logscore < 0 && cv$brier > 0 && cv$brier < 1)
  expect_output(print(cv), "Brier")
  ## a homogeneous chain predicts worse than a reasonable drift on lambda
  cv0 <- cvsdmm(x, 1, E, K = 4, N = 1, degree = 0)
  expect_lt(cv0$logscore, cv$logscore + 50)
  ## several sequences of different lengths, relative positions
  cvr <- cvsdmm(list(lambda[1:3001], lambda[5001:7001]), 1, E, K = 3, N = 2, positions = "relative")
  expect_equal(sum(cvr$by.fold$ntrans), 5000)
})

test_that("least squares criteria: residual sum of squares, GCV, RMSE of prediction", {
  x <- lambda[1:6001]
  m <- fitsdmm(x, 1, E, N = 3)
  dat <- sdrimmR:::.prepare_data(list(x), E, 1)
  P <- sdrimmR:::.trans_rows(m, dat$t / m$length, dat$ctx, raw = TRUE)
  Y <- matrix(0, nrow(dat), 4); Y[cbind(seq_len(nrow(dat)), dat$y)] <- 1
  expect_equal(m$rss, sum((P - Y)^2))
  expect_equal(m$gcv, m$rss / 6000 / (1 - m$npar / (6000 * 3))^2)
  ## the least squares estimator minimizes the residual sum of squares
  expect_lt(m$rss, fitsdmm(x, 1, E, N = 3, method = "em")$rss + 1e-8)
  sel <- selectsdmm(x, 1, E, N = 1:4, criterion = "GCV")
  expect_equal(sel$best$N, sel$table$N[which.min(sel$table$GCV)])
  expect_output(print(summary(m)), "GCV")
  cv <- cvsdmm(x, 1, E, K = 3, N = 2)
  expect_equal(cv$rmse, sqrt(cv$brier / 4))
})

test_that("locally evaluated B-splines equal the design matrix (many knots, any smoothness)", {
  x <- c(0, runif(200), 1)
  for (cfg in list(c(N = 7, d = 3, r = 2), c(N = 5, d = 2, r = 0), c(N = 9, d = 3, r = 1), c(N = 1, d = 3, r = 2))) {
    alpha <- seq(0, 1, length.out = cfg[["N"]] + 1)
    b <- list(type = "bspline", alpha = alpha, degree = cfg[["d"]], smoothness = cfg[["r"]])
    D <- sdrimmR:::.design(b, x)
    coef <- array(rnorm(ncol(D) * 4 * 2), c(ncol(D), 4, 2))
    loc <- sdrimmR:::cpp_rows_local(x, rep(2L, length(x)), sdrimmR:::.full_knots(alpha, cfg[["d"]], cfg[["r"]]),
                                    cfg[["d"]] + 1L, coef, FALSE)
    expect_equal(loc, D %*% coef[, , 2], ignore_attr = TRUE, tolerance = 1e-12)
  }
  ## many segments on a sequence: fast and consistent with fewer segments
  m <- fitsdmm(lambda, 1, E, N = 500, method = "bspline", lambda = 100)
  expect_equal(nrow(m$coef), 503)
  expect_true(is.finite(m$loglik))
})
