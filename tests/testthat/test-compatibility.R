## Use with drimmR; former names of the arguments
E <- c("a", "c", "g", "t")
data(lambda, package = "sdrimmR")
x <- as.character(lambda[1:3001])

test_that("former names of the arguments of fit_sdmm() are accepted", {
  same <- function(a, b) { a$call <- b$call <- NULL; expect_equal(a, b) }
  sq <- list(x[1:2001], x[2001:3001])
  same(fit_sdmm(sq, 1, E, N = 2, fit.method = "mean", init.estim = "mle"),
       fit_sdmm(sq, 1, E, N = 2, fit_method = "mean", init_estim = "mle"))
  same(fit_sdmm(sq, 1, E, N = 2, model.size = 2500, pen.order = 1, lambda = 5),
       fit_sdmm(sq, 1, E, N = 2, model_length = 2500, pen_order = 1, lambda = 5))
  expect_equal(cv_sdmm(sq, 1, E, K = 3, N = 2, fit.method = "mean")$brier,
               cv_sdmm(sq, 1, E, K = 3, N = 2, fit_method = "mean")$brier)
  expect_error(fit_sdmm(x, 1, E, init_estim = "mle", init.estim = "mle"), "former name")
  expect_error(fit_sdmm(x, 1, E, unknown = 1), "unused argument")
})

test_that("unknown arguments are errors", {
  m <- fit_sdmm(x, 1, E, N = 2)
  expect_error(transition_matrix(m, 10, other = 1), "unused argument")
  expect_error(stationary_law(m, 10, other = 1), "unused argument")
})

test_that("the generic functions accept the models of drimmR", {
  skip_if_not_installed("drimmR")
  M <- matrix(c(.8, .2, .3, .7), 2, byrow = TRUE)
  d <- if ("dmm" %in% getNamespaceExports("drimmR")) {
    drimmR::dmm(c("a", "b"), "unif", list(M, M[2:1, ]), order = 1, length = 30)
  } else suppressWarnings(drimmR::fitdmm(x, 1, 1, E, init.estim = "freq", ncpu = 1))
  own <- .drimmR_function("transition_matrix", "getTransitionMatrix")
  expect_identical(transition_matrix(d, 10), own(d, 10))
  expect_identical(getTransitionMatrix(d, 10), own(d, 10))
  law <- .drimmR_function("stationary_law", "getStationaryLaw")
  expect_identical(stationary_law(d, 10), law(d, 10))
})

test_that("the generic functions of drimmR accept the models of sdrimmR", {
  skip_if_not_installed("drimmR", minimum_version = "1.2.1")
  skip_if_not("transition_matrix" %in% getNamespaceExports("drimmR"))
  m <- fit_sdmm(x, 1, E, N = 2)
  f <- fdmm(c("a", "b"), 1, 50, function(t) matrix(c(.8, .2, .3, .7), 2, byrow = TRUE))
  for (g in list(m, f)) {
    expect_identical(drimmR::transition_matrix(g, 20), transition_matrix(g, 20))
    expect_identical(drimmR::getTransitionMatrix(g, 20), transition_matrix(g, 20))
    expect_identical(drimmR::stationary_law(g, 20), stationary_law(g, 20))
  }
  expect_identical(drimmR::transition_matrix(m, 20, raw = TRUE), transition_matrix(m, 20, raw = TRUE))
})

test_that("the methods are declared whichever package is loaded first", {
  skip_on_cran()
  skip_if_not_installed("drimmR", minimum_version = "1.2.1")
  skip_if_not("transition_matrix" %in% getNamespaceExports("drimmR"))
  ## a new R session for each order: the packages are already loaded in this one
  code <- paste0(".libPaths(", paste(deparse(.libPaths()), collapse = ""), "); ",
                 "for (p in c(%s)) loadNamespace(p); ns <- asNamespace('drimmR'); ",
                 "ok <- outer(c('transition_matrix', 'stationary_law'), c(%s), ",
                 "Vectorize(function(g, cl) !is.null(getS3method(g, cl, optional = TRUE, envir = ns)))); ",
                 "cat(all(ok))")
  for (o in c("'sdrimmR', 'drimmR'", "'drimmR', 'sdrimmR'")) {
    out <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", shQuote(sprintf(code, o, "'sdmm', 'fdmm'"))),
                   stdout = TRUE, stderr = FALSE)
    expect_identical(utils::tail(out, 1), "TRUE")
  }
})
