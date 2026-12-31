## Methods for sdmm and fdmm objects
## =====================================================================

## Rows of the transition matrices for observations at normalized positions x
## and contexts ctx (1-based): nobs x |E| matrix.
.trans_rows <- function(model, x, ctx, raw = FALSE) {
  s <- length(model$states)
  out <- matrix(0, length(x), s)
  if (inherits(model, "sdmm") && model$basis$type == "bspline") {
    ## B-splines evaluated locally (no n x p design matrix)
    b <- model$basis
    out <- cpp_rows_local(x, as.integer(ctx), .full_knots(b$alpha, b$degree, b$smoothness),
                          b$degree + 1L, model$coef, model$link == "softmax")
  } else if (inherits(model, "sdmm") && model$basis$type == "legendre") {
    out <- cpp_rows_legendre(x, as.integer(ctx), model$basis$degree, model$coef,
                             model$link == "softmax")
  } else if (inherits(model, "sdmm")) {
    D <- .design(model$basis, x)
    for (u in unique(ctx)) {
      idx <- which(ctx == u)
      E <- D[idx, , drop = FALSE] %*% matrix(model$coef[, , u], ncol = s)
      if (model$link == "softmax") E <- .row_softmax(E)
      out[idx, ] <- E
    }
  } else if (inherits(model, "fdmm")) {
    ux <- unique(x)
    for (xx in ux) {
      P <- .fdmm_matrix(model, xx)
      idx <- which(x == xx)
      out[idx, ] <- P[ctx[idx], , drop = FALSE]
    }
  } else stop("'x' must be an object of class sdmm or fdmm")
  if (!raw) out <- .normalize_rows(out)
  out
}

## Matrix Pi(x) of a model given by a function
.fdmm_matrix <- function(model, x) {
  P <- as.matrix(model$Pi(x))
  .check_stochastic(P, length(model$states)^model$order, length(model$states),
                    paste0("Pi(", format(x), ")"))
  P
}

## Negative entries set to 0 and rows renormalized (also if the rows of an ill-conditioned least
## squares fit do not sum exactly to one)
.normalize_rows <- function(P) {
  if (any(P < 0) || any(abs(rowSums(P) - 1) > 1e-9)) {
    P[P < 0] <- 0
    rs <- rowSums(P)
    rs[rs == 0] <- 1
    P <- P / rs
  }
  P
}

## Transition matrices at positions t: array [length(t), |E|^k, |E|]
.trans_array <- function(model, t, raw = FALSE) {
  s <- length(model$states)
  nctx <- s^model$order
  x <- t / model$length
  A <- array(0, c(length(t), nctx, s))
  if (inherits(model, "sdmm") && model$basis$type == "bspline") {
    b <- model$basis
    kn <- .full_knots(b$alpha, b$degree, b$smoothness)
    for (u in seq_len(nctx)) {
      E <- cpp_rows_local(x, rep(as.integer(u), length(x)), kn, b$degree + 1L, model$coef,
                          model$link == "softmax")
      if (!raw) E <- .normalize_rows(E)
      A[, u, ] <- E
    }
  } else if (inherits(model, "sdmm") && model$basis$type == "legendre") {
    for (u in seq_len(nctx)) {
      E <- cpp_rows_legendre(x, rep(as.integer(u), length(x)), model$basis$degree, model$coef,
                             model$link == "softmax")
      if (!raw) E <- .normalize_rows(E)
      A[, u, ] <- E
    }
  } else if (inherits(model, "sdmm")) {
    D <- .design(model$basis, x)
    for (u in seq_len(nctx)) {
      E <- D %*% matrix(model$coef[, , u], ncol = s)
      if (model$link == "softmax") E <- .row_softmax(E)
      if (!raw) E <- .normalize_rows(E)
      A[, u, ] <- E
    }
  } else {
    for (i in seq_along(x)) {
      P <- .fdmm_matrix(model, x[i])
      A[i, , ] <- if (raw) P else .normalize_rows(P)
    }
  }
  A
}

.check_model <- function(x) {
  if (!inherits(x, c("sdmm", "fdmm"))) stop("'x' must be an object of class sdmm or fdmm")
  invisible(TRUE)
}


#' @export
print.sdmm <- function(x, ...) {
  meth <- c(global = "least squares, power basis + Lagrange multipliers",
            hermite = "least squares, Hermite basis, back-and-forth sweeps",
            sequential = "least squares, power basis, sequential back-and-forth sweeps",
            bspline = "least squares, B-spline basis",
            em = "maximum likelihood, stochastic B-spline coefficients (EM)",
            softmax = "maximum likelihood, softmax link, B-spline basis",
            given = "given parameters")
  cat("Spline drifting Markov model (sdmm)\n")
  cat("  states:", paste(x$states, collapse = " "), "\n")
  cat("  order k = ", x$order, ", length n = ", x$length, "\n", sep = "")
  cat("  spline: degree ", x$degree, ", C^", x$smoothness, ", N = ", x$N, " segments\n", sep = "")
  inner <- x$alpha[-c(1, length(x$alpha))]
  if (length(inner) > 0) {
    if (isTRUE(all.equal(inner, seq_len(x$N - 1) / x$N))) cat("  knots: uniform, i/N\n")
    else cat(strwrap(paste(format(inner, digits = 3), collapse = " "), width = 68,
                     initial = "  knots: ", prefix = "         "), sep = "\n")
  }
  legendre <- identical(x$basis$type, "legendre")
  cat("  method: ", if (legendre) "least squares, orthonormal Legendre basis (polynomial DMM)"
                    else meth[[x$method]], "\n", sep = "")
  if (!is.null(x$nar)) cat("  back-and-forth sweeps: ", x$nar,
                           if (!is.null(x$update)) paste0(" (", x$update, ")"), "\n", sep = "")
  if (x$lambda > 0) cat("  penalty: lambda = ", format(x$lambda, digits = 4), ", differences of order ",
                        x$pen.order, "\n", sep = "")
  cat("  number of parameters:", format(x$npar, digits = 4), "\n")
  if (!is.null(x$loglik)) cat("  log-likelihood:", format(x$loglik, digits = 8), "\n")
  if (length(x$unseen) > 0)
    cat("  contexts never observed (uniform rows): ", length(x$unseen), " of ",
        length(x$states)^x$order, "\n", sep = "")
  if (isFALSE(x$converged)) cat("  warning: the iterations have not converged\n")
  if (!is.null(x$negative) && x$negative > 0)
    cat("  warning: ", format(100 * x$negative, digits = 3),
        "% of the raw transition probabilities are\n  negative (set to 0)\n", sep = "")
  invisible(x)
}

#' Summary of a Spline Drifting Markov Model
#'
#' @description Log-likelihood, number of parameters, information criteria (AIC, BIC, GCV) and
#'   numerical diagnostics of a fitted spline drifting Markov model.
#' @param object An object of class \code{sdmm}.
#' @param ... Not used.
#' @return A list of class \code{summary.sdmm} with the log-likelihood, the number of parameters,
#'   AIC, BIC, GCV and numerical diagnostics. For a model given by \code{\link{sdmm}}, which has no
#'   training sequences, the log-likelihood and the criteria are \code{NA}.
#' @export
#' @examples
#' data(lambda)
#' m <- fit_sdmm(lambda[1:10001], 1, c("a", "c", "g", "t"), N = 4)
#' summary(m)
summary.sdmm <- function(object, ...) {
  x <- object
  fitted <- !is.null(x$loglik)
  res <- list(model = x, loglik = if (fitted) x$loglik else NA_real_, npar = x$npar,
              AIC = if (fitted) -2 * x$loglik + 2 * x$npar else NA_real_,
              BIC = if (fitted) -2 * x$loglik + log(x$nobs) * x$npar else NA_real_,
              GCV = if (fitted) x$gcv else NA_real_,
              min.rcond = if (any(!is.na(x$rcond))) min(x$rcond, na.rm = TRUE),
              negative = x$negative)
  class(res) <- "summary.sdmm"
  res
}

#' @export
print.summary.sdmm <- function(x, ...) {
  print(x$model)
  if (is.na(x$loglik)) {
    cat("  model given by its parameters: no training sequences, no criteria\n")
    return(invisible(x))
  }
  cat("  AIC:", format(x$AIC, digits = 8), "  BIC:", format(x$BIC, digits = 8),
      if (!is.null(x$GCV)) paste("  GCV:", format(x$GCV, digits = 8)), "\n")
  if (!is.null(x$min.rcond))
    cat("  smallest reciprocal condition number of the linear systems:",
        format(x$min.rcond, digits = 3), "\n")
  invisible(x)
}

#' Coefficients of a Spline Drifting Markov Model
#'
#' @description Coefficients of the transition matrices in the basis used by the model.
#'
#' @details The basis depends on the method (component \code{object$basis$type}), and the names of
#'   the first dimension give it:
#'   \describe{
#'     \item{\code{B1, B2, ...}}{B-splines (methods \code{"bspline"}, \code{"em"} and
#'       \code{"softmax"}, and models given by \code{\link{sdmm}});}
#'     \item{\code{L0, L1, ...}}{orthonormal Legendre polynomials (method \code{"bspline"} with
#'       \code{N = 1} and no penalty, i.e., a polynomial DMM);}
#'     \item{\code{M0^1, M1^1, ..., M0^2, ...}}{powers of \eqn{t/n} on each segment
#'       (methods \code{"global"} and \code{"sequential"});}
#'     \item{\code{A0, S0, A1, S1, ...}}{values and derivatives at the knots (method
#'       \code{"hermite"}).}
#'   }
#'   For \code{"softmax"}, the coefficients are on the logit scale, those of the last state being
#'   0. The functions of each basis are given by \code{\link{spline_basis}}. Coefficients in the
#'   B-spline basis can be given to \code{\link{sdmm}}.
#' @param object An object of class \code{sdmm}.
#' @param ... Not used.
#' @return An array \eqn{p \times |E| \times |E|^k} [basis functions, states, contexts].
#' @seealso \code{\link{transition_matrix}}
#' @export
#' @examples
#' data(lambda)
#' E <- c("a", "c", "g", "t")
#' m <- fit_sdmm(lambda[1:5001], 1, E, N = 2)
#' coef(m)[, , "a"]
#' ## the same model given by its coefficients
#' g <- suppressWarnings(sdmm(E, 1, coef(m), length = m$length, N = 2))
#' pi_distance(g, m)$mean
#' ## a polynomial DMM is computed in the Legendre basis
#' dimnames(coef(fit_sdmm(lambda[1:5001], 1, E, N = 1)))[[1]]
coef.sdmm <- function(object, ...) object$coef



#' Transition Matrix of a Drifting Markov Model at a Given Position
#'
#' @description Returns the transition matrix \eqn{\Pi_{t/n}} of a model at the position
#'   \eqn{t}: one row per context \eqn{u} (word of length \eqn{k}), one column per state.
#' @param x An object of class \code{sdmm} or \code{fdmm}.
#' @param pos A position \eqn{t \in \{0, \ldots, n\}}.
#' @param raw For the least squares estimators: if \code{TRUE}, the matrix given by the
#'   spline, which may contain negative entries; if \code{FALSE} (default), negative
#'   entries are set to 0 and the rows renormalized.
#' @return The \eqn{|E|^k \times |E|} matrix \eqn{\Pi_{t/n}}.
#' @param ... Not used for the models of \pkg{sdrimmR}: an unknown argument is an error.
#' @note \pkg{drimmR} has a generic function with the same name. The two packages can be
#'   attached together, in any order: each generic function also accepts the models of the
#'   other package (with \pkg{drimmR} 1.2.1 or later if it is attached last).
#' @export
#' @examples
#' data(lambda)
#' m <- fit_sdmm(lambda[1:5001], 1, c("a", "c", "g", "t"), N = 2)
#' transition_matrix(m, 2500)
transition_matrix <- function(x, pos, raw = FALSE, ...) {
  UseMethod("transition_matrix", x)
}

#' @rdname transition_matrix
#' @export
transition_matrix.default <- function(x, pos, raw = FALSE, ...) {
  stop("'x' must be an object of class sdmm or fdmm")
}

#' @rdname transition_matrix
#' @export
transition_matrix.sdmm <- function(x, pos, raw = FALSE, ...) {
  .former_args(list(), ...)
  if (!.is_valid_integer(pos)) stop("Position must be an integer")
  if (pos < 0 || pos > x$length) stop("Position outside model size")
  A <- .trans_array(x, pos, raw = raw)
  P <- matrix(A[1, , ], length(x$states)^x$order, length(x$states))
  dimnames(P) <- list(.get_mers(x$order, x$states), x$states)
  P
}

#' @rdname transition_matrix
#' @export
transition_matrix.fdmm <- transition_matrix.sdmm

## models of drimmR (the name of this function must not be transition_matrix.dmm: it would be
## found as a method by the generic function of drimmR, which would call it again)
#' @rawNamespace S3method(transition_matrix, dmm, .forward_tm)
.forward_tm <- function(x, pos, ...) .drimmR_function("transition_matrix", "getTransitionMatrix")(x, pos, ...)


#' Stationary Law of a Drifting Markov Model at a Given Position
#'
#' @description Stationary law of the homogeneous Markov chain of \eqn{k}-words with
#'   transition matrix \eqn{\Pi_{t/n}}.
#' @details The law is computed by solving a linear system of size \eqn{|E|^k}: it is immediate for
#'   the usual orders, takes about 30 seconds for 4096 words (order 6 with four states), and is
#'   refused beyond 5000 words. If the stationary law is not unique, the uniform law is returned
#'   with a warning.
#' @param x An object of class \code{sdmm} or \code{fdmm}.
#' @param pos A position \eqn{t}.
#' @return A probability vector of length \eqn{|E|^k} (or \eqn{|E|} if \eqn{k = 0}).
#' @param ... Not used for the models of \pkg{sdrimmR}: an unknown argument is an error.
#' @note \pkg{drimmR} has a generic function with the same name. The two packages can be
#'   attached together, in any order: each generic function also accepts the models of the
#'   other package (with \pkg{drimmR} 1.2.1 or later if it is attached last).
#' @export
#' @examples
#' data(lambda)
#' m <- fit_sdmm(lambda[1:5001], 1, c("a", "c", "g", "t"), N = 2)
#' stationary_law(m, 0)
stationary_law <- function(x, pos, ...) {
  UseMethod("stationary_law", x)
}

#' @rdname stationary_law
#' @export
stationary_law.default <- function(x, pos, ...) {
  stop("'x' must be an object of class sdmm or fdmm")
}

#' @rdname stationary_law
#' @export
stationary_law.sdmm <- function(x, pos, ...) {
  .former_args(list(), ...)
  P <- transition_matrix(x, pos)
  s <- length(x$states)
  k <- x$order
  if (k == 0) return(P[1, ])
  nctx <- s^k
  if (nctx > 5000)
    stop("Stationary law of ", nctx, " words: too many words; to fit a model of this order, use ",
         "another initial law, for instance init_estim = \"freq\"", call. = FALSE)
  Q <- matrix(0, nctx, nctx)
  nxt <- .shift_index(s, k)
  for (u in seq_len(nctx)) Q[u, nxt[u, ]] <- Q[u, nxt[u, ]] + P[u, ]
  A <- t(Q) - diag(nctx)
  A[nctx, ] <- 1
  b <- c(rep(0, nctx - 1), 1)
  mu <- tryCatch(as.vector(qr.solve(A, b)), error = function(e) {
    .warn("stationary", "The stationary law at the position ", pos, " is not unique: uniform law returned")
    rep(1 / nctx, nctx)
  })
  mu <- pmax(mu, 0)
  mu <- mu / sum(mu)
  names(mu) <- rownames(P)
  mu
}

#' @rdname stationary_law
#' @export
stationary_law.fdmm <- stationary_law.sdmm

## models of drimmR (the name of this function must not be stationary_law.dmm: it would be
## found as a method by the generic function of drimmR, which would call it again)
#' @rawNamespace S3method(stationary_law, dmm, .forward_sl)
.forward_sl <- function(x, pos, ...) .drimmR_function("stationary_law", "getStationaryLaw")(x, pos, ...)

## Index of the next k-word (u_2, ..., u_k, v) for each word u and letter v
.shift_index <- function(s, k) {
  nctx <- s^k
  outer(((seq_len(nctx) - 1L) %% s^(k - 1)) * s, seq_len(s) - 1L, "+") + 1L
}


#' Log-Likelihood and Information Criteria
#'
#' @description Methods of the generic functions \code{logLik} and \code{nobs} of the
#'   package \pkg{stats}. Without \code{sequences}, \code{logLik(object)} is the
#'   log-likelihood of the fitted model on its training sequences; with \code{sequences}, the
#'   log-likelihood of any sequences under any model, fitted or built by \code{\link{sdmm}} or
#'   \code{\link{fdmm}} (e.g., new or simulated sequences):
#'   \deqn{\ell = \log \mu(X_0 \cdots X_{k-1}) + \sum_{t=k}^{n} \log \Pi_{t/n}(X_{t-k} \cdots X_{t-1}, X_t),}
#'   summed over the sequences, where \eqn{\mu} is the initial law of the model
#'   (\code{init_estim}), as in \pkg{drimmR}. The parameters of the initial law are
#'   not counted (with \code{init_estim = "stationary"}, the default, there are none).
#'
#'   With the least squares estimators, an observed transition may have an estimated probability
#'   0 (negative estimate set to 0): the log-likelihood is then \code{-Inf}, AIC and BIC are
#'   infinite, and a warning is given. Such models can be compared by the criterion GCV (see
#'   \code{\link{select_sdmm}}) or by cross-validation (\code{\link{cv_sdmm}}); the methods
#'   \code{"em"} and \code{"softmax"} always give a finite log-likelihood.
#'
#' @details The returned object has the class \code{"logLik"}, so the functions
#'   \code{AIC} and \code{BIC} of \pkg{stats} apply directly: \code{AIC(m)}, \code{BIC(m)}
#'   for the training sequences, \code{AIC(m1, m2)} for a table of several fitted models, and
#'   \code{AIC(logLik(m, sequences = x))}, \code{BIC(logLik(m, sequences = x))} for any
#'   sequences \code{x}. Then \eqn{AIC = -2\ell + 2p} and \eqn{BIC = -2\ell + p \log(N)}, where
#'   \eqn{p} is the number of free parameters (effective number for the penalized estimators;
#'   \code{NA} for a model given by a function, \code{\link{fdmm}}) and \eqn{N} the number
#'   of states of the sequences.
#'
#' @param object An object of class \code{sdmm} or \code{fdmm}.
#' @param sequences Optional: a character vector or a list of character vectors. If missing,
#'   the training sequences of a fitted model.
#' @param ... Not used: an unknown argument is an error.
#' @return \code{logLik}: an object of class \code{"logLik"} with attributes \code{df},
#'   \code{nobs} and, when \code{sequences} is given, \code{by.sequence} (one value per
#'   sequence). \code{nobs}: the number of states of the training sequences.
#' @name logLik.sdmm
#' @export
#' @examples
#' data(lambda)
#' E <- c("a", "c", "g", "t")
#' m <- fit_sdmm(lambda[1:5001], 1, E, N = 2)
#' logLik(m)                      # training sequence
#' AIC(m); BIC(m)
#' x <- simulate(m, seed = 1)
#' logLik(m, x)                   # another sequence
#' BIC(logLik(m, sequences = x))
#' ll <- logLik(m, list(lambda[1:5001], x))
#' attr(ll, "by.sequence")        # one value per sequence
#' AIC(m, fit_sdmm(lambda[1:5001], 1, E, N = 4))   # comparison of fitted models
logLik.sdmm <- function(object, sequences = NULL, ...) {
  .former_args(list(), ...)
  if (is.null(sequences)) {
    if (is.null(object$loglik))
      stop("'sequences' must be given for a model that was not fitted: logLik(object, sequences = x)")
    return(structure(object$loglik, df = object$npar, nobs = object$nobs, class = "logLik"))
  }
  sequences <- .check_sequences(sequences, object$states)
  ll <- .loglik_sequences(object, sequences)
  if (any(ll == -Inf)) .warn("loglik", "The log-likelihood is -Inf: at least one observed transition or ",
                             "initial word has the probability 0 in the model")
  structure(sum(ll), df = if (is.null(object$npar)) NA_real_ else object$npar,
            nobs = sum(lengths(sequences)), by.sequence = ll, class = "logLik")
}

#' @rdname logLik.sdmm
#' @export
logLik.fdmm <- logLik.sdmm

#' @rdname logLik.sdmm
#' @export
nobs.sdmm <- function(object, ...) object$nobs

## Log-likelihood of each sequence (initial k-word included)
.loglik_sequences <- function(x, sequences) {
  sizes <- .eval_sizes(x, sequences)
  vapply(seq_along(sequences), function(h) {
    sq <- sequences[[h]]
    dat <- .prepare_data(list(sq), x$states, x$order)
    if (is.null(dat)) return(0)
    ## position t / n_h, n_h = size of the chain of the sequence
    P <- .trans_rows(x, dat$t / sizes[h], dat$ctx)
    pt <- P[cbind(seq_len(nrow(dat)), dat$y)]
    if (any(pt <= 0)) -Inf else sum(log(pt)) + .init_loglik(x, list(sq))
  }, numeric(1))
}


#' Simulate Sequences from a Drifting Markov Model
#'
#' @description Method of the generic function \code{simulate} of \pkg{stats}: simulates
#'   sequences \eqn{X_0, \ldots, X_m} of the model, the first \eqn{k}-word from the initial
#'   law, then each state from the row of \eqn{\Pi_{t/n}} of its context.
#' @param object An object of class \code{sdmm} or \code{fdmm}.
#' @param nsim Number of sequences.
#' @param seed Optional random seed. As for the methods of \pkg{stats}, the state of the random
#'   generator is then restored after the simulation.
#' @param sequence_size Number of simulated states, i.e., length of the simulated sequences
#'   \eqn{X_0, \ldots, X_m} (\eqn{m + 1} letters; default \eqn{n + 1}, the length of the
#'   model), as in \code{drimmR}. For a model
#'   fitted with \code{positions = "relative"}, any length can be simulated: the whole drift
#'   \eqn{x \in [0, 1]} is then spread over the simulated sequence.
#' @param ... Not used: an unknown argument is an error.
#' @return A character vector (\code{nsim = 1}) or a list of character vectors.
#' @importFrom stats simulate
#' @export
#' @examples
#' data(lambda)
#' m <- fit_sdmm(lambda[1:5001], 1, c("a", "c", "g", "t"), N = 2, method = "em")
#' x <- simulate(m, seed = 1)
#' table(x)
simulate.sdmm <- function(object, nsim = 1, seed = NULL, sequence_size = NULL, ...) {
  x <- object
  .former_args(list(), ...)
  .check_model(x)
  if (!.is_valid_integer(nsim) || nsim < 1) stop("'nsim' must be a positive integer")
  if (is.null(sequence_size)) sequence_size <- x$length + 1L
  if (!.is_valid_integer(sequence_size) || sequence_size < max(x$order, 1L))
    stop("'sequence_size' must be an integer >= ", max(x$order, 1L), " (number of simulated states)")
  sequence_size <- as.integer(sequence_size)
  relative <- identical(x$positions, "relative")
  if (!relative && sequence_size > x$length + 1L)
    stop("'sequence_size' must be at most n + 1 = ", x$length + 1L, " (length of the model)")
  s <- length(x$states)
  k <- x$order
  nctx <- s^k
  tt <- seq_len(sequence_size) - 1L
  if (relative) tt <- as.numeric(tt) * x$length / max(sequence_size - 1L, 1)
  mu <- x$init.estim
  block <- 100000L      # transition matrices computed by blocks of positions (memory)
  one <- function() {
    start <- integer(0)
    if (k > 0) {
      w <- sample.int(nctx, 1, prob = mu) - 1L
      start <- integer(k)
      for (m in k:1) { start[m] <- w %% s; w <- w %/% s }
    }
    z <- integer(sequence_size)
    a <- 1L
    while (a <= sequence_size) {
      b <- min(sequence_size, a + block - 1L)
      if (a == 1L) {
        A <- .trans_array(x, tt[a:b])
        z[a:b] <- cpp_simulate(A, as.integer(b), as.integer(nctx), as.integer(s),
                               as.integer(k), as.integer(start))
      } else {
        A <- .trans_array(x, tt[(a - k):b])
        zz <- cpp_simulate(A, as.integer(b - a + 1L + k), as.integer(nctx), as.integer(s),
                           as.integer(k), as.integer(z[seq_len(k) + a - k - 1L]))
        z[a:b] <- zz[k + seq_len(b - a + 1L)]
      }
      a <- b + 1L
    }
    x$states[z + 1L]
  }
  res <- .with_seed(seed, replicate(nsim, one(), simplify = FALSE))
  if (nsim == 1) res[[1]] else res
}

#' @rdname simulate.sdmm
#' @export
simulate.fdmm <- simulate.sdmm


#' Marginal State Probabilities Along the Sequence
#'
#' @description Computes \eqn{P(X_t = v)}, \eqn{t = 0, \ldots, n}, by propagating the law of
#'   the first \eqn{k}-word with the transition matrices \eqn{\Pi_{t/n}}.
#' @param x An object of class \code{sdmm} or \code{fdmm}.
#' @param init Law of the first \eqn{k}-word (default \code{x$init.estim}).
#' @param ... Not used: an unknown argument is an error.
#' @return A \eqn{(n+1) \times |E|} matrix.
#' @export
#' @examples
#' data(lambda)
#' m <- fit_sdmm(lambda[1:2001], 1, c("a", "c", "g", "t"), N = 2)
#' head(state_probabilities(m))
state_probabilities <- function(x, ...) {
  UseMethod("state_probabilities", x)
}

#' @rdname state_probabilities
#' @export
state_probabilities.default <- function(x, ...) {
  stop("'x' must be an object of class sdmm or fdmm")
}

#' @rdname state_probabilities
#' @export
state_probabilities.sdmm <- function(x, init = NULL, ...) {
  .former_args(list(), ...)
  s <- length(x$states)
  k <- x$order
  n <- x$length
  A <- .trans_array(x, 0:n)
  marg <- matrix(0, n + 1L, s, dimnames = list(NULL, x$states))
  if (k == 0) {
    marg[] <- A[, 1, ]
    return(marg)
  }
  nctx <- s^k
  mu <- if (is.null(init)) x$init.estim else init
  if (!is.null(init)) .check_init(init, nctx)
  marg[] <- cpp_marginals(A, as.numeric(mu), n + 1L, nctx, s, k)
  marg
}

#' @rdname state_probabilities
#' @export
state_probabilities.fdmm <- state_probabilities.sdmm


#' Local Empirical Transition Frequencies
#'
#' @description Non-parametric estimate of \eqn{\Pi_{t/n}(u, v)}: frequency of the
#'   transitions \eqn{u \to v} among the transitions from \eqn{u} in a centred window
#'   of positions.
#' @param sequences A character vector or a list of character vectors.
#' @param states The state space.
#' @param order Order \eqn{k}.
#' @param window Width of the window (number of positions; an even width is increased by one, the
#'   window being centred).
#' @param positions Positions at which the frequencies are computed.
#' @return An array [positions, contexts, states] (\code{NA} if the context is not
#'   observed in the window).
#' @export
#' @examples
#' data(lambda)
#' F <- local_frequencies(lambda, c("a", "c", "g", "t"), 1, window = 4000,
#'                       positions = seq(2000, 46000, by = 1000))
#' matplot(F[, 1, ], type = "l")
local_frequencies <- function(sequences, states, order, window = 2000, positions = NULL) {
  .check_states(states)
  sequences <- .check_sequences(sequences, states)
  .check_order(order, states)
  if (!.is_valid_integer(window) || window < 1) stop("'window' must be a positive integer")
  dat <- .prepare_data(sequences, states, order)
  if (is.null(dat)) stop("No transition observed")
  s <- length(states)
  nctx <- s^order
  n <- max(lengths(sequences)) - 1L
  if (is.null(positions)) {
    if (window > n) stop("'window' must be at most the number of positions (", n, ")")
    positions <- unique(round(seq(window / 2, n - window / 2, length.out = 200)))
  }
  .check_positions(positions, n)
  ## cumulative counts by position
  key <- (dat$ctx - 1L) * s + dat$y
  C <- matrix(0, n + 2L, nctx * s)
  C[-1, ] <- unclass(table(factor(dat$t, levels = 0:n), factor(key, levels = seq_len(nctx * s))))
  C <- apply(C, 2, cumsum)
  h <- window %/% 2
  out <- array(NA_real_, c(length(positions), nctx, s),
               dimnames = list(positions, .get_mers(order, states), states))
  for (i in seq_along(positions)) {
    a <- max(0, positions[i] - h); b <- min(n, positions[i] + h)
    cnt <- matrix(C[b + 2L, ] - C[a + 1L, ], nctx, s, byrow = TRUE)
    tot <- rowSums(cnt)
    fr <- cnt / tot
    fr[tot == 0, ] <- NA
    out[i, , ] <- fr
  }
  out
}


#' Distance Between Two Drifting Markov Models
#'
#' @description Mean distance between the transition matrices of two models (an
#'   estimated model and the true model, for instance) along the sequence:
#'   \deqn{\frac{1}{|T|} \sum_{t \in T} \frac{1}{|E|^k} \sum_{u} \sum_{v} |\hat\Pi_{t/n}(u,v) - \Pi_{t/n}(u,v)|^q}
#'   with \eqn{q = 2} (\code{"L2"}) or \eqn{q = 1} (\code{"L1"}).
#' @details The models are compared at the same relative positions: the matrix of \code{x} at the
#'   position \eqn{t}, \eqn{\hat\Pi_{t/n}}, with the matrix of \code{y} at the same fraction
#'   \eqn{t/n} of its own length. Two models of different lengths with the same splines are thus at
#'   distance 0.
#' @param x,y Objects of class \code{sdmm} or \code{fdmm} with the same states and order.
#' @param type \code{"L2"} (default) or \code{"L1"}.
#' @param positions Positions \eqn{T} of the model \code{x} (default: 1001 equally spaced
#'   positions of \eqn{\{k, \ldots, n\}}).
#' @param contexts Contexts used, given by their indices or by the words (default: all).
#' @return A list: \code{mean} (overall distance) and \code{by.position}.
#' @export
#' @examples
#' data(lambda)
#' E <- c("a", "c", "g", "t")
#' truth <- fit_sdmm(lambda[1:20001], 1, E, N = 4, method = "em")
#' x <- simulate(truth, seed = 1)
#' fit1 <- fit_sdmm(x, 1, E, N = 1)   # polynomial DMM
#' fit4 <- fit_sdmm(x, 1, E, N = 4)   # cubic spline DMM, 4 segments
#' pi_distance(fit1, truth)$mean
#' pi_distance(fit4, truth)$mean
pi_distance <- function(x, y, type = c("L2", "L1"), positions = NULL, contexts = NULL) {
  type <- match.arg(type)
  .check_model(x); .check_model(y)
  if (!identical(x$states, y$states) || x$order != y$order)
    stop("Models not comparable: different states or orders")
  n <- x$length
  if (is.null(positions)) positions <- unique(round(seq(x$order, n, length.out = 1001)))
  .check_positions(positions, n)
  A <- .trans_array(x, positions)
  B <- .trans_array(y, if (y$length == n) positions else pmin(positions / n * y$length, y$length))
  if (!is.null(contexts)) {
    contexts <- .check_contexts(contexts, x)
    A <- A[, contexts, , drop = FALSE]; B <- B[, contexts, , drop = FALSE] }
  E <- if (type == "L2") (A - B)^2 else abs(A - B)
  bp <- apply(E, 1, sum) / dim(A)[2]
  list(mean = mean(bp), by.position = data.frame(t = positions, distance = bp))
}


## Contexts given by their indices or by the words: indices
.check_contexts <- function(contexts, x) {
  words <- .get_mers(x$order, x$states)
  u <- if (is.character(contexts)) match(contexts, words) else contexts
  if (!is.numeric(u) || length(u) == 0L || anyNA(u) || any(!(u %in% seq_along(words))))
    stop("'contexts' must be words of length ", x$order, " or indices in 1, ..., ", length(words),
         call. = FALSE)
  u
}


#' Sliding Window Frequencies of the States
#'
#' @description Frequency of each state in a window of \code{window} positions centred on
#'   each position of the sequence; a non-parametric description of the composition along the
#'   sequence, used by \code{plot.sdmm}.
#' @param sequence A character vector.
#' @param states The state space.
#' @param window Length of the centred window (an even length is increased by one).
#' @return A \code{length(sequence)} \eqn{\times |E|} matrix of frequencies
#'   (\code{NA} where the window is not complete).
#' @export
#' @examples
#' data(lambda)
#' f <- sliding_frequencies(lambda, c("a", "c", "g", "t"), 1000)
#' matplot(f, type = "l", lty = 1)
sliding_frequencies <- function(sequence, states, window = 1000) {
  .check_states(states)
  if (!is.character(sequence)) stop("'sequence' must be a character vector")
  if (!.is_valid_integer(window) || window < 1) stop("'window' must be a positive integer")
  L <- length(sequence)
  h <- window %/% 2
  out <- matrix(NA_real_, L, length(states), dimnames = list(NULL, states))
  if (L < 2 * h + 1) return(out)
  centre <- (h + 1):(L - h)
  for (i in seq_along(states)) {
    cs <- c(0, cumsum(sequence == states[i]))
    out[centre, i] <- (cs[centre + h + 1] - cs[centre - h]) / (2 * h + 1)
  }
  out
}


#' Plot a Drifting Markov Model
#'
#' @description Two kinds of plots, with one panel per state:
#' \describe{
#'   \item{\code{type = "states"} (default):}{for each state \eqn{v}, the marginal
#'     probability \eqn{P(X_t = v)} along the sequence (see \code{\link{state_probabilities}}),
#'     compared with the frequencies of \eqn{v} in sliding windows of an observed sequence
#'     (grey);}
#'   \item{\code{type = "transitions"}:}{for each context \eqn{u} (rows) and each state
#'     \eqn{v} (columns), the transition probability \eqn{t \mapsto \Pi_{t/n}(u, v)},
#'     compared with the local transition frequencies (grey points, see
#'     \code{\link{local_frequencies}}).}
#' }
#' A reference model (e.g. the true model, dashed) and other fitted models (\code{compare})
#' can be added. Vertical dotted lines indicate the knots.
#'
#' @param x An object of class \code{sdmm} or \code{fdmm}.
#' @param type \code{"states"} or \code{"transitions"}.
#' @param sequences Optional observed sequence(s) (the first one is used for the sliding
#'   frequencies of \code{type = "states"}).
#' @param window Window length of the empirical frequencies.
#' @param truth Optional reference model, drawn with dashed lines.
#' @param compare Optional named list of other models (drawn with other colours).
#' @param contexts Contexts, given by their indices or by the words (\code{type =
#'   "transitions"}; default: all, at most 4).
#' @param init Law of the first \eqn{k}-word for \code{\link{state_probabilities}}.
#' @param raw Plot the raw spline (possibly negative values) of least squares fits
#'   (\code{type = "transitions"}).
#' @param label Legend label of \code{x} (default: the method).
#' @param col Colour of \code{x}; \code{compare} models use the following colours.
#' @param legend Logical: add a legend.
#' @param ... Further graphical parameters passed to \code{plot}.
#' @return Invisibly, the plotted probabilities of \code{x}.
#' @export
#' @examples
#' data(lambda)
#' x <- lambda[1:10001]
#' m <- fit_sdmm(x, 1, c("a", "c", "g", "t"), N = 10, method = "softmax", lambda = 10)
#' p <- fit_sdmm(x, 1, c("a", "c", "g", "t"), N = 1, degree = 3)
#' plot(m, sequences = x, window = 1000, compare = list("polynomial DMM, d = 3" = p))
#' plot(m, type = "transitions", sequences = x, window = 2000, contexts = 1)
plot.sdmm <- function(x, type = c("states", "transitions"), sequences = NULL, window = 2000,
                      truth = NULL, compare = NULL, contexts = NULL, init = NULL, raw = FALSE,
                      label = NULL, col = "firebrick", legend = TRUE, ...) {
  type <- match.arg(type)
  s <- length(x$states)
  n <- x$length
  cols <- c(col, "#0072B2", "#009E73", "#E69F00", "#CC79A7")
  if (!is.null(compare) && (!is.list(compare) || inherits(compare, c("sdmm", "fdmm")) ||
                            is.null(names(compare))))
    stop("'compare' must be a named list of models")
  if (length(compare) > 4L) stop("'compare' must have at most 4 models")
  models <- c(list(x), compare)
  if (is.null(label)) label <- if (inherits(x, "sdmm")) paste0("spline (", x$method, ")") else "model"
  nm <- c(label, names(compare))
  if (!is.null(truth)) { models <- c(models, list(truth)); nm <- c(nm, "true model") }
  lty <- c(rep(1, length(models) - !is.null(truth)), if (!is.null(truth)) 2)
  lcol <- c(cols[seq_len(length(models) - !is.null(truth))], if (!is.null(truth)) "black")
  if (!is.null(sequences) && is.character(sequences)) sequences <- list(sequences)
  knots <- if (!is.null(x$alpha)) x$alpha[-c(1, length(x$alpha))] * n else numeric(0)
  if (length(knots) > 25) knots <- numeric(0)
  if (type == "states") {
    P <- lapply(models, function(m) state_probabilities(m, init = init))
    F <- if (!is.null(sequences)) sliding_frequencies(sequences[[1]], x$states, window) else NULL
    op <- graphics::par(mfrow = grDevices::n2mfrow(s), mar = c(4, 4, 2, 1))
    on.exit(graphics::par(op))
    for (v in seq_len(s)) {
      yl <- range(c(unlist(lapply(P, function(p) p[, v])), if (!is.null(F)) F[, v]), na.rm = TRUE)
      graphics::plot(c(0, n), yl, type = "n", xlab = "t", ylab = expression(P(X[t] == v)),
                     main = x$states[v], ...)
      if (!is.null(F)) graphics::lines(seq_len(nrow(F)) - 1, F[, v], col = "grey65")
      graphics::abline(v = knots, lty = 3, col = "grey80")
      for (i in seq_along(P)) graphics::lines(0:n, P[[i]][, v], col = lcol[i], lty = lty[i], lwd = 2)
      if (legend && v == 1) graphics::legend("topright", c(nm, if (!is.null(F)) paste0("frequencies (window ", window, ")")),
                                             col = c(lcol, if (!is.null(F)) "grey65"), lty = c(lty, if (!is.null(F)) 1),
                                             lwd = 2, bty = "n", cex = 0.7)
    }
    return(invisible(P[[1]]))
  }
  nctx <- s^x$order
  contexts <- if (is.null(contexts)) seq_len(min(nctx, 4)) else .check_contexts(contexts, x)
  t <- unique(round(seq(x$order, n, length.out = 400)))
  A <- lapply(seq_along(models), function(i) .trans_array(models[[i]], t, raw = raw && i == 1))
  F <- if (!is.null(sequences))
    local_frequencies(sequences, x$states, x$order, window,
                     positions = unique(round(seq(window / 2, n - window / 2, length.out = 80))))
  else NULL
  ctxn <- .get_mers(x$order, x$states)
  op <- graphics::par(mfrow = c(length(contexts), s), mar = c(3.5, 3.5, 2, 0.5), mgp = c(2.2, 0.7, 0))
  on.exit(graphics::par(op))
  for (u in contexts) for (v in seq_len(s)) {
    yl <- range(c(unlist(lapply(A, function(a) a[, u, v])), if (!is.null(F)) F[, u, v]), na.rm = TRUE)
    graphics::plot(range(t), yl, type = "n", xlab = "t", ylab = "",
                   main = if (x$order > 0) paste0(ctxn[u], " -> ", x$states[v]) else x$states[v], ...)
    graphics::abline(v = knots, lty = 3, col = "grey80")
    if (!is.null(F)) graphics::points(as.numeric(dimnames(F)[[1]]), F[, u, v], col = "grey60", pch = 16, cex = 0.5)
    for (i in seq_along(A)) graphics::lines(t, A[[i]][, u, v], col = lcol[i], lty = lty[i], lwd = 2)
    if (legend && u == contexts[1] && v == 1 && length(models) > 1)
      graphics::legend("topright", nm, col = lcol, lty = lty, lwd = 2, bty = "n", cex = 0.7)
  }
  invisible(A[[1]])
}

#' @rdname plot.sdmm
#' @export
plot.fdmm <- plot.sdmm
