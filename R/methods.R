## Methods for sdmm and fdmm objects
## =====================================================================

## Rows of the transition matrices for observations at normalized positions x
## and contexts ctx (1-based): nobs x |E| matrix.
.trans_rows <- function(model, x, ctx, raw = FALSE) {
  s <- length(model$states)
  out <- matrix(0, length(x), s)
  if (inherits(model, "sdmm")) {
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
      P <- as.matrix(model$Pi(xx))
      idx <- which(x == xx)
      out[idx, ] <- P[ctx[idx], , drop = FALSE]
    }
  } else stop("Unknown model class")
  if (!raw) out <- .normalize_rows(out)
  out
}

## Negative entries set to 0 and rows renormalized (DRIMM convention)
.normalize_rows <- function(P) {
  if (any(P < 0)) {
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
  if (inherits(model, "sdmm")) {
    D <- .design(model$basis, x)
    for (u in seq_len(nctx)) {
      E <- D %*% matrix(model$coef[, , u], ncol = s)
      if (model$link == "softmax") E <- .row_softmax(E)
      if (!raw) E <- .normalize_rows(E)
      A[, u, ] <- E
    }
  } else {
    for (i in seq_along(x)) {
      P <- as.matrix(model$Pi(x[i]))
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
  meth <- c(global = "least squares, power basis + Lagrange (DRIMM -SpM)",
            hermite = "least squares, Hermite allers et retours (DRIMM -Spl)",
            sequential = "least squares, sequential allers et retours (DRIMM -SpH)",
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
  cat("  method:", meth[[x$method]], "\n")
  if (!is.null(x$nar)) cat("  allers et retours: ", x$nar,
                           if (!is.null(x$update)) paste0(" (", x$update, ")"), "\n", sep = "")
  if (x$lambda > 0) cat("  penalty: lambda = ", format(x$lambda, digits = 4), ", differences of order ",
                        x$pen.order, "\n", sep = "")
  cat("  number of parameters:", format(x$npar, digits = 4), "\n")
  if (!is.null(x$loglik)) cat("  log-likelihood:", format(x$loglik, digits = 8), "\n")
  if (!is.null(x$negative) && x$negative > 0)
    cat("  warning: ", format(100 * x$negative, digits = 3),
        "% of the raw transition probabilities are\n  negative (set to 0)\n", sep = "")
  invisible(x)
}

#' Summary of a spline drifting Markov model
#'
#' @param object An object of class \code{sdmm}.
#' @param ... Not used.
#' @return A list with the log-likelihood, the number of parameters, AIC, BIC and
#'   numerical diagnostics.
#' @export
summary.sdmm <- function(object, ...) {
  x <- object
  res <- list(model = x, loglik = x$loglik, npar = x$npar,
              AIC = -2 * x$loglik + 2 * x$npar,
              BIC = -2 * x$loglik + log(x$nobs) * x$npar,
              min.rcond = if (!is.null(x$rcond)) min(x$rcond),
              negative = x$negative)
  class(res) <- "summary.sdmm"
  res
}

#' @export
print.summary.sdmm <- function(x, ...) {
  print(x$model)
  cat("  AIC:", format(x$AIC, digits = 8), "  BIC:", format(x$BIC, digits = 8), "\n")
  if (!is.null(x$min.rcond))
    cat("  smallest reciprocal condition number of the linear systems:",
        format(x$min.rcond, digits = 3), "\n")
  invisible(x)
}

#' @export
coef.sdmm <- function(object, ...) object$coef

#' @export
logLik.sdmm <- function(object, ...) {
  structure(object$loglik, df = object$npar, nobs = object$nobs, class = "logLik")
}


#' Transition matrix of a drifting Markov model at a given position
#'
#' @param x An object of class \code{sdmm} or \code{fdmm}.
#' @param pos A position \eqn{t \in \{0, \ldots, n\}}.
#' @param raw For the least squares estimators: if \code{TRUE}, the matrix given by the
#'   spline, which may contain negative entries; if \code{FALSE} (default), negative
#'   entries are set to 0 and the rows renormalized.
#' @return The \eqn{|E|^k \times |E|} matrix \eqn{\Pi_{t/n}}.
#' @export
#' @examples
#' data(lambda)
#' m <- fitsdmm(lambda[1:5001], 1, c("a", "c", "g", "t"), N = 2)
#' getTransitionMatrix(m, 2500)
getTransitionMatrix <- function(x, pos, raw = FALSE) {
  UseMethod("getTransitionMatrix", x)
}

#' @rdname getTransitionMatrix
#' @export
getTransitionMatrix.sdmm <- function(x, pos, raw = FALSE) {
  if (!.is_valid_integer(pos)) stop("Position must be an integer")
  if (pos < 0 || pos > x$length) stop("Position outside model size")
  A <- .trans_array(x, pos, raw = raw)
  P <- matrix(A[1, , ], length(x$states)^x$order, length(x$states))
  dimnames(P) <- list(.get_mers(x$order, x$states), x$states)
  P
}

#' @rdname getTransitionMatrix
#' @export
getTransitionMatrix.fdmm <- getTransitionMatrix.sdmm


#' Stationary law of a drifting Markov model at a given position
#'
#' @description Stationary law of the homogeneous Markov chain of \eqn{k}-words with
#'   transition matrix \eqn{\Pi_{t/n}}.
#' @param x An object of class \code{sdmm} or \code{fdmm}.
#' @param pos A position \eqn{t}.
#' @return A probability vector of length \eqn{|E|^k} (or \eqn{|E|} if \eqn{k = 0}).
#' @export
#' @examples
#' data(lambda)
#' m <- fitsdmm(lambda[1:5001], 1, c("a", "c", "g", "t"), N = 2)
#' getStationaryLaw(m, 0)
getStationaryLaw <- function(x, pos) {
  UseMethod("getStationaryLaw", x)
}

#' @rdname getStationaryLaw
#' @export
getStationaryLaw.sdmm <- function(x, pos) {
  P <- getTransitionMatrix(x, pos)
  s <- length(x$states)
  k <- x$order
  if (k == 0) return(P[1, ])
  nctx <- s^k
  Q <- matrix(0, nctx, nctx)
  nxt <- .shift_index(s, k)
  for (u in seq_len(nctx)) Q[u, nxt[u, ]] <- Q[u, nxt[u, ]] + P[u, ]
  A <- t(Q) - diag(nctx)
  A[nctx, ] <- 1
  b <- c(rep(0, nctx - 1), 1)
  mu <- tryCatch(as.vector(qr.solve(A, b)), error = function(e) rep(1 / nctx, nctx))
  mu <- pmax(mu, 0)
  mu <- mu / sum(mu)
  names(mu) <- rownames(P)
  mu
}

#' @rdname getStationaryLaw
#' @export
getStationaryLaw.fdmm <- getStationaryLaw.sdmm

## Index of the next k-word (u_2, ..., u_k, v) for each word u and letter v
.shift_index <- function(s, k) {
  nctx <- s^k
  outer(((seq_len(nctx) - 1L) %% s^(k - 1)) * s, seq_len(s) - 1L, "+") + 1L
}


#' Log-likelihood and information criteria
#'
#' @description \code{loglik} computes the log-likelihood of sequences under the model
#'   (conditional on the first \eqn{k} letters). \eqn{AIC = -2\ell + 2p},
#'   \eqn{BIC = -2\ell + p \log(N_{obs})}, where \eqn{p} is the number of free
#'   parameters (\eqn{|E|^k(|E|-1)\dim}, \eqn{\dim = N + d} for splines of degree
#'   \eqn{d} with \eqn{C^{d-1}} continuity; effective number of parameters for the
#'   penalized estimators) and \eqn{N_{obs}} the number of transitions.
#' @param x An object of class \code{sdmm} (or \code{fdmm} for \code{loglik}).
#' @param sequences A character vector or a list of character vectors.
#' @return A numeric vector (one value per sequence).
#' @export
#' @examples
#' data(lambda)
#' m <- fitsdmm(lambda[1:5001], 1, c("a", "c", "g", "t"), N = 2)
#' loglik(m, lambda[1:5001])
#' bic(m, lambda[1:5001])
loglik <- function(x, sequences) {
  UseMethod("loglik", x)
}

#' @rdname loglik
#' @export
loglik.sdmm <- function(x, sequences) {
  sequences <- .check_sequences(sequences, x$states)
  vapply(sequences, function(sq) {
    dat <- .prepare_data(list(sq), x$states, x$order)
    if (is.null(dat)) return(0)
    if (max(dat$t) > x$length) stop("Sequence longer than the model (n + 1)")
    P <- .trans_rows(x, dat$t / x$length, dat$ctx)
    pt <- P[cbind(seq_len(nrow(dat)), dat$y)]
    if (any(pt <= 0)) -Inf else sum(log(pt))
  }, numeric(1))
}

#' @rdname loglik
#' @export
loglik.fdmm <- loglik.sdmm

#' @rdname loglik
#' @export
aic <- function(x, sequences) {
  UseMethod("aic", x)
}

#' @rdname loglik
#' @export
aic.sdmm <- function(x, sequences) {
  -2 * loglik(x, sequences) + 2 * x$npar
}

#' @rdname loglik
#' @export
bic <- function(x, sequences) {
  UseMethod("bic", x)
}

#' @rdname loglik
#' @export
bic.sdmm <- function(x, sequences) {
  sequences <- .check_sequences(sequences, x$states)
  nob <- vapply(sequences, function(s) max(length(s) - x$order, 0), numeric(1))
  -2 * loglik(x, sequences) + log(nob) * x$npar
}


#' Simulate sequences from a drifting Markov model
#'
#' @param object An object of class \code{sdmm} or \code{fdmm}.
#' @param nsim Number of sequences.
#' @param seed Optional random seed.
#' @param model_size Length of the simulated sequences (default \eqn{n+1}).
#' @param ... Not used.
#' @return A character vector (\code{nsim = 1}) or a list of character vectors.
#' @importFrom stats simulate
#' @export
#' @examples
#' data(lambda)
#' m <- fitsdmm(lambda[1:5001], 1, c("a", "c", "g", "t"), N = 2, method = "em")
#' x <- simulate(m, seed = 1)
#' table(x)
simulate.sdmm <- function(object, nsim = 1, seed = NULL, model_size = NULL, ...) {
  x <- object
  if (!is.null(seed)) set.seed(seed)
  if (is.null(model_size)) model_size <- x$length + 1L
  if (model_size > x$length + 1L) stop("Simulated sequence is longer than the model size n + 1")
  s <- length(x$states)
  k <- x$order
  nctx <- s^k
  A <- .trans_array(x, seq_len(model_size) - 1L)
  mu <- x$init.estim
  one <- function() {
    start <- integer(0)
    if (k > 0) {
      w <- sample.int(nctx, 1, prob = mu) - 1L
      start <- integer(k)
      for (m in k:1) { start[m] <- w %% s; w <- w %/% s }
    }
    z <- cpp_simulate(A, as.integer(model_size), as.integer(nctx), as.integer(s),
                      as.integer(k), as.integer(start))
    x$states[z + 1L]
  }
  res <- replicate(nsim, one(), simplify = FALSE)
  if (nsim == 1) res[[1]] else res
}

#' @rdname simulate.sdmm
#' @export
simulate.fdmm <- simulate.sdmm


#' Marginal state probabilities along the sequence
#'
#' @description Computes \eqn{P(X_t = v)}, \eqn{t = 0, \ldots, n}, by propagating the law of
#'   the first \eqn{k}-word with the transition matrices \eqn{\Pi_{t/n}}.
#' @param x An object of class \code{sdmm} or \code{fdmm}.
#' @param init Law of the first \eqn{k}-word (default \code{x$init.estim}).
#' @return A \eqn{(n+1) \times |E|} matrix.
#' @export
#' @examples
#' data(lambda)
#' m <- fitsdmm(lambda[1:2001], 1, c("a", "c", "g", "t"), N = 2)
#' head(stateProbabilities(m))
stateProbabilities <- function(x, init = NULL) {
  .check_model(x)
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
  W <- matrix(vapply(seq_len(k), function(m) as.integer(((seq_len(nctx) - 1L) %/% s^(k - m)) %% s + 1L),
                     integer(nctx)), nctx, k)
  for (t in 0:min(k - 1L, n)) marg[t + 1L, ] <- tapply(mu, factor(W[, t + 1L], levels = seq_len(s)), sum)
  shift <- as.vector(.shift_index(s, k))
  v <- mu
  for (t in k:n) {
    J <- v * matrix(A[t + 1L, , ], nctx, s)
    marg[t + 1L, ] <- colSums(J)
    v <- as.vector(tapply(as.vector(J), factor(shift, levels = seq_len(nctx)), sum))
    v[is.na(v)] <- 0
  }
  marg
}


#' Local empirical transition frequencies
#'
#' @description Non-parametric estimate of \eqn{\Pi_{t/n}(u, v)}: frequency of the
#'   transitions \eqn{u \to v} among the transitions from \eqn{u} in a centred window
#'   of positions.
#' @param sequences A character vector or a list of character vectors.
#' @param states The state space.
#' @param order Order \eqn{k}.
#' @param window Width of the window (number of positions).
#' @param positions Positions at which the frequencies are computed.
#' @return An array [positions, contexts, states] (\code{NA} if the context is not
#'   observed in the window).
#' @export
#' @examples
#' data(lambda)
#' F <- localFrequencies(lambda, c("a", "c", "g", "t"), 1, window = 4000,
#'                       positions = seq(2000, 46000, by = 1000))
#' matplot(F[, 1, ], type = "l")
localFrequencies <- function(sequences, states, order, window = 2000, positions = NULL) {
  sequences <- .check_sequences(sequences, states)
  dat <- .prepare_data(sequences, states, order)
  s <- length(states)
  nctx <- s^order
  n <- max(lengths(sequences)) - 1L
  if (is.null(positions)) positions <- unique(round(seq(window / 2, n - window / 2, length.out = 200)))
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


#' Distance between two drifting Markov models
#'
#' @description Mean distance between the transition matrices of two models (an
#'   estimated model and the true model, for instance) along the sequence:
#'   \deqn{\frac{1}{|T|} \sum_{t \in T} \frac{1}{|E|^k} \sum_{u} \sum_{v} |\hat\Pi_{t/n}(u,v) - \Pi_{t/n}(u,v)|^q}
#'   with \eqn{q = 2} (\code{"L2"}) or \eqn{q = 1} (\code{"L1"}).
#' @param x,y Objects of class \code{sdmm} or \code{fdmm} with the same states, order
#'   and length.
#' @param type \code{"L2"} (default) or \code{"L1"}.
#' @param positions Positions \eqn{T} (default: 1001 equally spaced positions).
#' @param contexts Contexts used (default: all).
#' @return A list: \code{mean} (overall distance) and \code{by.position}.
#' @export
pidistance <- function(x, y, type = c("L2", "L1"), positions = NULL, contexts = NULL) {
  type <- match.arg(type)
  .check_model(x); .check_model(y)
  if (!identical(x$states, y$states) || x$order != y$order) stop("Models not comparable")
  n <- min(x$length, y$length)
  if (is.null(positions)) positions <- unique(round(seq(x$order, n, length.out = 1001)))
  A <- .trans_array(x, positions)
  B <- .trans_array(y, positions)
  if (!is.null(contexts)) { A <- A[, contexts, , drop = FALSE]; B <- B[, contexts, , drop = FALSE] }
  E <- if (type == "L2") (A - B)^2 else abs(A - B)
  bp <- apply(E, 1, sum) / dim(A)[2]
  list(mean = mean(bp), by.position = data.frame(t = positions, distance = bp))
}


#' Sliding window frequencies of the states
#'
#' @param sequence A character vector.
#' @param states The state space.
#' @param window Length of the centred window.
#' @return A \code{length(sequence)} \eqn{\times |E|} matrix of frequencies
#'   (\code{NA} where the window is not complete).
#' @export
#' @examples
#' data(lambda)
#' f <- slidingFrequencies(lambda, c("a", "c", "g", "t"), 1000)
#' matplot(f, type = "l", lty = 1)
slidingFrequencies <- function(sequence, states, window = 1000) {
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


#' Plot a drifting Markov model
#'
#' @description Two kinds of plots, with one panel per state:
#' \describe{
#'   \item{\code{type = "states"} (default):}{for each state \eqn{v}, the marginal
#'     probability \eqn{P(X_t = v)} along the sequence (see \code{\link{stateProbabilities}}),
#'     compared with the frequencies of \eqn{v} in sliding windows of an observed sequence
#'     (grey), as in package \pkg{gdrimmR};}
#'   \item{\code{type = "transitions"}:}{for each context \eqn{u} (rows) and each state
#'     \eqn{v} (columns), the transition probability \eqn{t \mapsto \Pi_{t/n}(u, v)},
#'     compared with the local transition frequencies (grey points, see
#'     \code{\link{localFrequencies}}).}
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
#' @param contexts Indices of the contexts (\code{type = "transitions"}; default: all, at
#'   most 4).
#' @param init Law of the first \eqn{k}-word for \code{\link{stateProbabilities}}.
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
#' m <- fitsdmm(x, 1, c("a", "c", "g", "t"), N = 10, method = "softmax", lambda = 10)
#' p <- fitsdmm(x, 1, c("a", "c", "g", "t"), N = 1, degree = 3, method = "global")
#' plot(m, sequences = x, window = 1000, compare = list("polynomial DMM, d = 3" = p))
#' plot(m, type = "transitions", sequences = x, window = 2000, contexts = 1)
plot.sdmm <- function(x, type = c("states", "transitions"), sequences = NULL, window = 2000,
                      truth = NULL, compare = NULL, contexts = NULL, init = NULL, raw = FALSE,
                      label = NULL, col = "firebrick", legend = TRUE, ...) {
  type <- match.arg(type)
  s <- length(x$states)
  n <- x$length
  cols <- c(col, "#0072B2", "#009E73", "#E69F00", "#CC79A7")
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
    P <- lapply(models, function(m) stateProbabilities(m, init = init))
    F <- if (!is.null(sequences)) slidingFrequencies(sequences[[1]], x$states, window) else NULL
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
  if (is.null(contexts)) contexts <- seq_len(min(nctx, 4))
  t <- unique(round(seq(x$order, n, length.out = 400)))
  A <- lapply(seq_along(models), function(i) .trans_array(models[[i]], t, raw = raw && i == 1))
  F <- if (!is.null(sequences))
    localFrequencies(sequences, x$states, x$order, window,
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
