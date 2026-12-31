## Parametric bootstrap
## =====================================================================

#' Parametric Bootstrap Confidence Bands for a Spline Drifting Markov Model
#'
#' @description Simulates \code{B} sets of sequences from a fitted model (same number and
#'   lengths of sequences as the data), refits the model with the same settings (number of
#'   segments, degree, method, penalty, positions, sizes \code{model_length} of the chains,
#'   initial law, options of the algorithms) and returns pointwise percentile bands for
#'   the marginal probabilities \eqn{P(X_t = v)} or for the transition probabilities
#'   \eqn{\Pi_{t/n}(u, v)}.
#'
#' @details The number of segments and the penalty are kept fixed: the bands describe the
#'   variability of the estimator for the selected model, not the uncertainty of the model
#'   selection. Each replicate costs one simulation and one fit; for long sequences, the fast
#'   least squares estimators (\code{method = "bspline"}) are a good choice.
#'
#'   The initial law is estimated again on each replicate by the method \code{init_estim} of the
#'   fit; if it was given as a vector, it is kept fixed. A context never observed in a replicate has
#'   uniform transition probabilities in the refitted model (see \code{\link{fit_sdmm}}), which
#'   widens the bands: the number of such replicates is given by a warning.
#'
#' @param x An object of class \code{sdmm} returned by \code{\link{fit_sdmm}}. A model given by
#'   \code{\link{sdmm}} is refused, because it has no estimation method to repeat.
#' @param B Number of bootstrap replicates.
#' @param type \code{"states"} (default): marginal probabilities \eqn{P(X_t = v)};
#'   \code{"stationary"}: probabilities of the states under the stationary law of
#'   \eqn{\Pi_{t/n}} (cheap at any position, useful for long sequences);
#'   \code{"transitions"}: transition probabilities \eqn{\Pi_{t/n}(u, v)}.
#' @param positions Positions \eqn{t \in \{0, \ldots, n\}} at which the bands are computed
#'   (default: 200 equally spaced positions).
#' @param level Confidence level of the pointwise bands.
#' @param seed Optional random seed; the state of the random generator is then restored.
#' @return An object of class \code{bootsdmm}: a list with \code{estimate}, \code{lower} and
#'   \code{upper} (matrices [positions, states] for \code{"states"} and \code{"stationary"}, arrays [positions,
#'   contexts, states] for \code{"transitions"}), \code{replicates} (all the bootstrap
#'   estimates), \code{positions}, \code{type}, \code{level}, \code{B} and \code{model}.
#' @author Nicolas Vergne
#' @seealso \code{\link{fit_sdmm}}, \code{\link{plot.bootsdmm}}
#' @export
#' @examples
#' data(lambda)
#' m <- fit_sdmm(lambda[1:10001], 1, c("a", "c", "g", "t"), N = 4)
#' bs <- boot_sdmm(m, B = 10, seed = 1)
#' bs
#' plot(bs)
boot_sdmm <- function(x, B = 100, type = c("states", "stationary", "transitions"), positions = NULL,
                     level = 0.95, seed = NULL) {
  if (!inherits(x, "sdmm")) stop("'x' must be an object of class 'sdmm'")
  if (x$method == "given")
    stop("'x' must be a model fitted by fit_sdmm(): a model given by sdmm() has no estimation ",
         "method to repeat")
  type <- match.arg(type)
  if (!.is_valid_integer(B) || B < 2) stop("'B' must be an integer >= 2")
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1) stop("'level' must be in (0, 1)")
  n <- x$length
  if (is.null(positions)) positions <- unique(round(seq(0, n, length.out = 200)))
  .check_positions(positions, n)
  lens <- if (is.null(x$seqlengths)) n + 1L else x$seqlengths
  inner <- x$alpha[-c(1, length(x$alpha))]
  refit <- function(seqs) {
    relative <- identical(x$positions, "relative")
    fit_sdmm(seqs, x$order, x$states, N = x$N, degree = x$degree, method = x$method,
            knots = if (length(inner) > 0) inner else NULL, smoothness = x$smoothness,
            lambda = x$lambda, pen_order = x$pen.order,
            nar = if (is.null(x$nar)) 10 else x$nar,
            update = if (is.null(x$update)) "two-sided" else x$update,
            init_estim = if (identical(x$init.type, "given")) unname(x$init.estim)
                         else if (is.null(x$init.type)) "stationary" else x$init.type,
            subset = x$subset, control = if (is.null(x$control)) list() else x$control,
            fit_method = if (is.null(x$fit.method)) "sum" else x$fit.method,
            positions = if (relative) "relative",
            ## the common size n of the chains is given explicitly: it may be larger than the
            ## length of the sequences
            model_length = if (identical(x$positions, "given")) x$model.sizes
                           else if (!relative) n)
  }
  quantity <- function(m) {
    switch(type,
           states = state_probabilities(m)[positions + 1L, , drop = FALSE],
           stationary = .stationary_states(m, positions),
           transitions = .trans_array(m, positions))
  }
  est <- quantity(x)
  reps <- array(NA_real_, c(B, dim(est)))
  unseen <- notconv <- 0L
  .with_seed(seed, for (b in seq_len(B)) {
    seqs <- if (identical(x$positions, "given")) {
      ## each sequence: the beginning of a chain of size n_h
      lapply(seq_along(lens), function(h) {
        y <- x; y$length <- x$model.sizes[h]; y$positions <- "absolute"
        simulate(y, sequence_size = lens[h])
      })
    } else lapply(lens, function(L) simulate(x, sequence_size = L))
    fb <- .muffle(refit(seqs))
    qb <- .muffle(quantity(fb))
    if (type == "transitions") reps[b, , , ] <- qb else reps[b, , ] <- qb
    unseen <- unseen + (length(setdiff(fb$unseen, x$unseen)) > 0)
    notconv <- notconv + isFALSE(fb$converged)
  })
  if (unseen > 0)
    warning(unseen, " of the ", B, " replicates have contexts never observed (uniform transition ",
            "probabilities), which widens the bands")
  if (notconv > 0)
    warning("no convergence for ", notconv, " of the ", B, " replicates; increase 'control$maxit' in fit_sdmm()")
  a <- (1 - level) / 2
  q <- function(p) apply(reps, seq_along(dim(est)) + 1L, stats::quantile, p, na.rm = TRUE)
  lower <- q(a); upper <- q(1 - a)
  dn <- if (type != "transitions") list(NULL, x$states)
        else list(NULL, .get_mers(x$order, x$states), x$states)
  dimnames(est) <- dimnames(lower) <- dimnames(upper) <- dn
  structure(list(estimate = est, lower = lower, upper = upper, replicates = reps,
                 positions = positions, type = type, level = level, B = B, model = x),
            class = "bootsdmm")
}

#' @rdname boot_sdmm
#' @param ... Not used.
#' @export
print.bootsdmm <- function(x, ...) {
  cat("Parametric bootstrap of a spline drifting Markov model\n")
  cat("  ", x$B, " replicates, pointwise ", 100 * x$level, "% bands of ",
      switch(x$type, states = "P(X_t = v)", stationary = "stationary law of Pi_{t/n}",
             transitions = "Pi_{t/n}(u, v)"),
      " at ", length(x$positions), " positions\n", sep = "")
  w <- x$upper - x$lower
  cat("  mean width of the bands:", format(mean(w), digits = 3),
      "  maximal width:", format(max(w), digits = 3), "\n")
  invisible(x)
}

#' Plot Parametric Bootstrap Bands
#'
#' @description One panel per state \eqn{v}: estimate and pointwise bootstrap band of
#'   \eqn{P(X_t = v)} (\code{type = "states"}) or of \eqn{\Pi_{t/n}(u, v)} for one context
#'   \code{u} (\code{type = "transitions"}).
#' @param x An object of class \code{bootsdmm}.
#' @param context For \code{type = "transitions"}: the context \eqn{u} (a word of length
#'   \eqn{k}, default the first one).
#' @param col Colour of the estimate (the band is drawn with transparency).
#' @param ... Further graphical parameters passed to \code{plot}.
#' @return \code{x}, invisibly.
#' @seealso \code{\link{boot_sdmm}}
#' @export
#' @examples
#' data(lambda)
#' m <- fit_sdmm(lambda[1:5001], 1, c("a", "c", "g", "t"), N = 2)
#' b <- boot_sdmm(m, B = 10, type = "transitions", seed = 1)
#' plot(b, context = "g")
plot.bootsdmm <- function(x, context = NULL, col = "firebrick", ...) {
  s <- length(x$model$states)
  if (x$type != "transitions") {
    E <- x$estimate; L <- x$lower; U <- x$upper
    lab <- if (x$type == "states") "P(X[t] == v)" else "mu[t/n](v)"
  } else {
    ctx <- dimnames(x$estimate)[[2]]
    if (is.null(context)) context <- ctx[1]
    u <- match(context, ctx)
    if (is.na(u)) stop("Unknown context")
    E <- x$estimate[, u, ]; L <- x$lower[, u, ]; U <- x$upper[, u, ]
    lab <- paste0("Pi[t/n](", context, ", v)")
  }
  op <- graphics::par(mfrow = grDevices::n2mfrow(s), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(op))
  tt <- x$positions
  for (v in seq_len(s)) {
    graphics::plot(range(tt), range(L[, v], U[, v], E[, v]), type = "n", xlab = "t",
                   ylab = parse(text = lab), main = x$model$states[v], ...)
    graphics::polygon(c(tt, rev(tt)), c(L[, v], rev(U[, v])),
                      col = grDevices::adjustcolor(col, 0.25), border = NA)
    graphics::lines(tt, E[, v], col = col, lwd = 2)
  }
  invisible(x)
}

## Probabilities of the states under the stationary law of Pi_{t/n} at positions t
.stationary_states <- function(m, positions) {
  s <- length(m$states)
  out <- t(vapply(positions, function(t) {
    p <- stationary_law(m, t)
    if (m$order == 0) p else tapply(p, rep(seq_len(s), times = length(p) / s), sum)
  }, numeric(s)))
  matrix(out, length(positions), s)
}
