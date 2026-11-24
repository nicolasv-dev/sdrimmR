## Model fitting
## =====================================================================

#' Estimation of a drifting Markov model with polynomial splines
#'
#' @description Estimates a \eqn{k}-th order drifting Markov model whose transition
#'   matrix \eqn{\Pi_{t/n}} is a polynomial spline of degree \eqn{d} with \eqn{N}
#'   pieces, from one or several sequences.
#'
#' @details Let \eqn{X_0, \ldots, X_n} be a sequence over the state space \eqn{E},
#' \eqn{0 = \alpha_0 < \alpha_1 < \cdots < \alpha_N = 1} the knots (uniform by
#' default, \eqn{\alpha_i = i/N}) and \eqn{u \in E^k} a context. On the segment
#' \eqn{[\alpha_{i-1}, \alpha_i]}, \eqn{t/n \mapsto \Pi_{t/n}(u, \cdot)} is a polynomial
#' of degree \eqn{d} and the pieces are glued with continuity of the derivatives of
#' order \eqn{0, \ldots, r} at the knots (\eqn{r = d - 1} by default). With \eqn{N = 1},
#' the polynomial DMM of Vergne (2008) (\code{drimmR::fitdmm}) is recovered.
#' All criteria decouple over the contexts \eqn{u}. The estimators are:
#' \describe{
#'   \item{\code{"global"}}{(thesis, "estimation globale", class \code{Splines_M} of
#'     DRIMM): least squares \eqn{\sum_t \sum_v (\Pi_{t/n}(u,v) - 1_{X_t = v})^2 1_{u}}
#'     in the power basis \eqn{\Pi^i_{t/n} = \sum_j (t/n)^j M^i_j} on each segment, the
#'     \eqn{d(N-1)} continuity constraints being handled by Lagrange multipliers:
#'     one linear system of size \eqn{N(d+1) + d(N-1)} per context. The rows of the
#'     estimated matrices sum to one, but entries may be negative.}
#'   \item{\code{"hermite"}}{(thesis, "fonctions de base", class \code{Splines}): \eqn{C^1}
#'     cubic splines written in the Hermite basis (value \eqn{A_i} and derivative
#'     \eqn{S_i} at each knot), estimated by \code{nar} "allers et retours": after an
#'     initialization on the first segment, the parameters of each knot are
#'     re-estimated in turn, the others being fixed. With \code{update = "two-sided"}
#'     (default, option \code{-ts} of DRIMM 2.6), after one one-sided
#'     \code{aller} that initializes all the knots, the value and the derivative at each knot
#'     are re-estimated with the data of both adjacent segments (block Gauss-Seidel
#'     algorithm, knots \eqn{0, \ldots, N} then \eqn{N, \ldots, 0} at each aller-retour),
#'     which converges to the least squares estimator of the \eqn{C^1} cubic splines
#'     (\code{method = "bspline", degree = 3, smoothness = 1}). With
#'     \code{update = "one-sided"} (original version of the thesis), each knot is estimated
#'     with the data of a single adjacent segment; the iterations then do not converge.}
#'   \item{\code{"sequential"}}{(thesis, "sans fonctions de base", class \code{Splines_H}):
#'     cubic polynomials in the power basis estimated segment after segment, the value
#'     and the derivative at the knot shared with the previous (ALLER) or the next
#'     (RETOUR) segment being imposed (\eqn{6 \times 6} systems). With
#'     \code{update = "two-sided"}, the two segments adjacent to each knot are re-estimated
#'     jointly (same algorithm as the two-sided Hermite version, in the power basis).}
#'   \item{\code{"bspline"}}{(new) penalized least squares in the B-spline basis of the
#'     splines of degree \eqn{d} and smoothness \eqn{C^r}:
#'     \eqn{\Theta(u) = (G_u + \lambda P)^{-1} R_u}, where \eqn{G_u} is the Gram matrix of
#'     the B-splines, \eqn{R_u} the cross products with the indicators and \eqn{P} the
#'     difference penalty of order \code{pen.order} (P-splines). With \eqn{\lambda = 0}
#'     and \eqn{r = d-1}, this is the same estimator as \code{"global"}, computed in a
#'     well conditioned basis. Rows sum to one.}
#'   \item{\code{"em"}}{(new) maximum likelihood under the constraints that the B-spline
#'     coefficient matrices \eqn{\Theta_j} are stochastic: since the B-splines are
#'     non-negative and sum to one, \eqn{\Pi_{t/n} = \sum_j B_j(t/n) \Theta_j} is then a
#'     mixture of stochastic matrices, hence always a transition matrix. EM algorithm.}
#'   \item{\code{"softmax"}}{(new) penalized maximum likelihood with a multinomial
#'     logistic link: \eqn{\Pi_{t/n}(u, \cdot) = \mathrm{softmax}(\sum_j B_j(t/n)
#'     \beta_j(u, \cdot))} (last state as reference), penalty
#'     \eqn{\lambda/2 \sum_v \beta_{\cdot v}' P \beta_{\cdot v}}. Newton-Raphson.}
#' }
#' For the least squares estimators (identity link), negative entries of the
#' estimated \eqn{\Pi_{t/n}} are set to zero and the rows renormalized when the
#' transition matrices are used (as in DRIMM); see \code{\link{getTransitionMatrix}}.
#'
#' Positions are normalized by \eqn{n} = (length of the longest sequence) - 1, as in
#' \code{drimmR}. For several sequences, the criteria are summed over the sequences
#' (DRIMM option \code{-ss}).
#'
#' @param sequences A character vector or a list of character vectors.
#' @param order Order \eqn{k \geq 0} of the Markov chain.
#' @param states Vector of the states (alphabet).
#' @param N Number of segments (uniform knots \eqn{i/N}).
#' @param degree Degree \eqn{d} of the spline (forced to 3 for \code{"hermite"} and
#'   \code{"sequential"}).
#' @param method \code{"bspline"} (default), \code{"global"}, \code{"hermite"},
#'   \code{"sequential"}, \code{"em"} or \code{"softmax"}.
#' @param knots Optional vector of interior knots in \eqn{(0,1)} (overrides \code{N}).
#' @param smoothness Order \eqn{r} of continuity at the knots for the B-spline methods
#'   (default \eqn{d - 1}; \eqn{-1} gives independent polynomials on the segments).
#' @param lambda Penalty parameter (\code{"bspline"} and \code{"softmax"}).
#' @param pen.order Order of the difference penalty.
#' @param nar Number of "allers et retours" (\code{"hermite"}, \code{"sequential"}).
#' @param update For \code{"hermite"} and \code{"sequential"}: \code{"two-sided"} (default; each
#'   knot is re-estimated with its two adjacent segments, block Gauss-Seidel algorithm, option
#'   \code{-ts} of DRIMM 2.6), or \code{"one-sided"} (original version of the thesis, one adjacent
#'   segment; this version does not converge and is kept for comparison only).
#' @param init.estim Law of the first \eqn{k} letters: \code{"stationary"} (default,
#'   stationary law of \eqn{\Pi_{k/n}}), \code{"mle"}, \code{"freq"}, \code{"prod"},
#'   \code{"unif"} or a probability vector of length \eqn{|E|^k}.
#' @param control List: \code{maxit} (default 1000) and \code{tol} (default 1e-9) for
#'   the iterative algorithms.
#'
#' @return An object of class \code{sdmm}: a list with components \code{states},
#'   \code{order}, \code{length} (\eqn{n}), \code{N}, \code{alpha} (knots),
#'   \code{degree}, \code{smoothness}, \code{method}, \code{link}, \code{basis},
#'   \code{coef} (array \eqn{p \times |E| \times |E|^k} of the coefficients in the basis),
#'   \code{npar} (number of free parameters, or effective number for penalized
#'   estimators), \code{loglik}, \code{nobs}, \code{init.estim}, \code{rcond}
#'   (reciprocal condition numbers of the linear systems), \code{criterion}
#'   (least squares criterion along the iterations, \code{"hermite"}).
#' @author Nicolas Vergne
#' @references
#' \insertRef{Ver08}{sdrimmR}
#'
#' \insertRef{VergneThese}{sdrimmR}
#'
#' \insertRef{EilersMarx1996}{sdrimmR}
#' @seealso \code{\link{selectsdmm}}, \code{\link{getTransitionMatrix}},
#'   \code{\link{plot.sdmm}}, \code{\link{readDrimm}}
#' @export
#' @examples
#' data(lambda)
#' x <- lambda[1:10001]
#' m1 <- fitsdmm(x, order = 1, states = c("a", "c", "g", "t"), N = 4, method = "global")
#' m2 <- fitsdmm(x, order = 1, states = c("a", "c", "g", "t"), N = 4, method = "bspline")
#' max(abs(getTransitionMatrix(m1, 5000) - getTransitionMatrix(m2, 5000)))
#' m3 <- fitsdmm(x, order = 1, states = c("a", "c", "g", "t"), N = 8, method = "softmax",
#'               lambda = 10)
#' m3
fitsdmm <- function(sequences, order, states, N = 4, degree = 3,
                    method = c("bspline", "global", "hermite", "sequential", "em", "softmax"),
                    knots = NULL, smoothness = degree - 1, lambda = 0, pen.order = 2,
                    nar = 10, update = c("two-sided", "one-sided"),
                    init.estim = "stationary", control = list()) {
  cl <- match.call()
  method <- match.arg(method)
  update <- match.arg(update)
  .check_states(states)
  sequences <- .check_sequences(sequences, states)
  if (!.is_valid_integer(order) || order < 0) stop("'order' must be a non-negative integer")
  if (!.is_valid_integer(degree) || degree < 0) stop("'degree' must be a non-negative integer")
  if (!is.numeric(lambda) || length(lambda) != 1 || lambda < 0) stop("'lambda' must be >= 0")
  ctrl <- utils::modifyList(list(maxit = 1000L, tol = 1e-9), control)
  force(smoothness)
  s <- length(states)
  nctx <- s^order
  n <- max(lengths(sequences)) - 1L
  if (n < 1) stop("Sequences are too short")
  alpha <- .make_knots(N, knots)
  N <- length(alpha) - 1L
  if (method %in% c("hermite", "sequential")) {
    if (degree != 3) message("Method '", method, "': degree set to 3")
    degree <- 3L
    smoothness <- 1L
  }
  if (method == "global") smoothness <- degree - 1L
  if (!.is_valid_integer(smoothness) || smoothness < -1 || smoothness > degree - 1)
    stop("'smoothness' must be an integer in -1, ..., degree - 1")
  if (method == "global" && degree == 0) smoothness <- -1L

  dat <- .prepare_data(sequences, states, order)
  if (is.null(dat) || nrow(dat) == 0) stop("No transition observed")
  x <- dat$t / n
  cc <- dat$ctx - 1L
  yy <- dat$y - 1L
  ctxn <- .get_mers(order, states)
  link <- "identity"
  rcond <- NULL; crit <- NULL; edf <- NULL; iter <- NULL
  # homogeneous frequencies of each context (starting values)
  freq <- matrix(0.5, nctx, s)
  tab <- table(factor(cc, levels = 0:(nctx - 1)), factor(yy, levels = 0:(s - 1)))
  freq <- freq + unclass(tab)
  freq <- freq / rowSums(freq)

  basis <- switch(method,
                  global = , sequential = list(type = "power", alpha = alpha, degree = degree,
                                               smoothness = smoothness),
                  hermite = list(type = "hermite", alpha = alpha, degree = 3L, smoothness = 1L),
                  list(type = "bspline", alpha = alpha, degree = degree, smoothness = smoothness))
  pdim <- .spline_dim(N, degree, smoothness)

  if (method == "global") {
    res <- cpp_global_power(cc, yy, x, alpha, degree, nctx, s)
    coef <- res$coef
    rcond <- res$rcond
    npar <- nctx * (s - 1) * pdim
  } else if (method == "hermite") {
    res <- cpp_hermite(cc, yy, x, alpha, nctx, s, as.integer(nar),
                       as.integer(update == "two-sided"), freq)
    coef <- res$coef
    crit <- res$criterion
    npar <- nctx * (s - 1) * pdim
  } else if (method == "sequential") {
    res <- cpp_sequential(cc, yy, x, alpha, nctx, s, as.integer(nar),
                          as.integer(update == "two-sided"))
    coef <- res$coef
    rcond <- res$rcond
    npar <- nctx * (s - 1) * pdim
  } else {
    D <- .design(basis, x)
    p <- ncol(D)
    P <- .penalty_matrix(p, pen.order)
    if (method == "bspline") {
      st <- cpp_ls_stats(cc, yy, D, nctx, s)
      sol <- cpp_ls_solve(st$G, st$R, P, lambda)
      coef <- sol$theta
      rcond <- sol$rcond
      edf <- sol$edf
      npar <- (s - 1) * sum(edf)
    } else if (method == "em") {
      if (lambda > 0) warning("'lambda' is not used by method 'em'")
      st <- cpp_ls_stats(cc, yy, D, nctx, s)
      th0 <- cpp_ls_solve(st$G, st$R, P, 1e-6 * max(1, max(st$G)))$theta
      th0 <- pmax(th0, 1e-3)
      for (u in seq_len(nctx)) {
        m <- matrix(th0[, , u], p, s)
        th0[, , u] <- m / rowSums(m)
      }
      res <- cpp_em(cc, yy, D, th0, as.integer(ctrl$maxit), ctrl$tol)
      coef <- res$theta
      iter <- res$iter
      npar <- nctx * (s - 1) * p
    } else {
      link <- "softmax"
      b0 <- array(0, c(p, s, nctx))
      for (u in seq_len(nctx)) {
        lr <- log(freq[u, ] / freq[u, s])
        b0[, , u] <- matrix(lr, p, s, byrow = TRUE)
      }
      res <- cpp_softmax(cc, yy, D, b0, P, lambda, as.integer(ctrl$maxit), ctrl$tol)
      coef <- res$beta
      edf <- res$edf
      iter <- res$iter
      npar <- sum(edf)
    }
  }
  coef <- array(coef, dim = dim(coef),
                dimnames = list(.basis_names(basis), states, ctxn))

  model <- structure(list(call = cl, states = states, order = order, length = n,
                          N = N, alpha = alpha, degree = degree, smoothness = smoothness,
                          method = method,
                          update = if (method %in% c("hermite", "sequential")) update,
                          nar = if (method %in% c("hermite", "sequential")) nar,
                          lambda = lambda, pen.order = pen.order, basis = basis,
                          link = link, coef = coef, npar = npar, edf = edf,
                          nobs = nrow(dat), nseq = length(sequences),
                          rcond = rcond, criterion = crit, iter = iter,
                          init.estim = NULL),
                     class = "sdmm")
  P <- .trans_rows(model, x, dat$ctx)
  pt <- P[cbind(seq_len(nrow(dat)), dat$y)]
  model$loglik <- if (any(pt <= 0)) -Inf else sum(log(pt))
  model$negative <- .count_negative(model)
  ## law of the first k letters
  if (order > 0) {
    if (identical(init.estim, "stationary")) {
      model$init.estim <- getStationaryLaw(model, order)
    } else {
      model$init.estim <- .init_law(init.estim, sequences, states, order)
    }
  }
  model
}

## Proportion of negative entries of the raw (identity link) transition matrices
.count_negative <- function(model, npos = 501L) {
  if (model$link != "identity") return(0)
  t <- unique(round(seq(0, model$length, length.out = npos)))
  A <- .trans_array(model, t, raw = TRUE)
  mean(A < -1e-12)
}
