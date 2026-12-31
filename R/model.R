## Model objects: spline DMMs (class sdmm) and DMMs given by a function (class fdmm)
## =====================================================================

#' Spline Drifting Markov Model with Given Parameters
#'
#' @description Creates an object of class \code{sdmm} from its B-spline coefficient
#'   matrices, for instance to simulate sequences from a known model.
#'
#' @details The model is \eqn{\Pi_{t/n} = \sum_{j=1}^{p} B_j(t/n) \Theta_j} (identity link)
#'   or \eqn{\Pi_{t/n}(u, \cdot) = \mathrm{softmax}(\sum_j B_j(t/n) \Theta_j(u, \cdot))}
#'   (softmax link), where \eqn{B_1, \ldots, B_p} is the B-spline basis of
#'   \code{\link{spline_basis}}. With the identity link and stochastic matrices
#'   \eqn{\Theta_j}, \eqn{\Pi_{t/n}} is stochastic for all \eqn{t}.
#'
#' @param states Vector of the states.
#' @param order Order \eqn{k}.
#' @param coef List of \eqn{p} matrices \eqn{|E|^k \times |E|} (coefficients in the B-spline
#'   basis), or array \eqn{p \times |E| \times |E|^k} as returned by \code{coef()} for a model
#'   fitted in this basis (see \code{\link{coef.sdmm}}). With the identity link, the rows of the
#'   matrices must sum to one; a warning is given if some entries are negative.
#' @param length Model length \eqn{n} (positions \eqn{0, \ldots, n}).
#' @param N Number of segments (uniform knots).
#' @param degree Degree of the spline.
#' @param knots Optional interior knots (overrides \code{N}).
#' @param smoothness Continuity order at the knots (default \eqn{d-1}).
#' @param link \code{"identity"} or \code{"softmax"}.
#' @param init Law of the first \eqn{k}-word (default: stationary law of \eqn{\Pi_{(k-1)/n}}).
#' @return An object of class \code{sdmm}, which can be simulated, plotted and evaluated on
#'   sequences (\code{logLik(object, sequences)}). It was not estimated: it has no training
#'   sequences, hence no log-likelihood of its own, and \code{\link{boot_sdmm}} refuses it.
#' @author Nicolas Vergne
#' @export
#' @examples
#' E <- c("a", "c", "g", "t")
#' P1 <- matrix(0.25, 4, 4)
#' P2 <- matrix(c(.7, .1, .1, .1), 4, 4, byrow = TRUE)
#' m <- sdmm(E, 1, coef = list(P1, P2, P1, P2, P1), length = 10000, N = 2, degree = 3)
#' transition_matrix(m, 2500)
#' x <- simulate(m, seed = 1)
sdmm <- function(states, order, coef, length, N = 4, degree = 3, knots = NULL,
                 smoothness = degree - 1, link = c("identity", "softmax"), init = NULL) {
  link <- match.arg(link)
  .check_states(states)
  .check_order(order, states)
  if (!.is_valid_integer(length) || length < 1) stop("'length' must be a positive integer")
  if (!.is_valid_integer(degree) || degree < 0) stop("'degree' must be a non-negative integer")
  .check_smoothness(smoothness, degree)
  s <- length(states)
  nctx <- s^order
  alpha <- .make_knots(N, knots)
  N <- length(alpha) - 1L
  basis <- list(type = "bspline", alpha = alpha, degree = degree, smoothness = smoothness)
  p <- .spline_dim(N, degree, smoothness)
  if (is.array(coef) && length(dim(coef)) == 3L) {
    b <- dimnames(coef)[[1]]
    if (!is.null(b) && !all(grepl("^B[0-9]+$", b)))
      stop("'coef' must contain coefficients in the B-spline basis; these ones are in the basis (",
           paste(utils::head(b, 3L), collapse = ", "), ", ...): see ?coef.sdmm")
    if (!all(dim(coef) == c(p, s, nctx)))
      stop("'coef' must be an array ", p, " x ", s, " x ", nctx, " or a list of ", p, " matrices")
    coef <- lapply(seq_len(p), function(j) t(matrix(coef[j, , ], s, nctx)))
  }
  if (!is.list(coef) || length(coef) != p)
    stop("'coef' must be a list of ", p, " matrices (dimension of the spline space)")
  ctxn <- .get_mers(order, states)
  arr <- array(0, c(p, s, nctx), dimnames = list(.basis_names(basis), states, ctxn))
  for (j in seq_len(p)) {
    M <- as.matrix(coef[[j]])
    if (!is.numeric(M) || !all(dim(M) == c(nctx, s)))
      stop("Each coefficient matrix must be ", nctx, " x ", s)
    if (any(!is.finite(M))) stop("Coefficient matrix ", j, " has missing or infinite values")
    if (link == "identity" && any(abs(rowSums(M) - 1) > 1e-6))
      stop("The rows of the coefficient matrix ", j, " do not sum to one")
    if (link == "identity" && any(M < 0))
      warning("Coefficient matrix ", j, " is not stochastic (negative entries)")
    arr[j, , ] <- t(M)
  }
  model <- structure(list(call = match.call(), states = states, order = order,
                          length = length, N = N, alpha = alpha, degree = degree,
                          smoothness = smoothness, method = "given", basis = basis,
                          link = link, coef = arr, npar = nctx * (s - 1) * p,
                          lambda = 0, init.estim = NULL),
                     class = "sdmm")
  if (order > 0) model$init.estim <- if (is.null(init)) stationary_law(model, order - 1L)
                                     else .check_init(init, s^order, .get_mers(order, states))
  model
}


#' Drifting Markov Model Given by a Function
#'
#' @description Creates an object of class \code{fdmm}: a non-homogeneous Markov chain
#'   whose transition matrix at position \eqn{t} is \code{Pi(t/n)}. Used to define
#'   the true model of simulation experiments (any smooth or non-smooth drift).
#'
#' @param states Vector of the states.
#' @param order Order \eqn{k}.
#' @param length Model length \eqn{n}.
#' @param Pi A function of \eqn{x \in [0,1]} returning a \eqn{|E|^k \times |E|}
#'   stochastic matrix; it is checked at 11 equally spaced positions \eqn{x}, then at each
#'   position used.
#' @param init Law of the first \eqn{k}-word (default: stationary law of \eqn{\Pi_{(k-1)/n}}).
#' @return An object of class \code{fdmm}.
#' @author Nicolas Vergne
#' @export
#' @examples
#' E <- c("a", "c", "g", "t")
#' Pi <- function(x) {
#'   p <- c(0.25 + 0.15 * sin(2 * pi * x), 0.25, 0.25, 0.25 - 0.15 * sin(2 * pi * x))
#'   matrix(p, 4, 4, byrow = TRUE)
#' }
#' truth <- fdmm(E, 1, 20000, Pi)
#' x <- simulate(truth, seed = 1)
#' fit <- fit_sdmm(x, 1, E, N = 4, method = "bspline")
#' pi_distance(fit, truth)$mean
fdmm <- function(states, order, length, Pi, init = NULL) {
  .check_states(states)
  .check_order(order, states)
  if (!.is_valid_integer(length) || length < 1) stop("'length' must be a positive integer")
  if (!is.function(Pi)) stop("'Pi' must be a function")
  s <- length(states)
  for (x in (0:10) / 10) .check_stochastic(as.matrix(Pi(x)), s^order, s, paste0("Pi(", x, ")"))
  model <- structure(list(states = states, order = order, length = length, Pi = Pi,
                          method = "function", init.estim = NULL),
                     class = "fdmm")
  if (order > 0) model$init.estim <- if (is.null(init)) stationary_law(model, order - 1L)
                                     else .check_init(init, s^order, .get_mers(order, states))
  model
}

#' @rdname fdmm
#' @param x An object.
#' @param ... Not used.
#' @export
print.fdmm <- function(x, ...) {
  cat("Drifting Markov model given by a function\n")
  cat("  states:", paste(x$states, collapse = " "), "\n")
  cat("  order:", x$order, "   length n:", x$length, "\n")
  invisible(x)
}
