## Model fitting
## =====================================================================

#' Estimation of a Drifting Markov Model with Polynomial Splines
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
#' the polynomial DMM of Vergne (2008) (\code{fit_dmm()} in \pkg{drimmR}, \code{fitdmm()} before its version 1.2.1) is recovered.
#' All criteria decouple over the contexts \eqn{u}. The estimators are:
#' \describe{
#'   \item{\code{"global"}}{least squares \eqn{\sum_t \sum_v (\Pi_{t/n}(u,v) - 1_{X_t = v})^2 1_{u}}
#'     in the power basis \eqn{\Pi^i_{t/n} = \sum_j (t/n)^j M^i_j} on each segment, the
#'     \eqn{d(N-1)} continuity constraints being handled by Lagrange multipliers:
#'     one linear system of size \eqn{N(d+1) + d(N-1)} per context. The rows of the
#'     estimated matrices sum to one, but entries may be negative.}
#'   \item{\code{"hermite"}}{\eqn{C^1}
#'     cubic splines written in the Hermite basis (value \eqn{A_i} and derivative
#'     \eqn{S_i} at each knot), estimated by \code{nar} back-and-forth sweeps: after an
#'     initialization on the first segment, the parameters of each knot are
#'     re-estimated in turn, the others being fixed. With \code{update = "two-sided"}
#'     (default), after one one-sided
#'     forward sweep that initializes all the knots, the value and the derivative at each knot
#'     are re-estimated with the data of both adjacent segments (block Gauss-Seidel
#'     algorithm, knots \eqn{0, \ldots, N} then \eqn{N, \ldots, 0} at each sweep),
#'     which converges to the least squares estimator of the \eqn{C^1} cubic splines
#'     (\code{method = "bspline", degree = 3, smoothness = 1}). With
#'     \code{update = "one-sided"} (original version of the thesis), each knot is estimated
#'     with the data of a single adjacent segment; the iterations then do not converge.}
#'   \item{\code{"sequential"}}{cubic polynomials in the power basis estimated segment after segment, the value
#'     and the derivative at the knot shared with the previous (forward sweep) or the next
#'     (backward sweep) segment being imposed (\eqn{6 \times 6} systems). With
#'     \code{update = "two-sided"}, the two segments adjacent to each knot are re-estimated
#'     jointly (same algorithm as the two-sided Hermite version, in the power basis).}
#'   \item{\code{"bspline"}}{penalized least squares in the B-spline basis of the
#'     splines of degree \eqn{d} and smoothness \eqn{C^r}:
#'     \eqn{\Theta(u) = (G_u + \lambda P)^{-1} R_u}, where \eqn{G_u} is the Gram matrix of
#'     the B-splines, \eqn{R_u} the cross products with the indicators and \eqn{P} the
#'     difference penalty of order \code{pen_order} (P-splines). With \eqn{\lambda = 0}
#'     and \eqn{r = d-1}, this is the same estimator as \code{"global"}, computed in a
#'     well conditioned basis. Rows sum to one. For a polynomial DMM (\eqn{N = 1}) without
#'     penalty, the estimator is computed in the orthonormal shifted Legendre basis
#'     (\code{basis$type} is then \code{"legendre"}): the least squares system is well
#'     conditioned for any degree, whereas it becomes ill conditioned in the power and
#'     Bernstein bases beyond a degree of about 10. The B-spline basis, being local, stays
#'     well conditioned for any number of segments. The computing time is linear in the length of
#'     the sequences. It is not linear in the number of segments: the \eqn{p \times p} Gram matrix
#'     (\eqn{p = N + d} for \eqn{r = d - 1}) of each context is stored in full, and the effective
#'     number of parameters needs \eqn{p} linear systems, so that the memory grows as \eqn{p^2} and the
#'     time faster than \eqn{p^2} for large \eqn{p}. A few hundred segments cost
#'     less than a second, a thousand about one second, for four states and \eqn{k = 1}.}
#'   \item{\code{"em"}}{maximum likelihood under the constraints that the B-spline
#'     coefficient matrices \eqn{\Theta_j} are stochastic: since the B-splines are
#'     non-negative and sum to one, \eqn{\Pi_{t/n} = \sum_j B_j(t/n) \Theta_j} is then a
#'     mixture of stochastic matrices, hence always a transition matrix. EM algorithm; a warning
#'     is given if it has not converged after \code{control$maxit} iterations.}
#'   \item{\code{"softmax"}}{penalized maximum likelihood with a multinomial
#'     logistic link: \eqn{\Pi_{t/n}(u, \cdot) = \mathrm{softmax}(\sum_j B_j(t/n)
#'     \beta_j(u, \cdot))} (last state as reference), penalty
#'     \eqn{\lambda/2 \sum_v \beta_{\cdot v}' P \beta_{\cdot v}}. Newton-Raphson. The
#'     coefficients of the last state being 0, the penalty applies to the logarithms of the ratios
#'     \eqn{\Pi_{t/n}(u, v) / \Pi_{t/n}(u, w)}, \eqn{w} the last state of \code{states}. With
#'     \eqn{\lambda > 0}, the penalized fit, its effective number of parameters, AIC and BIC
#'     therefore depend on the choice of the reference state, i.e., on the last element of
#'     \code{states}; without penalty, they do not. Keep the same order of the states for all the
#'     models that are compared.}
#' }
#'
#' Negative estimates. The least squares estimators (identity link, methods \code{"bspline"},
#' \code{"global"}, \code{"hermite"} and \code{"sequential"}) give rows of sum one, but some entries
#' of the estimated \eqn{\Pi_{t/n}} may be negative. They are set to zero and the rows
#' renormalized when the transition matrices are used (see \code{\link{transition_matrix}});
#' \code{print()} gives their proportion. If an observed transition has then the probability 0,
#' the log-likelihood is \code{-Inf} and a warning is given (see \code{\link{logLik.sdmm}}).
#'
#' Contexts never observed. The sequences give no information on the transition probabilities from
#' a context \eqn{u} that they do not contain, which is frequent for high orders. For all the
#' methods, its row is uniform, \eqn{\Pi_{t/n}(u, v) = 1/|E|}, it is not counted in the
#' number of parameters, and a warning names these contexts (component \code{unseen}). For a
#' context observed at too few positions to determine the spline, the least squares estimators give
#' the solution of minimal deviation from the uniform law, and only the dimension determined by the
#' data is counted. The order is limited in practice by the default initial law, the stationary
#' law of the words of length \eqn{k}: see \code{\link{stationary_law}}.
#'
#' Several sequences (same conventions as \code{drimmR::fit_dmm}).
#' The sequence \eqn{h}, \eqn{X_0, \ldots, X_{m_h}}, is the beginning (or the whole) of a
#' drifting Markov chain of size \eqn{n_h \geq m_h}, and the transition into \eqn{X_t} has
#' the position \eqn{x = t / n_h}; the positions are real numbers of \eqn{[0, 1]}, they need
#' not coincide between sequences. The sizes \eqn{n_h} cover the four settings of Barbu and
#' Vergne (2019):
#' \describe{
#'   \item{(b1) complete sequences of chains of the same size:}{all the options coincide.}
#'   \item{(b2) incomplete sequences of chains of the same size \eqn{n}:}{absolute positions.
#'     \code{positions = "absolute"} (default of \code{fit_method = "sum"}) takes for \eqn{n} the
#'     length of the longest sequence minus one, as in \code{drimmR}: position \eqn{t} has the
#'     same meaning in all the sequences, and a sequence shorter than the longest one only
#'     informs the beginning of the drift. \code{model_length = n} gives a larger common size.}
#'   \item{(b3) complete sequences of chains of different sizes:}{relative positions
#'     \eqn{x = t / m_h}, \code{positions = "relative"} (default of \code{fit_method = "mean"}):
#'     the drift is described on a common relative scale (beginning, middle, end) for sequences
#'     of different lengths, such as genes, UTRs or the two replichores of a bacterial
#'     chromosome.}
#'   \item{(b4) incomplete sequences of chains of different, known sizes:}{\code{model_length =
#'     c(n_1, ..., n_H)}.}
#' }
#' In each setting, the sequences are combined by \code{fit_method}: \code{"sum"} (default)
#' sums the criteria over the sequences; \code{"mean"} fits each
#' sequence alone (with its size \eqn{n_h}) and averages the coefficients of the splines:
#' mean of the transition matrices for the identity link, mean on
#' the logit scale for \code{"softmax"}; each sequence must then be long enough to be fitted
#' alone, a context is averaged over the sequences that contain it, and \code{npar} is the mean of the numbers of parameters of the fits. For instance,
#' \code{fit_method = "sum", positions = "relative"} estimates the model of the setting (b3)
#' from all the sequences at once. The fitted model has the length \eqn{n = \max_h n_h};
#' \code{logLik()}, \code{cv_sdmm()} and \code{boot_sdmm()} use the size \eqn{n_h} of each
#' sequence (with one size per sequence, \code{logLik()} needs the sequences used for the fit,
#' in the same order).
#'
#' @param sequences A character vector or a list of character vectors.
#' @param order Order \eqn{k \geq 0} of the Markov chain.
#' @param states Vector of the states (alphabet).
#' @param N Number of segments (uniform knots \eqn{i/N}).
#' @param degree Degree \eqn{d} of the spline (forced to 3 for \code{"hermite"} and
#'   \code{"sequential"}).
#' @param method \code{"bspline"} (default), \code{"global"}, \code{"hermite"},
#'   \code{"sequential"}, \code{"em"} or \code{"softmax"}.
#' @param knots Optional vector of interior knots in \eqn{(0,1)} (overrides \code{N}; a repeated
#'   value counts once).
#' @param smoothness Order \eqn{r} of continuity at the knots for the B-spline methods
#'   (default \eqn{d - 1}; \eqn{-1} gives independent polynomials on the segments).
#' @param lambda Penalty parameter (\code{"bspline"} and \code{"softmax"}; a warning is given for
#'   the other methods, which do not use it).
#' @param pen_order Order of the difference penalty, a positive integer. There is no penalty if it is
#'   not smaller than the dimension \eqn{p} of the spline space.
#' @param nar Number of back-and-forth sweeps (\code{"hermite"}, \code{"sequential"}).
#' @param update For \code{"hermite"} and \code{"sequential"}: \code{"two-sided"} (default; each
#'   knot is re-estimated with its two adjacent segments, block Gauss-Seidel algorithm), or \code{"one-sided"} (original version, one adjacent
#'   segment; this version does not converge and is kept for comparison only).
#' @param init_estim Initial law, i.e., law of the word \eqn{X_0 \cdots X_{k-1}} of the first
#'   \eqn{k} letters, as in \code{drimmR}: \code{"stationary"} (default: stationary law, on the
#'   words of length \eqn{k}, of \eqn{\Pi_{(k-1)/n}}, the transition matrix at the position of
#'   the last letter of the word, as in \code{drimmR}), \code{"mle"} (frequencies of the
#'   first \eqn{k}-words of the sequences; a Dirac mass for a single sequence), \code{"freq"}
#'   (frequencies of all the \eqn{k}-words), \code{"prod"} (product of the frequencies of the
#'   letters), \code{"unif"} or a probability vector of length \eqn{|E|^k} (words in the order of
#'   \code{states}, last letter varying fastest).
#' @param subset Optional logical vector, one value per transition (transitions \eqn{X_{t-k}
#'   \cdots X_{t-1} \to X_t}, \eqn{t = k, \ldots, n}, of the sequences in turn): only the
#'   transitions with \code{TRUE} are used for the estimation (used by \code{\link{cv_sdmm}}).
#'   Missing values are refused.
#' @param positions \code{"absolute"} (default for \code{fit_method = "sum"}) or
#'   \code{"relative"} (default for \code{fit_method = "mean"}): normalization of the
#'   positions of several sequences of different lengths. Ignored if \code{model_length} is
#'   given; see Details.
#' @param fit_method For several sequences, \code{"sum"} (default, criteria summed over the
#'   sequences) or \code{"mean"} (mean of the estimators of the sequences); see Details.
#' @param model_length Size(s) of the drifting Markov chain(s) of which the sequences are the
#'   beginning: one integer \eqn{n} common to all the sequences (at least the length of the
#'   longest one minus one) or one integer \eqn{n_h} per sequence (at least its length minus
#'   one). Give either \code{positions} or \code{model_length}; see Details.
#' @param ... Former names of the arguments, still accepted: \code{init.estim}, \code{fit.method},
#'   \code{pen.order} and \code{model.size} (now \code{model_length}). Anything else is an error.
#' @param control List: \code{maxit} (maximal number of iterations, default 1000) and \code{tol}
#'   (relative change of the criterion, default 1e-9) for the methods \code{"em"} and
#'   \code{"softmax"}. A warning is given if \code{maxit} is reached.
#'
#' @return An object of class \code{sdmm}: a list with components \code{states},
#'   \code{order}, \code{length} (\eqn{n}), \code{N}, \code{alpha} (knots),
#'   \code{degree}, \code{smoothness}, \code{method}, \code{link}, \code{basis},
#'   \code{coef} (array \eqn{p \times |E| \times |E|^k} of the coefficients in the basis, see
#'   \code{\link{coef.sdmm}}),
#'   \code{npar} (number of free parameters, or effective number for penalized
#'   estimators; the contexts never observed are not counted), \code{unseen} (these contexts),
#'   \code{converged} (\code{"em"} and \code{"softmax"}), \code{loglik}, \code{nobs} (number of states of the sequences, used by BIC, as
#'   in \code{drimmR}), \code{init.estim}, \code{rcond}
#'   (reciprocal condition numbers of the linear systems), \code{criterion}
#'   (least squares criterion along the iterations, \code{"hermite"}), \code{positions}
#'   (\code{"absolute"}, \code{"relative"} or \code{"given"}), \code{model.sizes} (sizes
#'   \eqn{n_h}), \code{fit.method} and \code{seqlengths} (lengths of the sequences), \code{rss} (least squares criterion: residual
#'   sum of squares of the indicators of the observed states), \code{ntrans} (number of
#'   transitions) and \code{gcv} (generalized cross-validation, see \code{\link{select_sdmm}}).
#' @author Nicolas Vergne
#' @references
#' \insertRef{Ver08}{sdrimmR}
#'
#' \insertRef{VergneThese}{sdrimmR}
#'
#' \insertRef{EilersMarx1996}{sdrimmR}
#' @seealso \code{\link{select_sdmm}}, \code{\link{transition_matrix}},
#'   \code{\link{plot.sdmm}}, \code{\link{coef.sdmm}}
#' @export
#' @examples
#' data(lambda)
#' x <- lambda[1:10001]
#' m1 <- fit_sdmm(x, order = 1, states = c("a", "c", "g", "t"), N = 4, method = "global")
#' m2 <- fit_sdmm(x, order = 1, states = c("a", "c", "g", "t"), N = 4, method = "bspline")
#' max(abs(transition_matrix(m1, 5000) - transition_matrix(m2, 5000)))
#' m3 <- fit_sdmm(x, order = 1, states = c("a", "c", "g", "t"), N = 8, method = "softmax",
#'               lambda = 10)
#' m3
#' ## two sequences of different lengths on a common relative scale
#' m4 <- fit_sdmm(list(lambda[1:8001], lambda[20001:24001]), 1, c("a", "c", "g", "t"),
#'               N = 2, positions = "relative")
#' m4$seqlengths
#' ## settings (b1) to (b4) for two sequences of lengths 3001 and 2001 (see Details)
#' x1 <- lambda[1:3001]; x2 <- lambda[5001:7001]
#' E <- c("a", "c", "g", "t")
#' m_abs  <- fit_sdmm(list(x1, x2), 1, E, N = 2)                         # (b2) n = 3000
#' m_rel  <- fit_sdmm(list(x1, x2), 1, E, N = 2, positions = "relative") # (b3)
#' m_mean <- fit_sdmm(list(x1, x2), 1, E, N = 2, fit_method = "mean")   # (b3), mean
#' m_big  <- fit_sdmm(list(x1, x2), 1, E, N = 2, model_length = 6000)     # (b2) n = 6000
#' m_b4   <- fit_sdmm(list(x1, x2), 1, E, N = 2, model_length = c(4000, 2500))  # (b4)
#' m_b4$model.sizes
#' sapply(list(absolute = m_abs, relative = m_rel, mean = m_mean, n6000 = m_big, b4 = m_b4),
#'        function(m) transition_matrix(m, pos = 0)["a", "a"])
#' logLik(m_b4, list(x1, x2))
fit_sdmm <- function(sequences, order, states, N = 4, degree = 3,
                    method = c("bspline", "global", "hermite", "sequential", "em", "softmax"),
                    knots = NULL, smoothness = degree - 1, lambda = 0, pen_order = 2,
                    nar = 10, update = c("two-sided", "one-sided"),
                    init_estim = "stationary", positions = NULL,
                    subset = NULL, control = list(), fit_method = c("sum", "mean"),
                    model_length = NULL, ...) {
  cl <- match.call()
  .former_args(list(init.estim = "init_estim", fit.method = "fit_method",
                    pen.order = "pen_order", model.size = "model_length"), ...)
  method <- match.arg(method)
  update <- match.arg(update)
  fit_method <- match.arg(fit_method)
  if (!is.null(model_length) && !is.null(positions))
    stop("Give either 'positions' or 'model_length', not both")
  positions.arg <- positions
  if (is.null(positions)) positions <- if (fit_method == "mean") "relative" else "absolute"
  positions <- match.arg(positions, c("absolute", "relative"))
  .check_states(states)
  sequences <- .check_sequences(sequences, states)
  .check_order(order, states)
  if (!.is_valid_integer(degree) || degree < 0) stop("'degree' must be a non-negative integer")
  if (!is.numeric(lambda) || length(lambda) != 1 || !is.finite(lambda) || lambda < 0)
    stop("'lambda' must be a finite number >= 0")
  if (!.is_valid_integer(nar) || nar < 1 || nar > 1e5)
    stop("'nar' must be a positive integer (at most 1e5)")
  if (!.is_valid_integer(pen_order) || pen_order < 1) stop("'pen_order' must be a positive integer")
  ctrl <- .check_control(control)
  init_estim <- .match_init(init_estim)
  if (is.numeric(init_estim)) .check_init(init_estim, length(states)^order, name = "init_estim")
  force(smoothness)
  if (lambda > 0 && !(method %in% c("bspline", "softmax"))) {
    warning("'lambda' is not used by method '", method, "'")
    lambda <- 0
  }
  s <- length(states)
  nctx <- s^order
  ## sizes n_h of the chains of which the sequences are the beginning: the transition into X_t
  ## of the sequence h has the position t / n_h
  sizes <- .model_sizes(sequences, positions, model_length)
  if (!is.null(model_length)) positions <- if (length(model_length) == 1L) "absolute" else "given"
  n <- max(sizes)
  if (n < 1) stop("Sequences are too short")
  if (fit_method == "mean" && length(sequences) > 1L)
    return(.fit_mean_sdmm(cl, sequences, order, states, N, degree, method, knots, smoothness,
                          lambda, pen_order, nar, update, init_estim, subset, ctrl, sizes,
                          positions, positions.arg, model_length))
  ntot <- sum(lengths(sequences))
  if (is.null(knots) && .is_valid_integer(N) && N > ntot)
    stop("Too many segments: N must be at most the number of states of the sequences (", ntot, ")")
  if (degree >= ntot) stop("'degree' is too high for sequences of ", ntot, " states")
  alpha <- .make_knots(N, knots)
  N <- length(alpha) - 1L
  if (method %in% c("hermite", "sequential")) {
    if (degree != 3) message("Method '", method, "': degree set to 3")
    degree <- 3L
    smoothness <- 1L
  }
  if (method == "global") smoothness <- degree - 1L
  .check_smoothness(smoothness, degree)
  if (method == "global" && degree == 0) smoothness <- -1L

  dat <- .prepare_data(sequences, states, order)
  if (is.null(dat) || nrow(dat) == 0) stop("No transition observed")
  if (!is.null(subset)) {
    if (!is.logical(subset) || length(subset) != nrow(dat) || anyNA(subset))
      stop("'subset' must be a logical vector with one value per transition (", nrow(dat),
           "), without missing values")
    dat <- dat[subset, , drop = FALSE]
    if (nrow(dat) == 0) stop("No transition in 'subset'")
  }
  seqlengths <- lengths(sequences)
  x <- .normalized_positions(dat, sizes)
  cc <- dat$ctx - 1L
  yy <- dat$y - 1L
  ctxn <- .get_mers(order, states)
  link <- "identity"
  rcond <- NULL; crit <- NULL; edf <- NULL; iter <- NULL; converged <- NULL
  ## contexts observed in the sequences: the others have uniform transition probabilities,
  ## whatever the method, and are not counted in the number of parameters
  seen <- tabulate(cc + 1L, nctx) > 0
  .warn_unseen(ctxn[!seen], "in the sequences (uniform transition probabilities, ",
               "not counted in the number of parameters)")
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
  ## polynomial DMM (one segment, no penalty): same estimator, computed in the orthonormal
  ## Legendre basis, whose least squares system is well conditioned for any degree
  legendre <- method == "bspline" && N == 1L && lambda == 0
  if (legendre) basis$type <- "legendre"
  pdim <- .spline_dim(N, degree, smoothness)
  ## number of free parameters of each context without penalty: dimension of the spline space,
  ## or less if the positions at which the context is observed do not determine the spline
  ranks <- function() {
    st <- if (N == 1L) cpp_ls_stats_legendre(cc, yy, x, degree, nctx, s)
          else cpp_ls_stats_local(cc, yy, x, .full_knots(alpha, degree, smoothness), degree + 1L, nctx, s)
    cpp_ls_solve(st$G, st$R, matrix(0, pdim, pdim), 0, rep(0, pdim))$edf
  }

  if (method == "global") {
    res <- cpp_global_power(cc, yy, x, alpha, degree, nctx, s)
    coef <- res$coef
    rcond <- res$rcond
    edf <- ranks()
    rcond[!seen] <- NA
    ## (a singular system due to a context observed at too few positions is not a problem of
    ## conditioning of the power basis)
    full <- round(edf) == pdim
    if (any(rcond[full] < 1e-10))
      warning("Method 'global': ill-conditioned system (reciprocal condition number ",
              signif(min(rcond[full]), 2), "), the estimates may be inaccurate; ",
              "use method = \"bspline\" (B-splines, or Legendre polynomials for N = 1)")
    npar <- round((s - 1) * sum(edf))
  } else if (method == "hermite") {
    res <- cpp_hermite(cc, yy, x, alpha, nctx, s, as.integer(nar),
                       as.integer(update == "two-sided"), freq)
    coef <- res$coef
    crit <- res$criterion
    edf <- ranks()
    npar <- round((s - 1) * sum(edf))
  } else if (method == "sequential") {
    res <- cpp_sequential(cc, yy, x, alpha, nctx, s, as.integer(nar),
                          as.integer(update == "two-sided"))
    coef <- res$coef
    rcond <- res$rcond
    rcond[!seen] <- NA
    edf <- ranks()
    npar <- round((s - 1) * sum(edf))
  } else {
    ## method "bspline": B-splines evaluated locally, without the n x p design matrix used by
    ## EM and softmax (the p x p Gram matrix of each context is stored in full)
    D <- if (method == "bspline") NULL else .design(basis, x)
    p <- if (is.null(D)) pdim else ncol(D)
    P <- .penalty_matrix(p, pen_order)
    if (method == "bspline") {
      st <- if (legendre) cpp_ls_stats_legendre(cc, yy, x, degree, nctx, s)
            else cpp_ls_stats_local(cc, yy, x, .full_knots(alpha, degree, smoothness), degree + 1L, nctx, s)
      sol <- cpp_ls_solve(st$G, st$R, P, lambda, .basis_one(basis))
      coef <- sol$theta
      rcond <- sol$rcond
      rcond[!seen] <- NA
      edf <- sol$edf
      npar <- (s - 1) * sum(edf)
      if (lambda == 0) npar <- round(npar)
    } else if (method == "em") {
      st <- cpp_ls_stats(cc, yy, D, nctx, s)
      th0 <- cpp_ls_solve(st$G, st$R, P, 1e-6 * max(1, max(st$G)), .basis_one(basis))$theta
      th0 <- pmax(th0, 1e-3)
      for (u in seq_len(nctx)) {
        m <- matrix(th0[, , u], p, s)
        th0[, , u] <- m / rowSums(m)
      }
      res <- cpp_em(cc, yy, D, th0, as.integer(ctrl$maxit), ctrl$tol)
      coef <- res$theta
      iter <- res$iter
      converged <- all(res$conv == 1)
      edf <- ranks()
      npar <- round((s - 1) * sum(edf))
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
      converged <- all(res$conv == 1)
      npar <- sum(edf)
    }
    if (isFALSE(converged))
      .warn("maxit", "Method '", method, "': no convergence after ", ctrl$maxit, " iterations for ",
            sum(res$conv != 1), " of the ", nctx, " contexts; increase 'control$maxit'")
  }
  coef <- array(coef, dim = dim(coef),
                dimnames = list(.basis_names(basis), states, ctxn))

  model <- structure(list(call = cl, states = states, order = order, length = n,
                          N = N, alpha = alpha, degree = degree, smoothness = smoothness,
                          method = method,
                          update = if (method %in% c("hermite", "sequential")) update,
                          nar = if (method %in% c("hermite", "sequential")) nar,
                          lambda = lambda, pen.order = pen_order, basis = basis,
                          link = link, coef = coef, npar = npar, edf = edf,
                          nobs = if (is.null(subset)) sum(seqlengths) else nrow(dat),
                          nseq = length(sequences),
                          positions = positions, seqlengths = seqlengths,
                          model.sizes = as.integer(sizes), fit.method = fit_method,
                          rcond = rcond, criterion = crit, iter = iter,
                          converged = converged, unseen = ctxn[!seen], control = ctrl,
                          init.type = if (is.numeric(init_estim)) "given" else init_estim,
                          subset = subset, init.estim = NULL),
                     class = "sdmm")
  .finish_sdmm(model, dat, x, sequences, init_estim)
}

## Argument 'init_estim': one of the names (possibly abbreviated) or a numeric vector
.match_init <- function(init_estim) {
  if (is.numeric(init_estim)) return(init_estim)
  types <- c("stationary", "mle", "freq", "prod", "unif")
  if (!is.character(init_estim) || length(init_estim) != 1L || is.na(pmatch(init_estim, types)))
    stop("'init_estim' must be a probability vector or one of ",
         paste0("\"", types, "\"", collapse = ", "), call. = FALSE)
  types[pmatch(init_estim, types)]
}

## Log-likelihood, least squares criterion, GCV, negative entries and initial law of a fitted
## model, the transitions 'dat' having the normalized positions 'x'
.finish_sdmm <- function(model, dat, x, sequences, init_estim) {
  s <- length(model$states)
  order <- model$order
  link <- model$link
  npar <- model$npar
  P <- .trans_rows(model, x, dat$ctx)
  pt <- P[cbind(seq_len(nrow(dat)), dat$y)]
  model$loglik <- if (any(pt <= 0)) -Inf else sum(log(pt))
  if (any(pt <= 0)) .warn_loglik(sum(pt <= 0))
  ## least squares criterion (residual sum of squares) and generalized cross-validation
  Praw <- if (link == "identity") .trans_rows(model, x, dat$ctx, raw = TRUE) else P
  Praw[cbind(seq_len(nrow(dat)), dat$y)] <- Praw[cbind(seq_len(nrow(dat)), dat$y)] - 1
  model$rss <- sum(Praw^2)
  model$ntrans <- nrow(dat)
  model$gcv <- .gcv(model$rss, model$ntrans, npar, s)
  model$negative <- .count_negative(model)
  ## law of the first k letters
  if (order > 0) {
    if (identical(init_estim, "stationary")) {
      model$init.estim <- stationary_law(model, order - 1L)
    } else {
      model$init.estim <- .init_law(init_estim, sequences, model$states, order)
    }
  }
  ## log-likelihood of the initial k-words (as in drimmR)
  model$loglik <- model$loglik + sum(.init_loglik(model, sequences))
  model
}

.warn_loglik <- function(nzero) {
  .warn("loglik", "The log-likelihood is -Inf (AIC and BIC are infinite): ", nzero, " observed transition",
        if (nzero > 1L) "s have" else " has", " an estimated probability 0, a negative estimate being set ",
        "to 0. Compare such models with the criterion \"GCV\" or cv_sdmm(), or use fewer parameters ",
        "or method = \"em\" or \"softmax\"")
}

## Proportion of negative entries of the raw (identity link) transition matrices
.count_negative <- function(model, npos = 501L) {
  if (model$link != "identity") return(0)
  t <- unique(round(seq(0, model$length, length.out = npos)))
  A <- .trans_array(model, t, raw = TRUE)
  mean(A < -1e-12)
}

## Normalized positions x = t / n_h of the transitions in 'dat' (n_h = size of the chain of the
## sequence h: n for absolute positions, length - 1 for relative positions)
.normalized_positions <- function(dat, sizes) {
  dat$t / pmax(sizes[dat$seq], 1L)
}

## Sizes n_h of the chains of the sequences, from 'positions' and 'model_length' of fit_sdmm()
.model_sizes <- function(sequences, positions, model_length) {
  own <- lengths(sequences) - 1L
  H <- length(sequences)
  if (is.null(model_length))
    return(if (positions == "relative") pmax(own, 1L) else rep(max(own), H))
  if (!is.numeric(model_length) || any(!is.finite(model_length)) || any(model_length < 1) ||
      any(model_length != round(model_length)) || any(model_length > .Machine$integer.max))
    stop("'model_length' must be a positive integer or a vector of positive integers")
  if (!(length(model_length) %in% c(1L, H)))
    stop("'model_length' must be one integer (size n common to all the sequences) or one ",
         "integer per sequence (", H, " values)")
  sizes <- as.integer(rep_len(model_length, H))
  if (any(sizes < own))
    stop("'model_length' must be at least the length of each sequence minus one: a sequence ",
         "X_0, ..., X_m is (the beginning of) a chain of size n >= m")
  sizes
}

## Sizes n_h used to evaluate a model on sequences (log-likelihood, cross-validation)
.eval_sizes <- function(x, sequences) {
  own <- lengths(sequences) - 1L
  pos <- if (is.null(x$positions)) "absolute" else x$positions
  if (pos == "relative") return(pmax(own, 1L))
  if (pos == "given") {
    if (length(sequences) != length(x$model.sizes) || any(own > x$model.sizes))
      stop("The model was fitted with one size per sequence ('model_length'): give the ",
           "sequences used for the fit, in the same order")
    return(x$model.sizes)
  }
  if (max(own) > x$length) stop("Sequence longer than the model (n + 1)")
  rep(x$length, length(sequences))
}

## fit_method = "mean": each sequence is fitted alone with the size n_h of its chain, and the
## coefficients of the splines are averaged (identity link: mean of the transition matrices;
## softmax link: mean on the logit scale)
.fit_mean_sdmm <- function(cl, sequences, order, states, N, degree, method, knots, smoothness,
                           lambda, pen_order, nar, update, init_estim, subset, ctrl, sizes,
                           positions, positions.arg, model_length) {
  H <- length(sequences)
  dat <- .prepare_data(sequences, states, order)
  if (is.null(dat) || nrow(dat) == 0) stop("No transition observed")
  if (!is.null(subset) && (!is.logical(subset) || length(subset) != nrow(dat) || anyNA(subset)))
    stop("'subset' must be a logical vector with one value per transition (", nrow(dat),
         "), without missing values")
  fits <- lapply(seq_len(H), function(h) tryCatch(
    .muffle(fit_sdmm(sequences[h], order, states, N = N, degree = degree, method = method,
            knots = knots, smoothness = smoothness, lambda = lambda, pen_order = pen_order,
            nar = nar, update = update,
            init_estim = if (is.numeric(init_estim)) init_estim else "unif",
            subset = if (is.null(subset)) NULL else subset[dat$seq == h],
            control = ctrl, model_length = sizes[h])),
    error = function(e) stop("fit_method = \"mean\": sequence ", h,
                             " cannot be fitted alone (", conditionMessage(e),
                             "); use fit_method = \"sum\"", call. = FALSE)))
  model <- fits[[1]]
  ## mean over the sequences in which the context is observed (uniform row if there is none)
  words <- dimnames(model$coef)[[3]]
  obs <- vapply(fits, function(f) !(words %in% f$unseen), logical(length(words)))
  obs <- matrix(obs, length(words), H)
  model$unseen <- words[rowSums(obs) == 0]
  .warn_unseen(model$unseen, "in the sequences (uniform transition probabilities, ",
               "not counted in the number of parameters)")
  obs[rowSums(obs) == 0, ] <- TRUE
  for (u in seq_along(words))
    model$coef[, , u] <- Reduce(`+`, lapply(fits[obs[u, ]], function(f) f$coef[, , u])) / sum(obs[u, ])
  if (!is.null(model$converged)) {
    conv <- vapply(fits, function(f) f$converged, logical(1))
    model$converged <- all(conv)
    if (!all(conv))
      .warn("maxit", "Method '", method, "': no convergence after ", ctrl$maxit, " iterations for the ",
            "sequence(s) ", paste(which(!conv), collapse = ", "), "; increase 'control$maxit'")
  }
  model$init.type <- if (is.numeric(init_estim)) "given" else init_estim
  model$npar <- mean(vapply(fits, function(f) f$npar, numeric(1)))
  model$edf <- NULL
  model$rcond <- NULL; model$criterion <- NULL; model$iter <- NULL
  model$call <- cl
  model$length <- max(sizes)
  model$nseq <- H
  model$seqlengths <- lengths(sequences)
  model$model.sizes <- as.integer(sizes)
  model$positions <- positions
  model$fit.method <- "mean"
  model$init.estim <- NULL
  model$subset <- subset
  if (!is.null(subset)) dat <- dat[subset, , drop = FALSE]
  model$nobs <- if (is.null(subset)) sum(lengths(sequences)) else nrow(dat)
  .finish_sdmm(model, dat, .normalized_positions(dat, sizes), sequences, init_estim)
}

## log mu(X_0 ... X_{k-1}) of each sequence under the initial law of the model (0 if k = 0)
.init_loglik <- function(model, sequences) {
  k <- model$order
  if (k == 0L) return(numeric(length(sequences)))
  s <- length(model$states)
  vapply(sequences, function(sq) {
    if (length(sq) < k) return(0)
    w <- .context_index(match(sq, model$states) - 1L, k, k, s)
    log(unname(model$init.estim[w]))
  }, numeric(1))
}

## Generalized cross-validation of a least squares fit of the transition matrices:
## GCV = (RSS / N) / (1 - p / (N (s - 1)))^2, N transitions, p free parameters (effective for
## P-splines), s - 1 free coordinates per transition (rows sum to one)
.gcv <- function(rss, ntrans, npar, s) {
  den <- 1 - npar / (ntrans * (s - 1))
  if (den <= 0) return(Inf)
  rss / ntrans / den^2
}
