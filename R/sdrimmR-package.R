## sdrimmR-package
## =====================================================================

#' sdrimmR: drifting Markov models with polynomial splines
#'
#' @description Estimation, simulation and comparison of drifting Markov models
#' (DMMs) whose transition matrix varies along the sequence as a polynomial
#' spline. A DMM of order \eqn{k} on a state space \eqn{E} is a non-homogeneous
#' Markov chain \eqn{X_0, \ldots, X_n} with transition matrices
#' \eqn{\Pi_{t/n}(u, v) = P(X_t = v \mid X_{t-k} \ldots X_{t-1} = u)}. In the polynomial
#' DMMs of Vergne (2008) (package \pkg{drimmR}), \eqn{t \mapsto \Pi_{t/n}} is a
#' polynomial of degree \eqn{d}; here it is a spline of degree \eqn{d} with
#' \eqn{N} pieces (\eqn{N-1} interior knots):
#' \deqn{\Pi_{t/n} = \sum_{j=1}^{p} B_j(t/n)\, \Theta_j}
#' where \eqn{B_1, \ldots, B_p} is a basis of the spline space.
#'
#' The main function is \code{\link{fitsdmm}}. It provides the least squares estimators of
#' the models SpM, SpH and Spl of the thesis of N. Vergne (2008, chapter "Splines"), also
#' implemented in the C++ software DRIMM 2.8 (\url{https://github.com/nicolasv-dev/drimmC})
#' and its web interface WebDRIMM (\url{https://github.com/nicolasv-dev/webdrimm})
#' (methods \code{"global"}, \code{"hermite"} and \code{"sequential"}) and three other estimators
#' (\code{"bspline"}: penalized least squares in a B-spline basis, \code{"em"}:
#' maximum likelihood under stochasticity constraints, \code{"softmax"}: penalized
#' maximum likelihood with a multinomial logistic link).
#'
#' @examples
#' data(lambda)
#' E <- c("a", "c", "g", "t")
#' sel <- selectsdmm(lambda[1:20001], 1, E, N = 1:4, criterion = "AIC")
#' sel$table
#' plot(sel$best, sequences = lambda[1:20001], window = 1000)
#'
#' @references
#' \insertRef{Ver08}{sdrimmR}
#'
#' \insertRef{VergneThese}{sdrimmR}
#'
#' \insertRef{BaVe2018}{sdrimmR}
#'
#' \insertRef{EilersMarx1996}{sdrimmR}
#'
#' @importFrom Rdpack reprompt
#' @importFrom Rcpp sourceCpp
#' @importFrom stats logLik AIC BIC nobs
#' @useDynLib sdrimmR, .registration = TRUE
"_PACKAGE"
