## Model selection
## =====================================================================

#' Selection of the number of segments and of the penalty
#'
#' @description Fits spline DMMs for a grid of numbers of segments \code{N} and of
#'   penalties \code{lambda} (and possibly of degrees) and returns the log-likelihood, number of parameters,
#'   AIC and BIC of each fit.
#'
#' @param sequences A character vector or a list of character vectors.
#' @param order Order \eqn{k}.
#' @param states The state space.
#' @param N Vector of numbers of segments.
#' @param degree Vector of degrees.
#' @param lambda Vector of penalties (methods \code{"bspline"} and \code{"softmax"}).
#' @param criterion \code{"BIC"} (default), \code{"AIC"} or \code{"GCV"} (generalized
#'   cross-validation of the least squares criterion, \eqn{GCV = (RSS/N) / (1 - p / (N(s-1)))^2},
#'   with \eqn{RSS} the residual sum of squares, \eqn{N} the number of transitions and \eqn{p} the
#'   (effective) number of parameters; the natural criterion for the least squares estimators,
#'   which do not maximize the likelihood), used to choose the best model.
#' @param ... Further arguments passed to \code{\link{fitsdmm}} (\code{smoothness},
#'   \code{method}, ...).
#'   With \code{N = 1} and a vector of degrees, the polynomial DMM of \code{drimmR} is
#'   selected.
#' @return A list: \code{table} (data frame with one row per fit) and \code{best} (the
#'   best fitted model).
#' @author Nicolas Vergne
#' @export
#' @examples
#' data(lambda)
#' sel <- selectsdmm(lambda[1:20001], 1, c("a", "c", "g", "t"), N = 1:4)
#' sel$table
selectsdmm <- function(sequences, order, states, N = 1:8, degree = 3, lambda = 0,
                       criterion = c("BIC", "AIC", "GCV"), ...) {
  criterion <- match.arg(criterion)
  grid <- expand.grid(N = N, degree = degree, lambda = lambda)
  fits <- vector("list", nrow(grid))
  tab <- data.frame(grid, loglik = NA_real_, npar = NA_real_, AIC = NA_real_, BIC = NA_real_,
                    GCV = NA_real_)
  for (i in seq_len(nrow(grid))) {
    f <- fitsdmm(sequences, order, states, N = grid$N[i], degree = grid$degree[i],
                 lambda = grid$lambda[i], ...)
    fits[[i]] <- f
    tab$loglik[i] <- f$loglik
    tab$npar[i] <- f$npar
    tab$AIC[i] <- -2 * f$loglik + 2 * f$npar
    tab$BIC[i] <- -2 * f$loglik + log(f$nobs) * f$npar
    tab$GCV[i] <- f$gcv
  }
  best <- which.min(tab[[criterion]])
  list(table = tab, best = fits[[best]], criterion = criterion)
}
