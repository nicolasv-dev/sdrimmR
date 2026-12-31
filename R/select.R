## Model selection
## =====================================================================

#' Selection of the Number of Segments and of the Penalty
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
#'   cross-validation of the least squares criterion, \eqn{GCV = (RSS/M) / (1 - p / (M(s-1)))^2},
#'   with \eqn{RSS} the residual sum of squares, \eqn{M} the number of transitions, \eqn{s = |E|} and \eqn{p} the
#'   (effective) number of parameters; the natural criterion for the least squares estimators,
#'   which do not maximize the likelihood), used to choose the best model.
#' @param ... Further arguments passed to \code{\link{fit_sdmm}} (\code{smoothness},
#'   \code{method}, ...).
#'   With \code{N = 1} and a vector of degrees, the polynomial DMM of \code{drimmR} is
#'   selected.
#' @details With the penalized estimators, \code{npar} is an effective number of parameters. For
#'   \code{method = "softmax"} with \code{lambda > 0}, the penalized fit, hence its AIC and BIC,
#'   depends on the choice of the reference state (the last one of \code{states}): compare models
#'   fitted with the same order of the states; see \code{\link{fit_sdmm}}.
#'
#'   A least squares fit that gives the probability 0 to an observed transition has infinite AIC
#'   and BIC, and is thus never selected by these criteria if another one is finite; a warning gives
#'   the number of such fits.
#' @return A list of class \code{selectsdmm}, with a \code{print} method: \code{table} (data frame
#'   with one row per fit), \code{best} (the best fitted model) and \code{criterion}.
#' @author Nicolas Vergne
#' @export
#' @examples
#' data(lambda)
#' sel <- select_sdmm(lambda[1:20001], 1, c("a", "c", "g", "t"), N = 1:4)
#' sel
#' sel$best
select_sdmm <- function(sequences, order, states, N = 1:8, degree = 3, lambda = 0,
                       criterion = c("BIC", "AIC", "GCV"), ...) {
  criterion <- match.arg(criterion)
  if (!is.numeric(N) || length(N) == 0 || any(!is.finite(N)) || any(N < 1 | N != round(N)))
    stop("'N' must be a vector of positive integers")
  if (!is.numeric(degree) || length(degree) == 0 || any(!is.finite(degree)) ||
      any(degree < 0 | degree != round(degree)))
    stop("'degree' must be a vector of non-negative integers")
  if (!is.numeric(lambda) || length(lambda) == 0 || any(!is.finite(lambda)) || any(lambda < 0))
    stop("'lambda' must be a vector of finite numbers >= 0")
  grid <- expand.grid(N = N, degree = degree, lambda = lambda)
  fits <- vector("list", nrow(grid))
  tab <- data.frame(grid, loglik = NA_real_, npar = NA_real_, AIC = NA_real_, BIC = NA_real_,
                    GCV = NA_real_)
  for (i in seq_len(nrow(grid))) {
    f <- .muffle(fit_sdmm(sequences, order, states, N = grid$N[i], degree = grid$degree[i],
                          lambda = grid$lambda[i], ...))
    fits[[i]] <- f
    tab$loglik[i] <- f$loglik
    tab$npar[i] <- f$npar
    tab$AIC[i] <- -2 * f$loglik + 2 * f$npar
    tab$BIC[i] <- -2 * f$loglik + log(f$nobs) * f$npar
    tab$GCV[i] <- f$gcv
  }
  best <- which.min(tab[[criterion]])
  .warn_unseen(fits[[best]]$unseen, "in the sequences (uniform transition probabilities, ",
               "not counted in the number of parameters)")
  infinite <- sum(tab$loglik == -Inf)
  if (infinite > 0)
    .warn("loglik", "The log-likelihood is -Inf (AIC and BIC are infinite) for ", infinite, " of the ",
          nrow(tab), " fits: an observed transition has an estimated probability 0; see ?logLik.sdmm")
  notconv <- sum(vapply(fits, function(f) isFALSE(f$converged), logical(1)))
  if (notconv > 0)
    .warn("maxit", "No convergence for ", notconv, " of the ", nrow(tab),
          " fits; increase 'control$maxit'")
  structure(list(table = tab, best = fits[[best]], criterion = criterion), class = "selectsdmm")
}

#' @rdname select_sdmm
#' @param x An object of class \code{selectsdmm}.
#' @export
print.selectsdmm <- function(x, ...) {
  tab <- x$table
  best <- which.min(tab[[x$criterion]])
  cat("Selection of a spline drifting Markov model by ", x$criterion, " (", nrow(tab), " fits)\n",
      sep = "")
  print(cbind(tab, " " = ifelse(seq_len(nrow(tab)) == best, "<- best", "")), row.names = FALSE,
        digits = 7)
  invisible(x)
}
