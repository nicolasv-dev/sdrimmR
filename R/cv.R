## Cross-validation
## =====================================================================

#' Blocked Cross-Validation of a Spline Drifting Markov Model
#'
#' @description Out-of-sample predictive scores of a model specification, computed by
#'   \eqn{K}-fold cross-validation with interleaved blocks of positions: the positions are cut
#'   into blocks of \code{blocklength} consecutive transitions, block \eqn{b} belongs to fold
#'   \eqn{(b \bmod K) + 1}, and each fold is predicted by the model fitted on the other folds.
#'   Each fold thus covers the whole sequence, so that the drift can be estimated without it.
#'
#' @details For a held-out transition \eqn{u \to v} at position \eqn{t} with predicted row
#'   \eqn{\hat\Pi_{t/n}(u, \cdot)}, the logarithmic score is \eqn{\log \hat\Pi_{t/n}(u, v)} and
#'   the quadratic (Brier) score is \eqn{\sum_{w} (\hat\Pi_{t/n}(u, w) - 1_{w = v})^2}, the least
#'   squares criterion of the estimators evaluated on new data. Both are criteria of prediction
#'   that do not depend on a number of parameters, and can be used to compare models of any kind
#'   (penalized or not, or other models predicting the transitions).
#'
#' @param sequences A character vector or a list of character vectors.
#' @param order Order \eqn{k}.
#' @param states The state space.
#' @param K Number of folds.
#' @param blocklength Number of consecutive transitions of a block (default: the total number of
#'   transitions divided by \eqn{20 K}, i.e., 20 blocks per fold).
#' @param ... Arguments passed to \code{\link{fit_sdmm}} (\code{N}, \code{degree}, \code{method},
#'   \code{lambda}, \code{positions}, ...).
#' @return A list of class \code{cvsdmm}: \code{logscore} (sum of the logarithmic scores, i.e.,
#'   out-of-sample log-likelihood of the transitions), \code{brier} (mean quadratic score per
#'   transition), \code{rmse} (root mean squared error of prediction, in units of probability:
#'   \eqn{\sqrt{brier / |E|}}), \code{by.fold} (data frame), \code{K}, \code{blocklength} and \code{fold}
#'   (fold of each transition).
#' @author Nicolas Vergne
#' @seealso \code{\link{fit_sdmm}}, \code{\link{select_sdmm}}
#' @export
#' @examples
#' data(lambda)
#' E <- c("a", "c", "g", "t")
#' x <- lambda[1:10001]
#' cv1 <- cv_sdmm(x, 1, E, K = 5, N = 1, degree = 3)     # polynomial DMM
#' cv4 <- cv_sdmm(x, 1, E, K = 5, N = 4)                 # cubic spline DMM
#' rbind(polynomial = unlist(cv1[c("logscore", "brier")]),
#'       spline = unlist(cv4[c("logscore", "brier")]))
cv_sdmm <- function(sequences, order, states, K = 10, blocklength = NULL, ...) {
  .check_states(states)
  sequences <- .check_sequences(sequences, states)
  if (!.is_valid_integer(K) || K < 2) stop("'K' must be an integer >= 2")
  dat <- .prepare_data(sequences, states, order)
  if (is.null(dat) || nrow(dat) == 0) stop("No transition observed")
  if (is.null(blocklength)) blocklength <- max(1L, floor(nrow(dat) / (20 * K)))
  if (!.is_valid_integer(blocklength) || blocklength < 1)
    stop("'blocklength' must be a positive integer")
  if (K * blocklength > nrow(dat))
    stop("K * blocklength (", K * blocklength, ") must not exceed the number of transitions (",
         nrow(dat), ")")
  ## blocks of consecutive transitions within each sequence, interleaved over the folds
  idx <- stats::ave(seq_len(nrow(dat)), dat$seq, FUN = seq_along) - 1L
  blk <- cumsum(c(TRUE, diff(idx %/% blocklength) != 0 | diff(dat$seq) != 0))
  fold <- (blk - 1L) %% K + 1L
  lens <- lengths(sequences)
  n <- max(lens) - 1L
  by <- data.frame(fold = seq_len(K), ntrans = 0L, logscore = NA_real_, brier = NA_real_)
  for (f in seq_len(K)) {
    test <- fold == f
    m <- fit_sdmm(sequences, order, states, subset = !test, ...)
    d <- dat[test, , drop = FALSE]
    xx <- .normalized_positions(d, if (is.null(m$model.sizes)) .eval_sizes(m, sequences)
                                   else m$model.sizes)
    P <- .trans_rows(m, xx, d$ctx)
    pv <- P[cbind(seq_len(nrow(d)), d$y)]
    Y <- matrix(0, nrow(d), length(states)); Y[cbind(seq_len(nrow(d)), d$y)] <- 1
    by$ntrans[f] <- nrow(d)
    by$logscore[f] <- sum(log(pmax(pv, 1e-300)))
    by$brier[f] <- sum((P - Y)^2)
  }
  brier <- sum(by$brier) / sum(by$ntrans)
  structure(list(logscore = sum(by$logscore), brier = brier, rmse = sqrt(brier / length(states)),
                 by.fold = by, K = K, blocklength = blocklength, fold = fold),
            class = "cvsdmm")
}

#' @rdname cv_sdmm
#' @param x An object of class \code{cvsdmm}.
#' @export
print.cvsdmm <- function(x, ...) {
  cat("Blocked cross-validation (", x$K, " folds, blocks of ", x$blocklength,
      " transitions)\n", sep = "")
  cat("  logarithmic score (out-of-sample log-likelihood):", format(x$logscore, digits = 10), "\n")
  cat("  quadratic (Brier) score per transition:", format(x$brier, digits = 6), "\n")
  cat("  root mean squared error of prediction:", format(x$rmse, digits = 6), "\n")
  invisible(x)
}
