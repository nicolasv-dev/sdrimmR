## Internal helpers
## =====================================================================

.is_valid_integer <- function(num) {
  is.numeric(num) && length(num) == 1L && is.finite(num) && num == round(num)
}

## All words of length k over 'states', last letter varying fastest
## (word = x_{t-k} ... x_{t-1}, consistent with .context_index)
.get_mers <- function(k, states) {
  if (k == 0L) return("")
  g <- expand.grid(rep(list(states), k), stringsAsFactors = FALSE)
  apply(g[, k:1, drop = FALSE], 1, paste, collapse = "")
}

## Check and normalize the 'sequences' argument into a list of character vectors
.check_sequences <- function(sequences, states) {
  if (is.matrix(sequences) || is.array(sequences) && length(dim(sequences)) > 1)
    stop("The parameter 'sequences' should be a character vector or a list of character vectors")
  if (is.character(sequences)) sequences <- list(sequences)
  if (is.list(sequences) && length(sequences) == 0)
    stop("The parameter 'sequences' should be a character vector or a list of character vectors")
  if (!is.list(sequences) || !all(vapply(sequences, is.character, logical(1))))
    stop("The parameter 'sequences' should be a character vector or a list of character vectors")
  unknown <- setdiff(unique(unlist(sequences)), states)
  if (length(unknown) > 0)
    stop("Symbols not in 'states' found in the sequences: ",
         paste(utils::head(unknown, 10), collapse = ", "))
  sequences
}

.check_states <- function(states) {
  if (is.null(states) || !is.character(states))
    stop("The state space 'states' is a character vector with no default value")
  if (length(unique(states)) != length(states) || length(states) < 2)
    stop("'states' must be a vector of at least two unique elements")
  invisible(TRUE)
}

## Indices (1-based) of the k-words ending just before positions tt (0-based)
## of the integer coded sequence x (values 0..s-1, R index = position + 1).
.context_index <- function(x, tt, k, s) {
  ctx <- integer(length(tt))
  if (k > 0L) for (m in seq_len(k)) ctx <- ctx * s + x[tt - k + m]
  ctx + 1L
}

## Transitions observed in the sequences:
## t   = position (0-based) of the current letter X_t (t = k, ..., L-1)
## ctx = index of the context (X_{t-k}, ..., X_{t-1})
## y   = index of the current state X_t
.prepare_data <- function(sequences, states, order) {
  s <- length(states)
  res <- lapply(seq_along(sequences), function(i) {
    x <- match(sequences[[i]], states) - 1L
    L <- length(x)
    if (L <= order) return(NULL)
    tt <- order:(L - 1L)
    data.frame(t = tt,
               ctx = .context_index(x, tt, order, s),
               y = x[tt + 1L] + 1L,
               seq = i)
  })
  do.call(rbind, res)
}

## Row-wise numerically stable log-softmax and softmax
.row_logsoftmax <- function(eta) {
  m <- eta[cbind(seq_len(nrow(eta)), max.col(eta, ties.method = "first"))]
  lse <- m + log(rowSums(exp(eta - m)))
  eta - lse
}
.row_softmax <- function(eta) exp(.row_logsoftmax(eta))

## Solve A X = B, falling back to a pseudo-inverse when A is singular
.safe_solve <- function(A, B) {
  r <- tryCatch(solve(A, B), error = function(e) NULL)
  if (is.null(r) || any(!is.finite(r))) {
    sv <- svd(A)
    tolv <- max(dim(A)) * max(sv$d) * 1e3 * .Machine$double.eps
    dinv <- ifelse(sv$d > tolv, 1 / sv$d, 0)
    r <- sv$v %*% (dinv * (t(sv$u) %*% B))
    attr(r, "singular") <- TRUE
  }
  r
}

## Initial law of the first k-word
.init_law <- function(init.estim, sequences, states, order) {
  s <- length(states)
  if (order == 0L) return(NULL)
  words <- .get_mers(order, states)
  if (is.numeric(init.estim)) {
    if (length(init.estim) != s^order)
      stop("Length of 'init.estim' is not equal to: number of states ^ order")
    if (any(init.estim < 0) || abs(sum(init.estim) - 1) > 1e-8)
      stop("'init.estim' must be a probability vector")
    init <- init.estim
  } else {
    init.estim <- match.arg(init.estim, c("mle", "freq", "prod", "stationary", "unif"))
    if (init.estim == "stationary") return(NULL)   # computed in fit_sdmm() once the model is fitted
    codes <- lapply(sequences, function(x) match(x, states) - 1L)
    if (init.estim == "mle") {
      first <- vapply(codes, function(x) .context_index(x, order, order, s), integer(1))
      init <- tabulate(first, nbins = s^order)
    } else if (init.estim == "freq") {
      all <- unlist(lapply(codes, function(x) {
        if (length(x) < order) return(integer(0))
        .context_index(x, order:length(x), order, s)
      }))
      init <- tabulate(all, nbins = s^order)
    } else if (init.estim == "prod") {
      f <- tabulate(unlist(codes) + 1L, nbins = s)
      f <- f / sum(f)
      g <- expand.grid(rep(list(f), order))
      init <- apply(g[, order:1, drop = FALSE], 1, prod)
    } else {
      init <- rep(1, s^order)
    }
    init <- init / sum(init)
  }
  names(init) <- words
  init
}
