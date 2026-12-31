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
.init_law <- function(init_estim, sequences, states, order) {
  s <- length(states)
  if (order == 0L) return(NULL)
  words <- .get_mers(order, states)
  if (is.numeric(init_estim)) {
    if (length(init_estim) != s^order)
      stop("Length of 'init_estim' is not equal to: number of states ^ order")
    if (any(init_estim < 0) || abs(sum(init_estim) - 1) > 1e-8)
      stop("'init_estim' must be a probability vector")
    init <- init_estim
  } else {
    init_estim <- match.arg(init_estim, c("mle", "freq", "prod", "stationary", "unif"))
    if (init_estim == "stationary") return(NULL)   # computed in fit_sdmm() once the model is fitted
    codes <- lapply(sequences, function(x) match(x, states) - 1L)
    if (init_estim == "mle") {
      first <- vapply(codes, function(x) .context_index(x, order, order, s), integer(1))
      init <- tabulate(first, nbins = s^order)
    } else if (init_estim == "freq") {
      all <- unlist(lapply(codes, function(x) {
        if (length(x) < order) return(integer(0))
        .context_index(x, order:length(x), order, s)
      }))
      init <- tabulate(all, nbins = s^order)
    } else if (init_estim == "prod") {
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

## Former names of arguments, received in '...': their values are assigned to the new
## arguments in the calling function. 'map' gives the new name of each former one; anything
## else is an error.
.former_args <- function(map, ...) {
  dots <- list(...)
  if (length(dots) == 0L) return(invisible())
  env <- parent.frame()
  nms <- names(dots)
  if (is.null(nms)) nms <- rep("", length(dots))
  bad <- !(nms %in% names(map))
  if (any(bad))
    stop("unused argument", if (sum(bad) > 1L) "s", ": ",
         paste(ifelse(nzchar(nms[bad]), nms[bad], "(without name)"), collapse = ", "), call. = FALSE)
  for (old in nms) {
    new <- map[[old]]
    if (!eval(call("missing", as.name(new)), env))
      stop("give '", new, "' only ('", old, "' is its former name)", call. = FALSE)
    assign(new, dots[[old]], envir = env)
  }
  invisible()
}

## Declares a method to the generic function of another package, now if this package is loaded
## and each time it is loaded. Nothing is done if its installed version does not have the
## generic function (an S3method() directive in NAMESPACE would then prevent the loading).
.register_method <- function(package, generic, class, method) {
  force(package); force(generic); force(class); force(method)   # read later, by the hook
  register <- function(...) {
    ns <- asNamespace(package)
    if (exists(generic, envir = ns, inherits = FALSE))
      registerS3method(generic, class, method, envir = ns)
  }
  if (isNamespaceLoaded(package)) register()
  setHook(packageEvent(package, "onLoad"), register)
}

.onLoad <- function(libname, pkgname) {
  for (class in c("sdmm", "fdmm")) {
    .register_method("drimmR", "transition_matrix", class, transition_matrix.sdmm)
    .register_method("drimmR", "stationary_law", class, stationary_law.sdmm)
  }
}

## Models of drimmR given to the generic functions of sdrimmR: the function of drimmR is called
## (under its former name before drimmR 1.2.1)
.drimmR_function <- function(name, former) {
  exports <- getNamespaceExports("drimmR")
  getExportedValue("drimmR", if (name %in% exports) name else former)
}
