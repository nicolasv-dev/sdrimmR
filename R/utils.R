## Internal helpers
## =====================================================================

.is_valid_integer <- function(num) {
  is.numeric(num) && length(num) == 1L && is.finite(num) && num == round(num)
}

## Order k of the chain: non-negative integer, with a number of contexts that can be handled
.check_order <- function(order, states) {
  if (!.is_valid_integer(order) || order < 0) stop("'order' must be a non-negative integer", call. = FALSE)
  if (length(states)^(order + 1) > 1e6)
    stop("'order' is too high: ", length(states), "^", order, " contexts of ", length(states),
         " transition probabilities (at most 1e6 probabilities)", call. = FALSE)
  invisible(TRUE)
}

## Probability vector of length 'size', law of the first k-word
.check_init <- function(init, size, words = NULL, name = "init") {
  if (!is.numeric(init) || length(init) != size)
    stop("Length of '", name, "' is not equal to: number of states ^ order (", size, ")", call. = FALSE)
  if (anyNA(init) || any(init < 0) || abs(sum(init) - 1) > 1e-8)
    stop("'", name, "' must be a probability vector", call. = FALSE)
  init <- as.numeric(init)
  names(init) <- words
  init
}

## Stochastic matrix nctx x s
.check_stochastic <- function(M, nctx, s, name) {
  if (!is.numeric(M) || length(dim(M)) != 2L || !all(dim(M) == c(nctx, s)))
    stop(name, " must be a ", nctx, " x ", s, " matrix", call. = FALSE)
  if (any(!is.finite(M)) || any(M < -1e-8) || any(abs(rowSums(M) - 1) > 1e-6))
    stop(name, " is not a stochastic matrix (non-negative entries, rows of sum one)", call. = FALSE)
  invisible(TRUE)
}

## Positions t in {0, ..., n}
.check_positions <- function(positions, n) {
  if (!is.numeric(positions) || length(positions) == 0L || any(!is.finite(positions)) ||
      any(positions != round(positions)) || any(positions < 0 | positions > n))
    stop("'positions' must be integers in 0, ..., ", n, call. = FALSE)
  invisible(TRUE)
}

.check_smoothness <- function(smoothness, degree) {
  if (!.is_valid_integer(smoothness) || smoothness < -1 || smoothness > degree - 1)
    stop("'smoothness' must be an integer in -1, ..., degree - 1", call. = FALSE)
  invisible(TRUE)
}

## Options of the iterative algorithms
.check_control <- function(control) {
  if (!is.list(control) || (length(control) > 0L && is.null(names(control))) ||
      !all(names(control) %in% c("maxit", "tol")))
    stop("'control' must be a list with the components 'maxit' and 'tol'", call. = FALSE)
  ctrl <- utils::modifyList(list(maxit = 1000L, tol = 1e-9), control)
  if (!.is_valid_integer(ctrl$maxit) || ctrl$maxit < 1 || ctrl$maxit > .Machine$integer.max)
    stop("'control$maxit' must be a positive integer", call. = FALSE)
  if (!is.numeric(ctrl$tol) || length(ctrl$tol) != 1L || !is.finite(ctrl$tol) || ctrl$tol <= 0)
    stop("'control$tol' must be a positive number", call. = FALSE)
  ctrl
}

## Warnings with a class, so that the functions that fit many models (boot_sdmm(), cv_sdmm(),
## select_sdmm()) replace the repeated ones by a single message
.warn <- function(class, ...) {
  warning(structure(class = c(paste0("sdrimmR_", class), "warning", "condition"),
                    list(message = paste0(...), call = NULL)))
}
.muffle <- function(expr) {
  classes <- paste0("sdrimmR_", c("unseen", "loglik", "maxit", "stationary"))
  withCallingHandlers(expr, warning = function(w) {
    if (inherits(w, classes)) invokeRestart("muffleWarning")
  })
}
.warn_unseen <- function(words, ...) {
  if (length(words) == 0L) return(invisible())
  .warn("unseen", length(words), " context", if (length(words) > 1L) "s", " never observed ", ...,
        ": ", paste(utils::head(words, 10L), collapse = ", "), if (length(words) > 10L) ", ...")
}

## Evaluates 'expr' after set.seed(seed), then restores the state of the random generator, as
## the methods of stats::simulate() do; nothing special if 'seed' is NULL
.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed))
    stop("'seed' must be a number", call. = FALSE)
  env <- globalenv()
  old <- if (exists(".Random.seed", envir = env, inherits = FALSE))
    get(".Random.seed", envir = env, inherits = FALSE)
  on.exit(if (is.null(old)) rm(".Random.seed", envir = env)
          else assign(".Random.seed", old, envir = env))
  set.seed(seed)
  expr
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
  if (anyNA(states) || length(unique(states)) != length(states) || length(states) < 2)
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
    init <- .check_init(init_estim, s^order, name = "init_estim")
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
