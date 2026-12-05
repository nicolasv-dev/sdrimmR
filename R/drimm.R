## Interface with the C++ software DRIMM (versions 2.5 to 2.8)
## =====================================================================

#' Read a spline model estimated by the C++ software DRIMM
#'
#' @description Reads a configuration file \code{<basename>.config_<num>.out} written
#'   by the program \code{DRIMM} with the options \code{-SpM},
#'   \code{-SpH} or \code{-Spl} (DRIMM 2.8, \url{https://github.com/nicolasv-dev/drimmC}, or
#'   its web interface WebDRIMM, \url{https://github.com/nicolasv-dev/webdrimm}; also the
#'   internal versions 2.5 to 2.7), and returns a model of class \code{fdmm} whose
#'   transition matrices are computed exactly as in DRIMM (same segments, same
#'   normalization of the positions, negative values set to 0 for \code{-SpM} and
#'   \code{-SpH}, absolute values for the inner segments of \code{-Spl}, rows
#'   renormalized). The model can then be compared with the estimators of
#'   \code{\link{fitsdmm}} (\code{\link{pidistance}}, \code{\link[=logLik.sdmm]{logLik}},
#'   \code{\link{plot.fdmm}}).
#'
#' @param file Configuration file.
#' @param states The state space, in the order of the DRIMM alphabet file.
#' @param version Version of DRIMM that wrote the file: \code{"2.6"} (default, for DRIMM 2.6
#'   and later, in particular 2.7 and 2.8, and WebDRIMM 2.0) or \code{"2.5"}. The two versions write the same files but compute the transition
#'   matrices differently: in 2.5, the segment of position \eqn{t} is
#'   \eqn{\lfloor t / \lfloor n/N \rfloor \rfloor} and the \code{-Spl} matrices use absolute
#'   values on the interior segments; in 2.6, the segments are given by the knots and
#'   negative values are set to 0 everywhere.
#' @return An object of class \code{c("drimm", "fdmm")} with the additional components
#'   \code{drimm.method} (1 = SpM, 2 = SpH, 3 = Spl), \code{N}, \code{tab} (knots,
#'   integer positions) and \code{TM} (raw coefficients).
#' @author Nicolas Vergne
#' @export
#' @examples
#' ## model file written by DRIMM 2.8 for the first 10001 bases of the phage lambda:
#' ## DRIMM -SpM -deg 3 -N 4 -order 1 -s lambda10k.fa -a dna.alpha -out lambda10k
#' f <- system.file("extdata", "lambda10k.config_0.out", package = "sdrimmR")
#' d <- readDrimm(f, states = c("a", "c", "g", "t"))
#' d
#' ## same estimator in R
#' data(lambda)
#' m <- fitsdmm(lambda[1:10001], 1, c("a", "c", "g", "t"), N = 4, method = "global")
#' pidistance(d, m)$mean
readDrimm <- function(file, states, version = c("2.6", "2.5")) {
  version <- match.arg(version)
  z <- scan(file, quiet = TRUE)
  i <- 1L
  nxt <- function(m = 1L) { r <- z[i:(i + m - 1L)]; i <<- i + m; r }
  method <- nxt()
  s <- nxt(); n <- nxt(); order <- nxt(); degree <- nxt(); N <- nxt()
  if (s != length(states)) stop("The alphabet size of the file is ", s)
  nbl <- s^order
  nar <- NULL
  if (method == 2) nar <- nxt()
  tab <- nxt(N + 1L)
  nm <- if (method == 3) N + 1L else N
  nc <- if (method == 3) 2L else degree + 1L
  TM <- array(0, c(nm, nc, nbl, s))
  for (m in seq_len(nm)) for (c in seq_len(nc)) for (r in seq_len(nbl))
    TM[m, c, r, ] <- nxt(s)
  len <- n %/% N
  amat <- function(t) 1 - 3 * t^2 + 2 * t^3
  bmat <- function(t) t - 2 * t^2 + t^3
  Pi <- function(x) {
    t <- round(x * n)
    nseg <- if (version == "2.5") min(t %/% len, N - 1L)
            else min(sum(t > tab[2:N]), N - 1L)
    if (method %in% c(1, 2)) {
      k <- t / n
      V <- matrix(0, nbl, s)
      for (c in seq_len(nc)) V <- V + TM[nseg + 1L, c, , ] * k^(c - 1L)
      V[V < 0] <- 0
    } else {
      t0 <- (t - tab[nseg + 1L]) / (tab[nseg + 2L] - tab[nseg + 1L])
      t1 <- (tab[nseg + 2L] - t) / (tab[nseg + 2L] - tab[nseg + 1L])
      al <- if (nseg == N - 1L) 1 else (tab[nseg + 1L] - tab[nseg + 2L]) / (tab[nseg + 3L] - tab[nseg + 2L])
      V <- TM[nseg + 1L, 1, , ] * amat(t0) + TM[nseg + 1L, 2, , ] * bmat(t0) +
        TM[nseg + 2L, 1, , ] * amat(t1) + TM[nseg + 2L, 2, , ] * bmat(t1) * al
      V <- matrix(V, nbl, s)
      if (nseg == N - 1L || version == "2.6") V[V < 0] <- 0 else V <- abs(V)
    }
    V <- matrix(V, nbl, s)
    rs <- rowSums(V)
    rs[rs == 0] <- 1
    V / rs
  }
  model <- fdmm(states, order, n, Pi)
  model$drimm.method <- method
  model$version <- version
  model$N <- N
  model$nar <- nar
  model$tab <- tab
  model$TM <- TM
  model$alpha <- tab / n
  class(model) <- c("drimm", "fdmm")
  model
}

#' @export
print.drimm <- function(x, ...) {
  cat("Spline DMM estimated by the C++ software DRIMM",
      if (x$version == "2.6") ">= 2.6" else x$version, "(option",
      c("-SpM", "-SpH", "-Spl")[x$drimm.method], ")\n")
  cat("  states:", paste(x$states, collapse = " "), "  order:", x$order,
      "  length n:", x$length, "  N =", x$N, "segments\n")
  invisible(x)
}

#' Write sequences in the FASTA format read by DRIMM
#'
#' @param sequences A character vector or a list of character vectors.
#' @param file Output file.
#' @return \code{file}, invisibly.
#' @export
#' @examples
#' data(lambda)
#' f <- tempfile(fileext = ".fa")
#' writeFasta(list(lambda[1:120], lambda[121:200]), f)
#' readLines(f)
#' unlink(f)
writeFasta <- function(sequences, file) {
  if (is.character(sequences)) sequences <- list(sequences)
  con <- file(file, "w")
  on.exit(close(con))
  for (i in seq_along(sequences)) {
    writeLines(paste0(">seq", i), con)
    sq <- paste(sequences[[i]], collapse = "")
    starts <- seq(1, nchar(sq), by = 60)
    writeLines(substring(sq, starts, pmin(starts + 59, nchar(sq))), con)
  }
  invisible(file)
}
