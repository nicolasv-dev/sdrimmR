## Spline bases
## =====================================================================

## Knots 0 = alpha_0 < ... < alpha_N = 1 from N (uniform) or interior knots
.make_knots <- function(N = NULL, knots = NULL) {
  if (!is.null(knots)) {
    if (!is.numeric(knots) || any(!is.finite(knots)))
      stop("'knots' must be a numeric vector without missing values")
    knots <- sort(unique(as.numeric(knots)))
    if (any(knots <= 0 | knots >= 1)) stop("Interior knots must lie in (0, 1)")
    return(c(0, knots, 1))
  }
  if (!.is_valid_integer(N) || N < 1) stop("N (number of segments) must be a positive integer")
  if (N > 1e7) stop("N (number of segments) must be at most 1e7")
  (0:N) / N
}

## Full knot vector of the B-spline basis of degree d with continuity C^r at
## the interior knots (each interior knot repeated d - r times)
.full_knots <- function(alpha, degree, smoothness) {
  mult <- degree - smoothness
  inner <- alpha[-c(1L, length(alpha))]
  c(rep(0, degree + 1L), rep(inner, each = mult), rep(1, degree + 1L))
}

## Dimension of the spline space
.spline_dim <- function(N, degree, smoothness) (degree + 1L) + (N - 1L) * (degree - smoothness)

## Segment of each x (0-based, last segment closed on the right)
.segment_of <- function(x, alpha) {
  N <- length(alpha) - 1L
  pmin(findInterval(x, alpha, rightmost.closed = TRUE), N) - 1L
}

## Power basis by segment:
## on segment i, columns i(d+1) + j = x^j, j = 0..d
.power_design <- function(x, alpha, degree) {
  N <- length(alpha) - 1L
  D <- matrix(0, length(x), N * (degree + 1L))
  sg <- .segment_of(x, alpha)
  for (j in 0:degree) D[cbind(seq_along(x), sg * (degree + 1L) + j + 1L)] <- x^j
  D
}

## Orthonormal shifted Legendre polynomials on [0, 1], Q_j(x) = sqrt(2j + 1) P_j(2x - 1),
## j = 0..d (polynomial DMMs, N = 1: well conditioned for any degree)
.legendre_design <- function(x, degree) {
  z <- 2 * x - 1
  P <- matrix(1, length(x), degree + 1L)
  if (degree >= 1) P[, 2] <- z
  if (degree >= 2) for (j in 1:(degree - 1)) P[, j + 2] <- ((2 * j + 1) * z * P[, j + 1] - j * P[, j]) / (j + 1)
  sweep(P, 2, sqrt(2 * (0:degree) + 1), `*`)
}

## Design matrix of a basis description
.design <- function(basis, x) {
  switch(basis$type,
         bspline = splines::splineDesign(.full_knots(basis$alpha, basis$degree, basis$smoothness),
                                         x, ord = basis$degree + 1L, outer.ok = TRUE),
         power = .power_design(x, basis$alpha, basis$degree),
         hermite = cpp_hermite_design(x, basis$alpha),
         legendre = .legendre_design(x, basis$degree),
         stop("Unknown basis type"))
}

## Coefficients of the constant function 1 in a basis
.basis_one <- function(basis) {
  N <- length(basis$alpha) - 1L
  switch(basis$type,
         bspline = rep(1, .spline_dim(N, basis$degree, basis$smoothness)),
         power = rep(c(1, rep(0, basis$degree)), N),
         hermite = rep(c(1, 0), N + 1L),
         legendre = c(1, rep(0, basis$degree)))
}

## Names of the basis functions
.basis_names <- function(basis) {
  N <- length(basis$alpha) - 1L
  switch(basis$type,
         bspline = paste0("B", seq_len(.spline_dim(N, basis$degree, basis$smoothness))),
         power = paste0("M", rep(0:basis$degree, N), "^", rep(seq_len(N), each = basis$degree + 1L)),
         hermite = paste0(rep(c("A", "S"), N + 1L), rep(0:N, each = 2L)),
         legendre = paste0("L", 0:basis$degree))
}

## Difference penalty matrix (P-splines of Eilers and Marx)
.penalty_matrix <- function(p, pen.order) {
  if (!.is_valid_integer(pen.order) || pen.order < 1)
    stop("'pen_order' must be a positive integer", call. = FALSE)
  if (pen.order >= p) return(matrix(0, p, p))
  Dm <- diff(diag(p), differences = pen.order)
  crossprod(Dm)
}


#' Spline Basis Functions
#'
#' @description Evaluates the basis functions used by \code{\link{fit_sdmm}} at the
#'   normalized positions \code{x = t/n}.
#'
#' @details Three bases of the space of piecewise polynomials of degree \eqn{d} on the
#' segments \eqn{[\alpha_{i-1}, \alpha_i]}, \eqn{i = 1, \ldots, N}, are available:
#' \describe{
#'   \item{\code{"bspline"}:}{the B-spline basis of the splines of degree \eqn{d} with
#'     continuity \eqn{C^r} at the knots (\eqn{r} = \code{smoothness}, default
#'     \eqn{d - 1}): each interior knot is repeated \eqn{d - r} times and the
#'     dimension of the space is \eqn{d + 1 + (N-1)(d-r)}; with \eqn{r = d - 1},
#'     \eqn{N + d}. The B-splines are non-negative and sum to one.}
#'   \item{\code{"power"}:}{the basis of the method \code{"global"}: on the
#'     segment \eqn{i}, the monomials \eqn{x^j}, \eqn{j = 0, \ldots, d}
#'     (\eqn{N(d+1)} functions, the continuity being imposed by constraints).}
#'   \item{\code{"hermite"}:}{cubic Hermite basis (method \code{"hermite"}): two
#'     functions per knot, giving the value \eqn{A_i} and the derivative \eqn{S_i} of the
#'     spline at \eqn{\alpha_i} (\eqn{2(N+1)} functions, \eqn{C^1} cubic splines).}
#'   \item{\code{"legendre"}:}{for polynomials (\eqn{N = 1}), the orthonormal shifted
#'     Legendre polynomials \eqn{Q_j(x) = \sqrt{2j+1}\,P_j(2x-1)}, \eqn{j = 0, \ldots, d},
#'     orthonormal on \eqn{[0, 1]}, used by \code{\link{fit_sdmm}} for the polynomial DMMs
#'     (\eqn{N = 1}, no penalty): the least squares system is then well conditioned for any
#'     degree, whereas it is ill conditioned for high degrees in the power and Bernstein bases.}
#' }
#'
#' @param x Normalized positions in \eqn{[0, 1]}.
#' @param N Number of segments (uniform knots \eqn{\alpha_i = i/N}).
#' @param degree Degree \eqn{d} of the polynomial pieces.
#' @param type \code{"bspline"}, \code{"power"}, \code{"hermite"} or \code{"legendre"}
#'   (\code{N} and \code{knots} are then ignored).
#' @param knots Optional interior knots in \eqn{(0,1)} (overrides \code{N}).
#' @param smoothness Order \eqn{r} of continuity at the knots for the B-spline basis
#'   (\eqn{-1 \leq r \leq d - 1}).
#' @return A \code{length(x)} \eqn{\times p} matrix.
#' @author Nicolas Vergne
#' @export
#' @examples
#' x <- seq(0, 1, length.out = 201)
#' B <- spline_basis(x, N = 4, degree = 3)
#' matplot(x, B, type = "l", lty = 1)
#' rowSums(B)[1:5]
spline_basis <- function(x, N = 4, degree = 3, type = c("bspline", "power", "hermite", "legendre"),
                        knots = NULL, smoothness = degree - 1) {
  type <- match.arg(type)
  if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0 | x > 1))
    stop("'x' must be a numeric vector of values in [0, 1]")
  if (!.is_valid_integer(degree) || degree < 0) stop("'degree' must be a non-negative integer")
  alpha <- if (type == "legendre") c(0, 1) else .make_knots(N, knots)
  if (type == "hermite") degree <- 3
  .check_smoothness(smoothness, degree)
  basis <- list(type = type, alpha = alpha, degree = degree, smoothness = smoothness)
  B <- .design(basis, x)
  colnames(B) <- .basis_names(basis)
  B
}
