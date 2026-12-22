## A tour of sdrimmR
## =====================================================================
## Runs every exported function of the package on the genome of the phage lambda and on
## simulated sequences. Run it from the package root after installation:
##   Rscript examples/tour.R          (about 30 seconds, one core)
## or step by step in an R session. The figures are written to tour.pdf.

library(sdrimmR)
data(lambda)                       # 48 502 bp, character vector of "a", "c", "g", "t"
E <- c("a", "c", "g", "t")
pdf("tour.pdf", width = 10, height = 7)
t0 <- proc.time()

## ---------------------------------------------------------------- 1. fitting
## cubic spline DMM with 4 segments, least squares in the B-spline basis (closed form)
b <- fit_sdmm(lambda, order = 1, states = E, N = 4, degree = 3, method = "bspline")
b
summary(b)
transition_matrix(b, 24000)      # Pi_{t/n} at position t = 24000
stationary_law(b, 24000)

## the six estimators
fits <- list(
  global     = fit_sdmm(lambda, 1, E, N = 4, method = "global"),      # SpM, Lagrange multipliers
  bspline    = b,                                                    # SpM, B-spline basis
  hermite    = fit_sdmm(lambda, 1, E, N = 4, method = "hermite"),     # Spl, back-and-forth sweeps
  sequential = fit_sdmm(lambda, 1, E, N = 4, method = "sequential"),  # SpH, back-and-forth sweeps
  em         = fit_sdmm(lambda, 1, E, N = 4, method = "em"),          # maximum likelihood
  softmax    = fit_sdmm(lambda, 1, E, N = 20, method = "softmax", lambda = 100))  # P-spline ML
sapply(fits, function(m) c(loglik = m$loglik, npar = m$npar, AIC = AIC(m), BIC = BIC(m)))

## least squares in two bases: the same estimator
pi_distance(fits$global, fits$bspline)$mean
## C^1 cubic splines: the two-sided back-and-forth sweeps converge to the least squares estimator
c1 <- fit_sdmm(lambda, 1, E, N = 4, method = "bspline", smoothness = 1)
pi_distance(fits$hermite, c1)$mean
pi_distance(fits$sequential, c1)$mean

## ---------------------------------------------------------------- 2. model selection
sel <- select_sdmm(lambda, 1, E, N = 1:12, method = "bspline", criterion = "AIC")
sel$table
sel$best
## P-splines: many segments, penalty selected by AIC
pen <- select_sdmm(lambda, 1, E, N = 40, lambda = 10^(0:4), method = "softmax",
                  criterion = "AIC")
pen$table
## polynomial DMM (N = 1) of degree 1 to 7, as in drimmR
pol <- select_sdmm(lambda, 1, E, N = 1, degree = 1:7, method = "global", criterion = "BIC")
pol$table[, c("degree", "npar", "BIC")]

## ---------------------------------------------------------------- 3. figures
## P(X_t = v) along the genome, with sliding window frequencies (grey)
plot(pen$best, sequences = lambda, window = 2000, label = "P-spline (AIC)",
     compare = list("polynomial DMM (BIC)" = pol$best))
## transition probabilities from context "a", with local transition frequencies
plot(sel$best, type = "transitions", sequences = lambda, window = 2000)

## ---------------------------------------------------------------- 4. confidence bands
bs <- boot_sdmm(fit_sdmm(lambda, 1, E, N = 20, method = "bspline", lambda = 10), B = 30, seed = 1)
bs
plot(bs)
bt <- boot_sdmm(sel$best, B = 20, type = "transitions", seed = 2)
plot(bt, context = "g")

## ---------------------------------------------------------------- 5. simulation
## a known spline DMM: N = 2 cubic segments, coefficients = stochastic matrices
P1 <- matrix(c(.40, .20, .20, .20), 4, 4, byrow = TRUE)
P2 <- matrix(c(.10, .30, .30, .30), 4, 4, byrow = TRUE)
truth <- sdmm(E, 1, coef = list(P1, P2, P1, P2, P1), length = 30000, N = 2, degree = 3)
x <- simulate(truth, seed = 3)
table(x)
## errors of a polynomial DMM and of spline DMMs
err <- sapply(list(polynomial = fit_sdmm(x, 1, E, N = 1, degree = 3),
                   spline     = fit_sdmm(x, 1, E, N = 2, degree = 3),
                   em         = fit_sdmm(x, 1, E, N = 2, method = "em")),
              function(m) pi_distance(m, truth)$mean)
err
## any drift given as a function of x = t/n
f <- fdmm(E, 1, 30000, function(u) (1 - u) * P1 + u * P2)
f
head(state_probabilities(f))
logLik(f, x)                                               # log-likelihood of any sequence

## ---------------------------------------------------------------- 6. several sequences
seqs <- list(lambda[1:20001], lambda[20002:30001], lambda[30002:48502])
lengths(seqs)
ra <- fit_sdmm(seqs, 1, E, N = 4)                           # positions t / max length
rr <- fit_sdmm(seqs, 1, E, N = 4, positions = "relative")   # positions t / own length
c(absolute = ra$loglik, relative = rr$loglik)
attr(logLik(rr, seqs), "by.sequence")                     # one value per sequence
length(simulate(rr, sequence_size = 5000, seed = 4))          # any length

## ---------------------------------------------------------------- 7. higher orders
m2 <- fit_sdmm(lambda, 2, E, N = 4)                         # 16 contexts
dim(transition_matrix(m2, 1000))
m0 <- fit_sdmm(lambda, 0, E, N = 8)                         # drifting composition

## ---------------------------------------------------------------- 8. tools
lf <- local_frequencies(lambda, E, order = 1, window = 2000)
dim(lf)                                                    # positions x contexts x states
sf <- sliding_frequencies(lambda, E, window = 2000)
sf[24000:24005, ]                                        # NA within half a window of the ends
spline_basis(c(0, 0.25, 0.5, 0.75, 1), N = 2, degree = 3)  # B-splines, rows sum to 1

dev.off()
cat("\nDone in", round((proc.time() - t0)[["elapsed"]], 1), "s; figures in tour.pdf\n")
