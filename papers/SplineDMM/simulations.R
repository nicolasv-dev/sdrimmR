## Simulation study of the article "Drifting Markov models with matrix splines"
##
## Run from papers/SplineDMM:  Rscript simulations.R   (about 25 minutes on 6 cores)
## Result: out/simulation_article.rds (one row per scenario x length x replication x estimator,
## with the L2 error, the selected number of segments / penalty, the number of parameters and
## the computing time). Tables and figures are produced by article.R.

suppressPackageStartupMessages(library(sdrimmR))
library(parallel)
dir.create("out", showWarnings = FALSE)
NCORES <- min(6L, detectCores())
E <- c("a", "c", "g", "t")

## ---------------------------------------------------------------- true models
P0 <- matrix(c(.40, .20, .25, .15,
               .25, .30, .25, .20,
               .20, .25, .35, .20,
               .15, .25, .20, .40), 4, byrow = TRUE)
P1 <- matrix(c(.15, .30, .20, .35,
               .30, .15, .35, .20,
               .35, .20, .15, .30,
               .25, .35, .25, .15), 4, byrow = TRUE)
Pm <- P1[c(2, 3, 4, 1), ]
scen <- list(
  S1 = function(x) (1 - x)^2 * P0 + 2 * x * (1 - x) * Pm + x^2 * P1,
  S2 = function(x) { w <- plogis((x - 0.6) / 0.02); (1 - w) * P0 + w * P1 },
  S3 = function(x) { w <- (1 + sin(4 * pi * x)) / 2; (1 - w) * P0 + w * P1 }
)

## ---------------------------------------------------------------- estimators
bic_of <- function(f) -2 * f$loglik + log(f$nobs) * f$npar
aic_of <- function(f) -2 * f$loglik + 2 * f$npar
best_bic <- function(fits) fits[[which.min(vapply(fits, bic_of, 0))]]
best_aic <- function(fits) fits[[which.min(vapply(fits, aic_of, 0))]]
LAMBDAS <- 10^seq(0, 5, by = 0.5)

## each element returns a named list of fitted models (time measured for the whole group)
methods <- list(
  poly = function(z) { f <- lapply(1:6, function(d) fitsdmm(z, 1, E, N = 1, degree = d, method = "global"))
    list("DMM, d by BIC" = best_bic(f)) },
  spm4 = function(z) list("SpM, N = 4, d = 3" = fitsdmm(z, 1, E, N = 4, method = "global")),
  sph4 = function(z) list("SpH/Spl, N = 4" = fitsdmm(z, 1, E, N = 4, method = "sequential", nar = 20,
                                                      update = "two-sided")),
  ls = function(z) { f <- lapply(1:12, function(N) fitsdmm(z, 1, E, N = N, method = "bspline"))
    list("SpM LS, N by BIC" = best_bic(f), "SpM LS, N by AIC" = best_aic(f)) },
  pls = function(z) { f <- lapply(LAMBDAS, function(l) fitsdmm(z, 1, E, N = 20, method = "bspline", lambda = l))
    list("SpM P-spline LS, BIC" = best_bic(f), "SpM P-spline LS, AIC" = best_aic(f)) },
  em = function(z) { f <- lapply(1:12, function(N) fitsdmm(z, 1, E, N = N, method = "em"))
    list("SpM EM, N by BIC" = best_bic(f), "SpM EM, N by AIC" = best_aic(f)) },
  soft = function(z) { f <- lapply(LAMBDAS, function(l) fitsdmm(z, 1, E, N = 20, method = "softmax", lambda = l))
    list("SpM softmax, BIC" = best_bic(f), "SpM softmax, AIC" = best_aic(f)) }
)

one_rep <- function(sc, n, r) {
  truth <- fdmm(E, 1, n, scen[[sc]])
  z <- simulate(truth, seed = 1000 * r + n %% 997)
  pos <- round(seq(1, n, length.out = 401))
  out <- list()
  for (g in names(methods)) {
    tm <- system.time(fits <- tryCatch(methods[[g]](z), error = function(e) list()))[["elapsed"]]
    for (m in names(fits)) {
      f <- fits[[m]]
      out[[m]] <- data.frame(method = m, group = g, L2 = pidistance(f, truth, positions = pos)$mean,
                             N = f$N, lambda = f$lambda, npar = f$npar, time = tm)
    }
  }
  cbind(scenario = sc, n = n, rep = r, do.call(rbind, out))
}

R <- as.integer(Sys.getenv("NREP", "50"))
grid <- expand.grid(sc = names(scen), n = c(10000L, 40000L), r = seq_len(R), stringsAsFactors = FALSE)
f_sim <- "out/simulation_article.rds"
if (!file.exists(f_sim)) {
  t0 <- Sys.time()
  res <- mclapply(seq_len(nrow(grid)), function(i) one_rep(grid$sc[i], grid$n[i], grid$r[i]),
                  mc.cores = NCORES)
  ok <- vapply(res, is.data.frame, TRUE)
  if (!all(ok)) print(res[!ok][1])
  saveRDS(do.call(rbind, res[ok]), f_sim)
  cat("simulation time:", format(Sys.time() - t0), "\n")
}
