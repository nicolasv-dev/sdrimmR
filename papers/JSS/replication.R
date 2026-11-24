## Replication script of the JSS paper "sdrimmR: An R Package for Drifting Markov Models
## with Polynomial Splines". Run from papers/JSS: Rscript replication.R
## Writes the printed outputs in out/*.txt and the figures in fig/*.pdf.

library("sdrimmR")
dir.create("out", showWarnings = FALSE)
dir.create("fig", showWarnings = FALSE)
options(width = 76, digits = 7)
sink_out <- function(file, expr) {
  sink(file.path("out", file)); on.exit(sink())
  print(expr)
}

data("lambda", package = "sdrimmR")
states <- c("a", "c", "g", "t")

## Section 4.1: bases
pdf("fig/bases.pdf", 9, 3)
par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
x <- seq(0, 1, length.out = 401)
for (tp in c("bspline", "hermite", "power")) {
  B <- splineBasis(x, N = 4, degree = 3, type = tp)
  if (tp == "power") B <- B[, 9:12]
  matplot(x, B, type = "l", lty = 1, lwd = 1.5, xlab = "x = t/n", ylab = "",
          main = c(bspline = "cubic B-splines (N = 4)", hermite = "Hermite basis (N = 4)",
                   power = "power basis, 3rd segment")[tp])
  abline(v = (0:4) / 4, lty = 3, col = "grey")
}
dev.off()

## Section 4.2: global estimator = B-spline least squares
m_glob <- fitsdmm(lambda, order = 1, states = states, N = 4, degree = 3, method = "global")
m_bs <- fitsdmm(lambda, order = 1, states = states, N = 4, degree = 3, method = "bspline")
sink_out("glob.txt", m_glob)
sink_out("glob_bs.txt", c(distance = pidistance(m_glob, m_bs)$mean,
                          rcond.global = min(m_glob$rcond), rcond.bspline = min(m_bs$rcond)))

## Section 4.3: allers et retours
m_h2 <- fitsdmm(lambda, 1, states, N = 4, method = "hermite", nar = 3, update = "two-sided")
sink_out("ar.txt", signif(m_h2$criterion[1, ], 7))
m_b31 <- fitsdmm(lambda, 1, states, N = 4, degree = 3, smoothness = 1, method = "bspline")
m_h3 <- fitsdmm(lambda, 1, states, N = 4, method = "hermite", nar = 200, update = "two-sided")
sink_out("ar_conv.txt", pidistance(m_h3, m_b31)$mean)
m_q <- fitsdmm(lambda, 1, states, N = 4, method = "sequential", nar = 5, update = "two-sided")
sink_out("seq_conv.txt", c(distance = pidistance(m_q, m_b31)$mean, npar.C1 = m_b31$npar,
                           npar.C2 = m_bs$npar))

## Section 4.4: new estimators
m_em <- fitsdmm(lambda, 1, states, N = 4, method = "em")
m_sm <- fitsdmm(lambda, 1, states, N = 20, method = "softmax", lambda = 1000)
sink_out("new.txt", rbind(loglik = c(bspline = m_bs$loglik, em = m_em$loglik, softmax = m_sm$loglik),
                          npar = c(m_bs$npar, m_em$npar, m_sm$npar)))
sink_out("sm.txt", m_sm)

## Section 5: model selection on the phage lambda
sel_ls <- selectsdmm(lambda, 1, states, N = 1:10, method = "bspline")
sink_out("sel_ls.txt", sel_ls$table)
sel_sm <- selectsdmm(lambda, 1, states, N = 20, lambda = 10^(0:5), method = "softmax")
sink_out("sel_sm.txt", sel_sm$table)
pol <- sapply(1:6, function(d) BIC(fitsdmm(lambda, 1, states, N = 1, degree = d, method = "global")))
sink_out("poly.txt", setNames(round(pol, 1), paste0("d=", 1:6)))
sink_out("tm.txt", round(getTransitionMatrix(sel_sm$best, pos = 24000), 4))
## Section 5.2: local peaks (AIC)
m_p5 <- fitsdmm(lambda, 1, states, N = 1, degree = 5, method = "global")
sel_em <- selectsdmm(lambda, 1, states, N = 2:30, method = "em", criterion = "AIC")
m_peaks <- fitsdmm(lambda, 1, states, N = 80, method = "softmax", lambda = 10)
mods <- list(poly.d5 = m_p5, em = sel_em$best, softmax.N80 = m_peaks)
sink_out("aic.txt", rbind(AIC = sapply(mods, AIC), npar = sapply(mods, function(m) m$npar)))
sink_out("em_N.txt", sel_em$best$N)
m_p3 <- fitsdmm(lambda, 1, states, N = 1, degree = 3, method = "em")
lrt <- function(a, b) {
  st <- 2 * (b$loglik - a$loglik); df <- b$npar - a$npar
  c(statistic = st, df = df, log10.p = pchisq(st, df, lower.tail = FALSE, log.p = TRUE) / log(10))
}
sink_out("lrt.txt", round(lrt(m_p3, sel_em$best), 1))
pdf("fig/lambda.pdf", 10, 7)
plot(m_peaks, sequences = lambda, window = 2000, label = "softmax P-spline, N = 80",
     compare = list("EM cubic spline (AIC)" = sel_em$best, "polynomial DMM, d = 5" = m_p5))
dev.off()

## Section 6: simulation from a known drift
P0 <- matrix(c(.40, .20, .25, .15, .25, .30, .25, .20,
               .20, .25, .35, .20, .15, .25, .20, .40), 4, byrow = TRUE)
P1 <- matrix(c(.15, .30, .20, .35, .30, .15, .35, .20,
               .35, .20, .15, .30, .25, .35, .25, .15), 4, byrow = TRUE)
truth <- fdmm(states, order = 1, length = 20000, Pi = function(x) {
  w <- plogis((x - 0.6) / 0.02)
  (1 - w) * P0 + w * P1
})
z <- simulate(truth, seed = 11)
fits <- list(
  polynomial = selectsdmm(z, 1, states, N = 1, degree = 1:6, method = "global")$best,
  global.N4 = fitsdmm(z, 1, states, N = 4, method = "global"),
  sph.N4 = fitsdmm(z, 1, states, N = 4, method = "sequential", nar = 20, update = "two-sided"),
  ls.AIC = selectsdmm(z, 1, states, N = 1:12, method = "bspline", criterion = "AIC")$best,
  em.AIC = selectsdmm(z, 1, states, N = 1:12, method = "em", criterion = "AIC")$best,
  softmax.AIC = selectsdmm(z, 1, states, N = 20, lambda = 10^seq(0, 5, 0.5),
                           method = "softmax", criterion = "AIC")$best)
sink_out("simu.txt", rbind(L2 = round(1e4 * sapply(fits, function(f) pidistance(f, truth)$mean), 2),
                          npar = round(sapply(fits, function(f) f$npar), 1)))
pdf("fig/simu.pdf", 10, 3.3)
plot(fits$softmax.AIC, type = "transitions", sequences = z, window = 1000, truth = truth,
     contexts = 1, label = "softmax P-spline (AIC)",
     compare = list("polynomial DMM" = fits$polynomial, "SpM, N = 4, d = 3" = fits$global.N4))
dev.off()
sessionInfo()
