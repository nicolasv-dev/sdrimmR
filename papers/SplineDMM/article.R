## Tables and figures of the article "Drifting Markov models with matrix splines"
## Run from papers/SplineDMM after simulations.R:  Rscript article.R
## Heavy fits are cached in out/*.rds (delete them to recompute).
## Data: data/ecoli.fa (E. coli K-12 genome) and data/dna.alpha (alphabet of DRIMM).
## The C++ program DRIMM is timed if the environment variable DRIMM_BIN gives its executable:
##   DRIMM_BIN=/path/to/DRIMM/src/DRIMM Rscript article.R
## (the article reports DRIMM 2.7; option -ts is used only by the versions that have it, <= 2.6).

suppressPackageStartupMessages(library(sdrimmR))
dir.create("out", showWarnings = FALSE)
dir.create("fig", showWarnings = FALSE)
E <- c("a", "c", "g", "t")
DRIMM <- Sys.getenv("DRIMM_BIN", "")
has_drimm <- nzchar(DRIMM) && file.exists(DRIMM)
ALPHA <- normalizePath("data/dna.alpha", mustWork = TRUE)
if (has_drimm) {
  ## version of DRIMM ("DRIMM vX.Y" in its help) and option -ts (two-sided allers et retours,
  ## an option in DRIMM 2.6, the only method and no longer an option from DRIMM 2.7)
  h <- suppressWarnings(system2(DRIMM, "-h", stdout = TRUE, stderr = TRUE))
  DRIMM_LABEL <- paste("DRIMM", sub(".*DRIMM v([0-9.]+).*", "\\1", grep("DRIMM v[0-9]", h, value = TRUE)[1]))
  TS <- if (any(grepl(" -ts ", h, fixed = TRUE))) " -ts" else ""
}
bic_of <- function(f) -2 * f$loglik + log(f$nobs) * f$npar
aic_of <- function(f) -2 * f$loglik + 2 * f$npar
best <- function(fits, crit) fits[[which.min(vapply(fits, if (crit == "AIC") aic_of else bic_of, 0))]]
fmtn <- function(v, dg = 1) formatC(v, format = "f", digits = dg, big.mark = ",")
lrt <- function(a, b) {
  st <- 2 * (b$loglik - a$loglik); df <- b$npar - a$npar
  c(stat = st, df = df, log10p = pchisq(st, df, lower.tail = FALSE, log.p = TRUE) / log(10))
}

## ---------------------------------------------------------------- Figure 1: bases
pdf("fig/bases.pdf", 9, 3)
par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
x <- seq(0, 1, length.out = 401)
B <- splineBasis(x, N = 4, degree = 3)
matplot(x, B, type = "l", lty = 1, lwd = 1.5, xlab = "t/n", ylab = "", main = "B-splines, d = 3, N = 4 (SpM)")
abline(v = (0:4) / 4, lty = 3, col = "grey")
H <- splineBasis(x, N = 4, type = "hermite")
matplot(x, H[, c(1, 3, 5, 7, 9)], type = "l", lty = 1, lwd = 1.5, xlab = "t/n", ylab = "",
        main = "Hermite basis: values A_i (Spl)")
abline(v = (0:4) / 4, lty = 3, col = "grey")
matplot(x, H[, c(2, 4, 6, 8, 10)], type = "l", lty = 1, lwd = 1.5, xlab = "t/n", ylab = "",
        main = "Hermite basis: slopes B_i (Spl)")
abline(v = (0:4) / 4, lty = 3, col = "grey")
dev.off()

## ---------------------------------------------------------------- simulation study
sim <- readRDS("out/simulation_article.rds")
meth <- c("DMM, d by BIC", "SpM, N = 4, d = 3", "SpH/Spl, N = 4",
          "SpM LS, N by BIC", "SpM LS, N by AIC", "SpM P-spline LS, BIC", "SpM P-spline LS, AIC",
          "SpM EM, N by BIC", "SpM EM, N by AIC", "SpM softmax, BIC", "SpM softmax, AIC")
cell <- function(m, sc, n, v) mean(sim[[v]][sim$method == m & sim$scenario == sc & sim$n == n])
lines <- vapply(meth, function(m) {
  v <- unlist(lapply(c("S1", "S2", "S3"), function(sc) sapply(c(10000, 40000), function(n) 1e4 * cell(m, sc, n, "L2"))))
  p <- sapply(c("S1", "S2", "S3"), function(sc) cell(m, sc, 40000, "npar"))
  paste(m, "&", paste(formatC(v, format = "f", digits = 2), collapse = " & "), "&",
        paste(formatC(p, format = "f", digits = 0), collapse = " / "), "\\\\")
}, "")
writeLines(lines, "out/table_sim.tex")
## computing times of the simulation study (whole selection procedure for one sequence)
grp <- c(poly = "DMM (6 degrees)", spm4 = "SpM LS, Lagrange, $N = 4$", sph4 = "SpH two-sided, $N = 4$, 20 sweeps",
         ls = "SpM LS, B-splines (12 values of $N$)", pls = "SpM P-spline LS (11 values of $\\lambda$)",
         em = "SpM EM (12 values of $N$)", soft = "SpM softmax (11 values of $\\lambda$)")
tt <- aggregate(time ~ group + n, data = sim[!duplicated(sim[, c("scenario", "n", "rep", "group")]), ], FUN = median)
writeLines(vapply(names(grp), function(g) paste(grp[[g]], "&",
  formatC(tt$time[tt$group == g & tt$n == 10000], format = "f", digits = 3), "&",
  formatC(tt$time[tt$group == g & tt$n == 40000], format = "f", digits = 3), "\\\\"), ""), "out/table_simtime.tex")
np <- aggregate(npar ~ method + scenario, data = sim[sim$n == 40000, ], FUN = mean)
write.csv(np, "out/npar_sim.csv", row.names = FALSE)
w1 <- function(file, txt) writeLines(paste0(txt, "%"), file)
npf <- function(m) paste(sapply(c("S1", "S2", "S3"), function(sc)
  formatC(np$npar[np$method == m & np$scenario == sc], format = "f", digits = 0)), collapse = " / ")
w1("out/np_poly.tex", npf("DMM, d by BIC")); w1("out/np_ls.tex", npf("SpM LS, N by AIC"))
w1("out/np_pls.tex", npf("SpM P-spline LS, AIC")); w1("out/np_em.tex", npf("SpM EM, N by AIC"))
w1("out/np_sm.tex", npf("SpM softmax, AIC"))
tg <- function(g) formatC(tt$time[tt$group == g & tt$n == 40000], format = "f", digits = 2)
w1("out/simtime_text.tex", paste0(tg("ls"), " s for the least squares estimators, ", tg("pls"),
   " s for the P-splines, ", tg("em"), " s for EM and ", tg("soft"), " s for the logistic link (medians)"))

## boxplots (n = 40000)
keep <- c("DMM, d by BIC", "SpM, N = 4, d = 3", "SpH/Spl, N = 4", "SpM LS, N by AIC",
          "SpM P-spline LS, AIC", "SpM EM, N by AIC", "SpM softmax, AIC")
scen_names <- c(S1 = "S1 (quadratic drift)", S2 = "S2 (fast transition)", S3 = "S3 (oscillation)")
pdf("fig/boxplots.pdf", 10, 4.2)
layout(matrix(1:3, 1), widths = c(1.8, 1, 1))
for (sc in c("S1", "S2", "S3")) {
  par(mar = c(4, if (sc == "S1") 13 else 1, 2, 1))
  d <- sim[sim$scenario == sc & sim$n == 40000 & sim$method %in% keep, ]
  d$method <- factor(d$method, levels = rev(keep))
  boxplot(1e4 * L2 ~ method, data = d, horizontal = TRUE, las = 1, log = "x", ylab = "",
          xlab = expression(10^4 %*% L[2] ~ "error"), main = scen_names[sc],
          yaxt = if (sc == "S1") "s" else "n", col = "grey90")
}
dev.off()

## example of scenario S2 (one panel per state, context a)
P0 <- matrix(c(.40, .20, .25, .15, .25, .30, .25, .20, .20, .25, .35, .20, .15, .25, .20, .40), 4, byrow = TRUE)
P1 <- matrix(c(.15, .30, .20, .35, .30, .15, .35, .20, .35, .20, .15, .30, .25, .35, .25, .15), 4, byrow = TRUE)
truth <- fdmm(E, 1, 20000, function(x) { w <- plogis((x - 0.6) / 0.02); (1 - w) * P0 + w * P1 })
z <- simulate(truth, seed = 11)
fs <- best(lapply(10^seq(0, 5, 0.5), function(l) fitsdmm(z, 1, E, N = 20, method = "softmax", lambda = l)), "AIC")
fp <- best(lapply(1:6, function(d) fitsdmm(z, 1, E, N = 1, degree = d, method = "global")), "BIC")
f4 <- fitsdmm(z, 1, E, N = 4, method = "global")
w1("out/np_ex1.tex", sprintf("%.1f", fs$npar)); w1("out/np_ex2.tex", sprintf("%d, degree %d", fp$npar, fp$degree))
pdf("fig/example_S2.pdf", 10, 3.3)
plot(fs, type = "transitions", sequences = z, window = 1000, truth = truth, contexts = 1,
     label = "SpM softmax (AIC)", compare = list("DMM (BIC)" = fp, "SpM, N = 4, d = 3" = f4))
dev.off()

## ---------------------------------------------------------------- computing times
f_time <- "out/timing.rds"
if (!file.exists(f_time)) {
  tim <- list()
  for (n in c(1e4, 1e5, 1e6)) {
    tr <- fdmm(E, 1, n, function(x) { w <- (1 + sin(4 * pi * x)) / 2; (1 - w) * P0 + w * P1 })
    z <- simulate(tr, seed = 1)
    ti <- function(expr) system.time(expr)[["elapsed"]]
    row <- c(
      "SpM LS (Lagrange)" = ti(fitsdmm(z, 1, E, N = 20, method = "global")),
      "SpM LS (B-splines)" = ti(fitsdmm(z, 1, E, N = 20, method = "bspline")),
      "SpH (two-sided, 20 sweeps)" = ti(fitsdmm(z, 1, E, N = 20, method = "sequential", nar = 20, update = "two-sided")),
      "Spl (two-sided, 200 sweeps)" = ti(fitsdmm(z, 1, E, N = 20, method = "hermite", nar = 200, update = "two-sided")),
      "SpM EM" = ti(fitsdmm(z, 1, E, N = 20, method = "em")),
      "SpM softmax" = ti(fitsdmm(z, 1, E, N = 20, method = "softmax", lambda = 100)))
    if (has_drimm) {
      d <- tempfile("drimm"); dir.create(d); old <- setwd(d)
      writeFasta(z, "x.fa")
      run <- function(opt) ti(system2(DRIMM, c(strsplit(opt, " ")[[1]], "-order", "1", "-s", "x.fa", "-a", ALPHA,
                                               "-out", "r", "-nv"), stdout = FALSE, stderr = FALSE))
      row <- c(row, setNames(c(run("-SpM -deg 3 -N 20"), run(paste0("-SpH -N 20 -Nar 20", TS)),
                               run(paste0("-Spl -N 20 -Nar 200", TS))),
                             paste(DRIMM_LABEL, c("-SpM", paste0("-SpH", TS), paste0("-Spl", TS)))))
      setwd(old); unlink(d, TRUE)
    }
    tim[[as.character(n)]] <- row
  }
  saveRDS(do.call(cbind, tim), f_time)
}
tim <- readRDS(f_time)
print(tim)
writeLines(vapply(rownames(tim), function(r) paste(sub("^(DRIMM [0-9.]+) (-[A-Za-z]+)( -ts)?$", "\\1 \\\\code{\\2\\3}", r), "&",
  paste(formatC(tim[r, ], format = "f", digits = 2), collapse = " & "), "\\\\"), ""), "out/table_time.tex")

## ---------------------------------------------------------------- phage lambda
data(lambda)
f_lam <- "out/lambda_article.rds"
if (!file.exists(f_lam)) {
  L <- list()
  L$hom <- fitsdmm(lambda, 1, E, N = 1, degree = 0)
  pol <- lapply(1:7, function(d) fitsdmm(lambda, 1, E, N = 1, degree = d, method = "global"))
  L$polB <- best(pol, "BIC"); L$polA <- best(pol, "AIC"); L$pol3 <- pol[[3]]
  L$spm4 <- fitsdmm(lambda, 1, E, N = 4, method = "global")
  c1 <- lapply(2:30, function(N) fitsdmm(lambda, 1, E, N = N, degree = 3, smoothness = 1, method = "bspline"))
  L$c1B <- best(c1, "BIC"); L$c1A <- best(c1, "AIC")
  em <- lapply(2:30, function(N) fitsdmm(lambda, 1, E, N = N, method = "em"))
  L$emB <- best(em, "BIC"); L$emA <- best(em, "AIC")
  L$em4 <- em[[3]]; L$em20 <- em[[19]]
  sl <- unlist(lapply(c(20, 40, 80), function(N) lapply(10^seq(-1, 4, 0.5), function(l)
    fitsdmm(lambda, 1, E, N = N, method = "softmax", lambda = l))), recursive = FALSE)
  L$smB <- best(sl, "BIC"); L$smA <- best(sl, "AIC")
  saveRDS(L, f_lam)
}
L <- readRDS(f_lam)
lab <- function(name, f, model) {
  det <- if (f$N == 1 && f$method != "softmax") paste0("$d=", f$degree, "$")
         else paste0("$N=", f$N, "$", if (f$lambda > 0) paste0(", $\\lambda=10^{", round(log10(f$lambda), 1), "}$") else "")
  paste(name, "&", model, "&", det, "&", fmtn(f$loglik), "&", fmtn(f$npar), "&", fmtn(aic_of(f)), "&", fmtn(bic_of(f)), "\\\\")
}
writeLines(c(lab("homogeneous Markov chain", L$hom, "--"),
             lab("DMM (BIC)", L$polB, "DMM"), lab("DMM (AIC)", L$polA, "DMM"),
             lab("cubic, $N = 4$", L$spm4, "SpM LS"),
             lab("cubic, $N$ by BIC", L$c1B, "SpH/Spl LS"), lab("cubic, $N$ by AIC", L$c1A, "SpH/Spl LS"),
             lab("cubic, $N$ by BIC", L$emB, "SpM EM"), lab("cubic, $N$ by AIC", L$emA, "SpM EM"),
             lab("P-spline, BIC", L$smB, "SpM softmax"), lab("P-spline, AIC", L$smA, "SpM softmax")),
           "out/table_lambda.tex")
w1("out/lam_sm.tex", sprintf("$N = %d$, $\\lambda = 10^{%.1f}$, %.1f effective parameters", L$smA$N, log10(L$smA$lambda), L$smA$npar))
w1("out/lam_em.tex", sprintf("$N = %d$, %d parameters", L$emA$N, L$emA$npar))
w1("out/lam_pol.tex", sprintf("degree %d, %d parameters", L$polB$degree, L$polB$npar))
lr <- rbind("EM N=20 vs N=4" = lrt(L$em4, L$em20), "EM N=4 vs cubic DMM" = lrt(L$pol3, L$em4),
            "EM AIC vs cubic DMM" = lrt(L$pol3, L$emA))
print(lr); saveRDS(lr, "out/lrt_lambda.rds")
pdf("fig/lambda.pdf", 10, 7)
plot(L$smA, sequences = lambda, window = 2000, label = sprintf("SpM softmax (AIC), %.1f parameters", L$smA$npar),
     compare = setNames(list(L$emA, L$polB), c(sprintf("SpM EM (AIC), %d parameters", L$emA$npar),
                                                 sprintf("DMM (BIC), %d parameters", L$polB$npar))))
dev.off()
pdf("fig/lambda_transitions.pdf", 10, 8)
plot(L$smA, type = "transitions", sequences = lambda, window = 2000, label = "SpM softmax (AIC)",
     compare = list("DMM (BIC)" = L$polB))
dev.off()
print(sapply(L, function(f) c(N = f$N, d = f$degree, lambda = f$lambda, ll = f$loglik, npar = f$npar,
                               AIC = aic_of(f), BIC = bic_of(f))))

## ---------------------------------------------------------------- Escherichia coli K-12
f_ec <- "out/ecoli_article.rds"
if (!file.exists(f_ec)) {
  l <- readLines("data/ecoli.fa")
  x <- strsplit(tolower(paste(l[-1], collapse = "")), "")[[1]]; x <- x[x %in% E]
  EC <- list(n = length(x) - 1)
  tm <- list()
  tm$pol <- system.time(pol <- lapply(1:8, function(d) fitsdmm(x, 1, E, N = 1, degree = d, method = "global")))[["elapsed"]]
  EC$polB <- best(pol, "BIC"); EC$polA <- best(pol, "AIC"); EC$pol3 <- pol[[3]]
  tm$em <- system.time(em <- lapply(c(5, 10, 20, 40, 80, 160), function(N) fitsdmm(x, 1, E, N = N, method = "em")))[["elapsed"]]
  EC$emB <- best(em, "BIC"); EC$emA <- best(em, "AIC"); EC$em5 <- em[[1]]; EC$em160 <- em[[6]]
  tm$sm <- system.time(sm <- unlist(lapply(c(50, 100, 200), function(N) lapply(10^(0:5), function(l)
    fitsdmm(x, 1, E, N = N, method = "softmax", lambda = l))), recursive = FALSE))[["elapsed"]]
  EC$smB <- best(sm, "BIC"); EC$smA <- best(sm, "AIC")
  EC$sm100 <- sm[[which(sapply(sm, function(f) f$N == 100 && f$lambda == 100))]]
  EC$time <- unlist(tm); EC$nfits <- c(pol = 8, em = 6, sm = 18)
  ## curves: GC skew (G - C)/(G + C) of the stationary laws, and sliding windows
  pos <- round(seq(1, EC$n, length.out = 1500))
  letters_law <- function(m) {
    P <- t(sapply(pos, function(t) getStationaryLaw(m, t)))
    sapply(E, function(v) rowSums(P[, substring(colnames(P), 1, 1) == v, drop = FALSE]))
  }
  EC$pos <- pos
  EC$law <- lapply(list(pol = EC$polA, smB = EC$smB, sm100 = EC$sm100), letters_law)
  F <- slidingFrequencies(x, E, 50000)
  idx <- seq(25001, nrow(F) - 25000, by = 1000)
  EC$win <- data.frame(t = idx - 1, F[idx, ])
  saveRDS(EC, f_ec)
}
EC <- readRDS(f_ec)
skew <- function(m) (m[, "g"] - m[, "c"]) / (m[, "g"] + m[, "c"])
pdf("fig/ecoli.pdf", 10, 4.2)
par(mar = c(4, 4.5, 1, 1))
plot(EC$win$t / 1e6, (EC$win$g - EC$win$c) / (EC$win$g + EC$win$c), type = "l", col = "grey65",
     xlab = "position (Mb)", ylab = "GC skew (G - C)/(G + C)", ylim = c(-0.115, 0.075))
abline(v = c(1588773, 3925744) / 1e6, lty = 2)
text(c(1588773, 3925744) / 1e6, 0.072, c("ter (dif)", "oriC"), pos = 4, cex = 0.8)
cols <- c("#0072B2", "#E69F00", "firebrick")
for (i in 1:3) lines(EC$pos / 1e6, skew(EC$law[[i]]), col = cols[i], lwd = 2)
legend("bottomleft", c(sprintf("DMM, d = %d (AIC), %d parameters", EC$polA$degree, EC$polA$npar),
                       sprintf("SpM softmax, N = %d (BIC), %.1f parameters", EC$smB$N, EC$smB$npar),
                       sprintf("SpM softmax, N = 100, lambda = 100, %.1f parameters", EC$sm100$npar),
                       "frequencies in windows of 50 kb"),
       col = c(cols, "grey65"), lwd = 2, bty = "n", cex = 0.8, ncol = 2)
dev.off()
labE <- function(name, f, model) {
  det <- if (f$N == 1) paste0("$d=", f$degree, "$")
         else paste0("$N=", f$N, "$", if (f$lambda > 0) paste0(", $\\lambda=10^{", round(log10(f$lambda), 1), "}$") else "")
  paste(name, "&", model, "&", det, "&", fmtn(f$loglik, 0), "&", fmtn(f$npar), "&", fmtn(aic_of(f), 0), "&",
        fmtn(bic_of(f), 0), "\\\\")
}
writeLines(c(labE("DMM (BIC)", EC$polB, "DMM"), labE("DMM (AIC)", EC$polA, "DMM"),
             labE("cubic, $N$ by BIC", EC$emB, "SpM EM"), labE("cubic, $N$ by AIC", EC$emA, "SpM EM"),
             labE("P-spline, BIC", EC$smB, "SpM softmax"), labE("P-spline, AIC", EC$smA, "SpM softmax"),
             labE("P-spline (Figure 6)", EC$sm100, "SpM softmax")), "out/table_ecoli.tex")
w1("out/ecoli_n.tex", formatC(EC$n + 1, format = "d", big.mark = "\\,"))
w1("out/ec_pol.tex", sprintf("degree %d, %d parameters", EC$polA$degree, EC$polA$npar))
w1("out/ec_smb.tex", sprintf("$N = %d$, $\\lambda = 10^{%d}$, %.1f effective parameters", EC$smB$N, round(log10(EC$smB$lambda)), EC$smB$npar))
w1("out/ec_sm.tex", sprintf("%.1f effective parameters", EC$sm100$npar))
lrE <- rbind("EM N=160 vs N=5" = lrt(EC$em5, EC$em160), "EM N=5 vs cubic DMM" = lrt(EC$pol3, EC$em5))
print(lrE); saveRDS(lrE, "out/lrt_ecoli.rds")
print(EC$time / EC$nfits)
