## Reproduces the figure of paper.md (ecoli.pdf). The genome of E. coli K-12 MG1655
## (GenBank U00096.1) is read from the FASTA file given as argument:
##   Rscript check_outputs.R /path/to/ecoli.fa
## The same figure, with the same seeds, is produced by the replication script of the JSS paper.
library(sdrimmR)
fa <- commandArgs(TRUE)[1]
states <- c("a", "c", "g", "t")
l <- readLines(fa)
eco <- strsplit(tolower(paste(l[-1], collapse = "")), "")[[1]]
eco <- eco[eco %in% states]
pol8 <- fit_sdmm(eco, 1, states, N = 1, degree = 8)
pol100 <- fit_sdmm(eco, 1, states, N = 1, degree = 100)
spl <- fit_sdmm(eco, 1, states, N = 200, lambda = 10)
spl100 <- fit_sdmm(eco, 1, states, N = 100, lambda = 10)
print(AIC(pol8, pol100, spl100, spl))
pos <- round(seq(0, length(eco) - 1, length.out = 1000))
skew <- function(P) (P[, "g"] - P[, "c"]) / (P[, "g"] + P[, "c"])
stat_letters <- function(m) t(sapply(pos, function(t) setNames(as.numeric(stationary_law(m, t)), states)))
eb <- boot_sdmm(spl, B = 20, type = "stationary", positions = pos, seed = 2)
sk <- apply(eb$replicates, 1, function(P) { colnames(P) <- states; skew(P) })
band <- t(apply(sk, 1, quantile, c(0.025, 0.975)))
F <- sliding_frequencies(eco, states, 50000)
idx <- seq(25001, nrow(F) - 25000, by = 2000)
pdf("ecoli.pdf", 10, 4.8)
par(mar = c(4, 4.5, 1, 1))
plot((idx - 1) / 1e6, skew(F[idx, ]), type = "l", col = "grey45", ylim = c(-0.15, 0.09),
     xlab = "position (Mb)", ylab = "GC skew (G - C)/(G + C)")
polygon(c(pos, rev(pos)) / 1e6, c(band[, 1], rev(band[, 2])), col = adjustcolor("firebrick", 0.3),
        border = NA)
lines(pos / 1e6, skew(stat_letters(spl)), col = "firebrick", lwd = 1.5)
lines(pos / 1e6, skew(stat_letters(pol100)), col = "#009E73", lwd = 1.5)
lines(pos / 1e6, skew(stat_letters(pol8)), col = "#0072B2", lwd = 2, lty = 2)
abline(v = c(1588774, 3923372) / 1e6, lty = 2)
text(c(1588774, 3923372) / 1e6, 0.088, c("ter (dif)", "oriC"), pos = 4, cex = 0.8)
legend("bottomleft", bg = "white", box.lty = 0, inset = 0.01, cex = 0.75, lwd = c(2, 1.5, 1.5, 8, 2), lty = c(2, 1, 1, 1, 1),
       col = c("#0072B2", "#009E73", "firebrick", adjustcolor("firebrick", 0.3), "grey45"),
       legend = c(sprintf("polynomial DMM, d = 8, %d parameters", pol8$npar),
                  sprintf("polynomial DMM, d = 100, %d parameters", pol100$npar),
                  sprintf("P-spline, N = 200, lambda = 10, %.0f parameters", spl$npar),
                  "95% parametric bootstrap band (20 replicates)", "sliding windows of 50 kb"))
dev.off()
