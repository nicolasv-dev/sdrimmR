---
title: 'sdrimmR: Drifting Markov Models with Polynomial Splines in `R`'
tags:
  - R
  - C++
  - statistics
  - Markov chains
  - non-homogeneous Markov chains
  - splines
  - DNA sequences
authors:
  - name: Nicolas Vergne
    orcid: 0000-0001-5757-074X
    affiliation: 1
affiliations:
 - name: Laboratory of Mathematics Raphaël Salem (LMRS), UMR CNRS 6085, University of Rouen Normandy, France
   index: 1
date: 20 November 2026
year: 2026
citation_author: Vergne
journal: JOSS
bibliography: paper.bib
output: rticles::joss_article
---

# Summary

Drifting Markov models (DMMs) [@Vergne:2008; @Barbu:2019] are non-homogeneous Markov chains of order $k$ whose transition matrix $\Pi_{t/n}$ evolves smoothly along a sequence $X_0, \ldots, X_n$. In the polynomial DMMs, $x = t/n \mapsto \Pi_x$ is a matrix polynomial. The package `sdrimmR` implements **spline DMMs** [@Vergne:SplineDMM], in which $\Pi_x$ is a matrix spline: a matrix polynomial of degree $d$ on each of $N$ segments $[\alpha_{i-1}, \alpha_i]$, with continuity of the derivatives of order $0, \ldots, r$ at the knots. Three models are available: SpM, of any degree $d$ with $r = d - 1$, and two parametrizations of the cubic splines with $r = 1$, in a power basis (SpH) and in a Hermite basis (Spl). In a B-spline basis,
$$\Pi_x = \sum_{j=1}^{p} B_j(x)\, \Theta_j, \qquad p = d + 1 + (N-1)(d-r),$$
where $B_1, \ldots, B_p$ is a basis of the spline space [@deBoor:2001]. Polynomial DMMs ($N = 1$) and piecewise homogeneous Markov chains ($d = 0$) are particular cases.

Models are estimated with the function `fitsdmm()`, whose core is written in C++ with `Rcpp` and `RcppArmadillo` [@Rcpp; @RcppArmadillo]. It provides six estimators (argument `method`):

* `"bspline"`: (penalized) least squares in a B-spline basis, in closed form, for all the models, with an optional difference penalty, i.e., P-splines [@Eilers:1996];
* `"global"`: least squares for SpM in the power basis of each segment, the continuity conditions being handled by Lagrange multipliers [@Vergne:2008b];
* `"sequential"` (SpH) and `"hermite"` (Spl): least squares by "allers et retours" along the sequence [@Vergne:2008b], the value and the derivative of the spline at each knot being re-estimated with the data of the two adjacent segments (`update = "two-sided"`, a block Gauss--Seidel algorithm that converges to the least squares estimator);
* `"em"`: maximum likelihood under the constraint that the B-spline coefficient matrices $\Theta_j$ are stochastic, so that $\Pi_x$ is a mixture of transition matrices; EM algorithm [@Dempster:1977];
* `"softmax"`: penalized maximum likelihood with a multinomial logistic link [@Agresti:2013], $\Pi_x(u,\cdot) = \mathrm{softmax}(\sum_j B_j(x)\beta_j(u,\cdot))$; Newton--Raphson.

The estimation can be based on one or several sequences. The function returns an object of S3 class `sdmm`, for which it is possible to:

* compute, at any position, the transition matrix with `getTransitionMatrix()` and its stationary law with `getStationaryLaw()`, and the marginal laws along the sequence with `stateProbabilities()`;
* simulate sequences (`simulate()`);
* compute log-likelihoods, AIC and BIC with the correct (effective) number of parameters (`loglik()`, `aic()`, `bic()`, `logLik()`), and select the number of segments and the penalty (`selectsdmm()`);
* plot the transition probabilities with local empirical frequencies (`plot()`, `localFrequencies()`) and compare models (`pidistance()`).

Models can also be specified by their B-spline coefficients (`sdmm()`) or by any function $x \mapsto \Pi_x$ (`fdmm()`), e.g., to simulate from a known drift. Models estimated by the C++ program DRIMM 2.8 [@DRIMM], which implements the least squares estimators of SpM, SpH and Spl, or with its web interface WebDRIMM 2.0 [@WebDRIMM], can be read with `readDrimm()`.

# Statement of need

Homogeneous Markov chains are inadequate for heterogeneous sequences such as genomes, whose composition varies along the sequence. Polynomial DMMs [@Vergne:2008], implemented in `drimmR` [@drimmR] and generalized in `gdrimmR` [@Dumitru:2026], introduce a smooth drift with few parameters, but polynomials are global: a local change of composition requires a high degree. Splines are the standard answer of nonparametric regression [@Wahba:1990; @Ruppert:2003]. Spline DMMs [@Vergne:2008b; @Vergne:SplineDMM] use matrix splines to describe the transition matrices: they are as good as polynomial DMMs for smooth drifts and much better for local features, such as the local peaks of composition of the phage lambda or the abrupt switches of the GC skew of bacterial genomes. `sdrimmR` provides fast estimators of these models (a few seconds for a bacterial genome), including maximum likelihood estimators that guarantee stochastic transition matrices, and model selection tools. Researchers analysing heterogeneous sequences (genomics, but also eye-tracking, sports or behavioral data) could be interested in this package.

# State of the field

Homogeneous Markov chains are handled by `markovchain` [@Spedicato:2017], hidden Markov models by `depmixS4` [@Visser:2010], semi-Markov models by `smmR` [@Barbu:2023]. Polynomial and generalized linear DMMs are implemented in `drimmR` [@drimmR] and `gdrimmR` [@Dumitru:2026]. Generic spline regression is available in `splines` and `mgcv` [@Wood:2017], but not for the transition matrices of a Markov chain, with stochasticity constraints, decoupling over the contexts and DMM-specific tools. The C++ program DRIMM [@DRIMM] and its web interface WebDRIMM [@WebDRIMM] estimate spline DMMs by least squares; `sdrimmR` is the first R package for spline DMMs, with maximum likelihood and penalized estimators and model selection.

# Quickstart

The package can be installed from its source directory:

```r
install.packages("sdrimmR", repos = NULL, type = "source")
```

Load the library and the genome of the phage lambda (48502 nucleotides):

```r
library(sdrimmR)
data(lambda)
states <- c("a", "c", "g", "t")
```

A cubic SpM with $N = 4$ segments can be estimated by least squares with Lagrange multipliers or in closed form in the B-spline basis: the estimators are the same, but the linear systems of the latter are much better conditioned:

```r
m_glob <- fitsdmm(lambda, order = 1, states = states, N = 4,
                  degree = 3, method = "global")
m_bs   <- fitsdmm(lambda, 1, states, N = 4, degree = 3,
                  method = "bspline")
c(min(m_glob$rcond), min(m_bs$rcond))
pidistance(m_glob, m_bs)$mean
```

```
[1] 2.470041e-08 2.120769e-02
[1] 1.517425e-20
```

The allers et retours of SpH converge to the closed form least squares estimator of the cubic splines with continuous first derivative, which has 120 parameters, against 84 for the cubic SpM:

```r
m_q <- fitsdmm(lambda, 1, states, N = 4, method = "sequential",
               nar = 5, update = "two-sided")
m_c1 <- fitsdmm(lambda, 1, states, N = 4, degree = 3,
                smoothness = 1, method = "bspline")
c(distance = pidistance(m_q, m_c1)$mean, npar.SpH = m_q$npar,
  npar.SpM = m_glob$npar)
```

```
    distance     npar.SpH     npar.SpM 
8.064149e-07 1.200000e+02 8.400000e+01 
```

Penalized maximum likelihood with a logistic link and 20 segments, with the penalty selected by BIC, and maximum likelihood with stochastic coefficients and $N$ selected by BIC:

```r
sel <- selectsdmm(lambda, 1, states, N = 20, lambda = 10^(0:5),
                  method = "softmax", criterion = "BIC")
m_em <- selectsdmm(lambda, 1, states, N = 1:10,
                   method = "em")$best
sapply(list(global = m_glob, em = m_em, softmax = sel$best), BIC)
```

```
  global       em  softmax 
133124.5 133044.3 133031.0 
```

The transition matrix at position $t = 24000$, a plot of the transition probabilities with local frequencies, and a simulated sequence:

```r
round(getTransitionMatrix(sel$best, pos = 24000), 4)
```

```
       a      c      g      t
a 0.3089 0.1964 0.2010 0.2937
c 0.3112 0.2081 0.2370 0.2437
g 0.2546 0.2692 0.2270 0.2492
t 0.2040 0.2227 0.2652 0.3081
```

```r
x <- simulate(sel$best, seed = 1)
```

BIC keeps the large scale trend of the genome. With more knots and AIC, the splines also follow
the local peaks of composition, which polynomial DMMs cannot represent; `plot()` shows, for each
nucleotide, $P(X_t = v)$ under several models together with sliding window frequencies:

```r
m_p5 <- fitsdmm(lambda, 1, states, N = 1, degree = 5,
                method = "global")
m_peaks <- fitsdmm(lambda, 1, states, N = 80, method = "softmax",
                   lambda = 10)
sapply(list(poly.d5 = m_p5, spline.N80 = m_peaks), AIC)
```

```
   poly.d5 spline.N80 
  132410.5   132020.9 
```

```r
plot(m_peaks, sequences = lambda, window = 2000,
     compare = list("polynomial DMM, d = 5" = m_p5))
```

# References
