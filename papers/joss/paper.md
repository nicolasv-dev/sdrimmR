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
date: 31 December 2026
year: 2026
citation_author: Vergne
journal: JOSS
bibliography: paper.bib
output: rticles::joss_article
---

# Summary

Drifting Markov models (DMMs) [@Vergne:2008; @Barbu:2019] are non-homogeneous Markov chains of
order $k$ whose transition matrix $\Pi_{t/n}$ varies along a sequence $X_0, \ldots, X_n$. The
package `sdrimmR` implements **spline DMMs** [@Vergne:2008b; @Vergne:SplineDMM], in which
$x = t/n \mapsto \Pi_x$ is a matrix spline: a matrix polynomial of degree $d$ on each of $N$
segments, glued at the knots with continuous derivatives. In a B-spline basis [@deBoor:2001],
$$\Pi_x = \sum_{j=1}^{p} B_j(x)\, \Theta_j ,$$
a combination of a few matrices with local, non-negative weights. These models were introduced in a
PhD thesis [@Vergne:2008b], for any order and any finite alphabet. With stochastic
coefficients $\Theta_j$, the transition matrix is at each position a mixture of at most $d + 1$
stochastic matrices, hence a transition matrix by construction, and it remains one when knots are
inserted. Polynomial DMMs ($N = 1$) and piecewise homogeneous chains ($d = 0$) are particular
cases. The function `fit_sdmm()` provides six
estimation methods: least squares in closed form in a B-spline basis or with Lagrange multipliers, least
squares by block updates along the segments for cubic splines with a continuous first derivative,
P-spline least squares [@Eilers:1996], maximum likelihood with stochastic coefficients by an EM
algorithm [@Dempster:1977], and penalized maximum likelihood with a multinomial logistic link. The
maximum likelihood methods always give transition matrices; the least squares estimates have rows
of sum one, and their negative values, if any, are set to zero and reported. The
package also selects the number of segments and the penalty (`select_sdmm()`, by AIC, BIC or
generalized cross-validation), compares models by blocked cross-validation (`cv_sdmm()`),
simulates sequences, computes parametric bootstrap confidence bands (`boot_sdmm()`), and handles
sets of sequences of different lengths (absolute or relative positions, or given sizes of the
chains; criteria summed or estimators averaged, as in `drimmR`).

# Statement of need

The composition of a genome varies along it, and homogeneous Markov chains are inadequate models
of such sequences. Polynomial DMMs, implemented in `drimmR` [@drimmR], introduce a smooth drift
with few parameters, but polynomials are global: a local change of composition requires a high
degree. Spline DMMs follow local peaks and abrupt changes of composition with a moderate number of
parameters, while keeping the interpretation of DMMs: at each position, the transition matrix is a
combination of a few matrices attached to regions of the sequence. With stochastic coefficients, a
smooth drift is approximated with an error of order
$N^{-2}$ with $N$ segments, against $1/d$ for a polynomial DMM of degree $d$
[@Vergne:SplineDMM], and the fitted model remains a Markov chain that can be simulated and whose
stationary and marginal laws are computed along the sequence. `sdrimmR` makes these models usable on
real data: the computing time of the least squares and P-spline estimators is linear in the length of
the sequence, and a fit with 200 segments takes about 3 seconds for a bacterial genome of
4.6 million bases, against 47 seconds for a polynomial DMM of degree 100, whose basis functions are
all non-zero at each position; the selection and bootstrap tools give a
complete analysis. It is intended for researchers who analyse heterogeneous sequences: genomes in
the first place, but also other categorical sequences whose dynamics change along the sequence.

# State of the field

Homogeneous Markov chains are handled by `markovchain` [@Spedicato:2017], hidden Markov models by
`depmixS4` [@Visser:2010] and `hmmTMB` [@hmmTMB], semi-Markov models by `smmR` [@Barbu:2023] and
polynomial DMMs by `drimmR` [@drimmR]. A varying-coefficient multinomial model of the transitions
can be fitted with `mgcv` [@Wood:2017], with a similar accuracy, but without the
tools specific to DMMs: stochastic coefficients, stationary and marginal laws along the sequence,
comparison of models, simulation. `sdrimmR` is the first R package for spline DMMs.

# Software design

The computational core is written in C++ with `Rcpp` and `RcppArmadillo` [@Rcpp; @RcppArmadillo].
All the criteria decouple over the contexts $u \in E^k$: the sufficient statistics (Gram matrices
of the B-splines and cross products with the indicators of the states) are computed in one pass
over the sequences, with only $d + 1$ non-zero B-splines at each position. The least squares
estimators, in closed form or by block updates, then reduce to linear systems for each context; EM
and Newton--Raphson iterate over the transitions. The Gram matrices are stored in full, so that
time and memory grow at least as the square of the number of segments beyond about a thousand.
Contexts that are never observed have uniform transition probabilities, are not counted as
parameters and are reported by a warning. Models are S3 objects of class `sdmm` (or `fdmm` for a drift given by
any function $x \mapsto \Pi_x$) with the usual methods (`print`, `summary`, `coef`, `logLik`,
`nobs`, `simulate`, `plot`). `logLik(m, sequences)` evaluates any sequences under any model and
returns an object of class `logLik`, so that `AIC()` and `BIC()` of `stats` apply directly. The
names follow `drimmR` (`fit_sdmm()` as `fit_dmm()`, `transition_matrix()`, `stationary_law()`), and the two packages can be attached together:
these functions accept the models of both. Marginal laws are propagated in C++, and transition matrices are
computed by blocks of positions for the simulation of long sequences. The several implementations
of the least squares estimators (B-spline basis, Lagrange multipliers, block updates) give
the same estimator and are checked against each other in the tests, which also run in continuous
integration with `R CMD check --as-cran`.

\autoref{fig:ecoli} shows the GC skew $(G - C)/(G + C)$ of the stationary laws of $\Pi_{t/n}$
along the genome of *Escherichia coli* K-12 (GenBank U00096.1, 4.6 million bases), under polynomial
DMMs of degree 8 and 100 and under a P-spline with 200 segments, with a parametric bootstrap
band from `boot_sdmm()`. The spline locates the abrupt switches of the skew near the origin and the
terminus of replication, which the polynomial of degree 8 smooths out. The polynomial of degree 100
also locates them, but its AIC is larger than that of the P-spline by about 7,000. At equal
numbers of parameters (about 1,200), the AIC of a P-spline with 100 segments is smaller by about
1,000 than that of the polynomial of degree 100.

![GC skew of the stationary laws along the genome of *E. coli* K-12: polynomial DMMs of degree 8 and
100 and P-spline ($N = 200$, $\lambda = 10$),
with the 95% parametric bootstrap band of the P-spline (20 replicates) and the skew
in sliding windows of 50 kb (grey).\label{fig:ecoli}](ecoli.pdf)

A typical session is:

```r
library(sdrimmR)
data(lambda)
states <- c("a", "c", "g", "t")
sel <- select_sdmm(lambda, 1, states, N = 40, lambda = 10^(-1:4),
                   method = "softmax", criterion = "AIC")
plot(sel$best, sequences = lambda, window = 2000)
bs <- boot_sdmm(fit_sdmm(lambda, 1, states, N = 40, lambda = 10), B = 100)
plot(bs)
```

# Research impact statement

`sdrimmR` is the software of the companion methodological paper [@Vergne:SplineDMM], where it is
used to analyse the genomes of the phage lambda and of *E. coli* (local peaks of composition,
switches of the GC skew, GC-poor cryptic prophages) and in a simulation study comparing spline DMMs
with polynomial DMMs and hidden Markov models. A longer article on the use of the package, with a
complete workflow, a comparison of the methods and computing times, is in preparation for the
*Journal of Statistical Software*; it shares \autoref{fig:ecoli} with this paper. `sdrimmR` extends the family of packages for drifting
Markov models (`drimmR`, `smmR`) with spline models, new estimators and inference tools.

# AI usage disclosure

The code, tests and documentation of `sdrimmR`, and drafts of this paper, were written with the
help of Claude (Anthropic; Claude Opus models, through Claude Code). The author designed the models
and the package, took the design decisions, directed the work at each step, and reviewed and
tested the code, in particular by comparing the implementations with each other and with `drimmR`.
The author takes full responsibility for the software and the paper.

# References
