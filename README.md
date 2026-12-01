# sdrimmR

Drifting Markov models with polynomial splines in R.

A drifting Markov model (DMM) of order k is a non-homogeneous Markov chain
`X_0, ..., X_n` whose transition matrix `Pi_{t/n}` varies along the sequence.
In the polynomial DMMs of Vergne (2008) (package **drimmR**), `x = t/n -> Pi_x`
is a polynomial of degree `d`. In **sdrimmR**, it is a **polynomial spline**:
`[0, 1]` is cut into `N` segments, `Pi_x` is a polynomial of degree `d` on each
segment, and the pieces are glued with continuous derivatives at the knots:

`Pi_x = sum_j B_j(x) Theta_j`  (B-spline basis, `N + d` matrices).

With `N = 1` the polynomial DMM is recovered; with `d = 0`, the chain is
homogeneous on each segment. Splines capture local peaks of the transition
probabilities that a single polynomial smooths out.

Three models are available: **SpM** (degree `d`, derivatives of order
`0, ..., d-1` continuous) and two parametrizations of the cubic splines with a
continuous first derivative, **SpH** (power basis on each segment) and **Spl**
(Hermite basis).

| `method` | model | criterion | algorithm |
|---|---|---|---|
| `"bspline"` | SpM | (penalized) least squares | closed form in the B-spline basis |
| `"global"` | SpM | least squares | Lagrange multipliers |
| `"sequential"` | SpH | least squares | "allers et retours" |
| `"hermite"` | Spl | least squares | "allers et retours" |
| `"em"` | SpM | maximum likelihood, stochastic coefficients | EM algorithm |
| `"softmax"` | SpM | penalized maximum likelihood, logistic link | Newton-Raphson |

The estimators are implemented in C++ (Rcpp / RcppArmadillo).

## Installation

```r
if (!require("devtools")) install.packages("devtools")
devtools::install_git(url = "https://plmlab.math.cnrs.fr/lmrs/statistique/sdrimmR", dependencies = TRUE, build_vignettes = TRUE)
```

## Example

```r
library(sdrimmR)
data(lambda)
E <- c("a", "c", "g", "t")
x <- lambda[1:20001]

# cubic spline DMM with 4 segments, least squares in the B-spline basis
b <- fitsdmm(x, order = 1, states = E, N = 4, degree = 3, method = "bspline")
b
getTransitionMatrix(b, 10000)

# model selection on the number of segments (AIC / BIC)
sel <- selectsdmm(x, 1, E, N = 1:6, method = "bspline")
sel$table

# penalized maximum likelihood (P-splines with a logistic link)
s <- fitsdmm(x, 1, E, N = 20, method = "softmax", lambda = 100)
plot(s, sequences = x, window = 1000)
```

Other functions:

* models given by their coefficients or by any function `Pi(x)`: `sdmm()`, `fdmm()`,
  then `simulate()`;
* comparison of models: `pidistance()`;
* log-likelihood and information criteria: `loglik()`, `aic()`, `bic()`;
* laws along the sequence: `getStationaryLaw()`, `stateProbabilities()`;
* local and sliding window frequencies: `localFrequencies()`, `slidingFrequencies()`;
* B-spline basis: `splineBasis()`;
* interface with the C++ software [DRIMM](https://github.com/nicolasv-dev/drimmC) and its web
  interface [WebDRIMM](https://github.com/nicolasv-dev/webdrimm): `readDrimm()` (model files of
  DRIMM 2.8 and WebDRIMM 2.0, and of the internal versions 2.5 to 2.7), `writeFasta()`.

The package follows the conventions of `drimmR` and `gdrimmR` (`fitsdmm` ~ `fitdmm`,
`getTransitionMatrix`, `getStationaryLaw`, `loglik`, `aic`, `bic`, `simulate`, ...).

## Reference

Vergne, N. (2008). Drifting Markov models with polynomial drift and applications to DNA
sequences. *Statistical Applications in Genetics and Molecular Biology*, 7(1).
<https://doi.org/10.2202/1544-6115.1326>
