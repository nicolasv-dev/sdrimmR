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
homogeneous on each segment.

These models were introduced in the thesis of Vergne (2008), for any order and any
finite alphabet. With stochastic coefficient matrices `Theta_j`, the
transition matrix at each position is a mixture of a few stochastic matrices with
local B-spline weights: it is stochastic by construction, it stays stochastic
when knots are inserted, and it follows local features (peaks, changes of
composition) that a single polynomial of low degree smooths out. The method `"em"`
imposes this constraint. The least squares estimators (the default) do not: they
have a closed form and give rows of sum one, but some estimated probabilities may be
negative, and are then set to 0 (the proportion is printed). Their computing time is
linear in the length of the sequences, and a few hundred segments can be fitted on a
bacterial genome in seconds; beyond a thousand segments, time and memory grow at least as
the square of their number.

Three models are available: **SpM** (degree `d`, derivatives of order
`0, ..., d-1` continuous) and two parametrizations of the cubic splines with a
continuous first derivative, **SpH** (power basis on each segment) and **Spl**
(Hermite basis).

| `method` | model | criterion | algorithm |
|---|---|---|---|
| `"bspline"` | SpM | (penalized) least squares | closed form in the B-spline basis |
| `"global"` | SpM | least squares | Lagrange multipliers |
| `"sequential"` | SpH | least squares | back-and-forth sweeps |
| `"hermite"` | Spl | least squares | back-and-forth sweeps |
| `"em"` | SpM | maximum likelihood, stochastic coefficients | EM algorithm |
| `"softmax"` | SpM | penalized maximum likelihood, logistic link | Newton-Raphson |

The estimators are implemented in C++ (Rcpp / RcppArmadillo).

## Installation

```r
if (!require("remotes")) install.packages("remotes")
remotes::install_github("nicolasv-dev/sdrimmR", dependencies = TRUE, build_vignettes = TRUE)
```

## Example

```r
library(sdrimmR)
data(lambda)
E <- c("a", "c", "g", "t")
x <- lambda[1:20001]

# cubic spline DMM with 4 segments, least squares in the B-spline basis
b <- fit_sdmm(x, order = 1, states = E, N = 4, degree = 3, method = "bspline")
b
transition_matrix(b, 10000)

# model selection on the number of segments (AIC / BIC)
sel <- select_sdmm(x, 1, E, N = 1:6, method = "bspline")
sel

# penalized maximum likelihood (P-splines with a logistic link)
s <- fit_sdmm(x, 1, E, N = 20, method = "softmax", lambda = 100)
plot(s, sequences = x, window = 1000)

# parametric bootstrap confidence bands (N and lambda fixed)
bs <- boot_sdmm(b, B = 50, seed = 1)
plot(bs)

# several sequences of different lengths on a common relative scale
r <- fit_sdmm(list(lambda[1:8001], lambda[20001:24001]), 1, E, N = 2, positions = "relative")
```

A longer script that exercises all the functions is in `examples/tour.R`.

Other functions:

* parametric bootstrap confidence bands: `boot_sdmm()`;
* models given by their coefficients or by any function `Pi(x)`: `sdmm()`, `fdmm()`,
  then `simulate()`;
* comparison of models: `pi_distance()`;
* log-likelihood and information criteria, for the training sequences or for any other
  sequences, for fitted models and for models given by their parameters: `logLik(m)`,
  `logLik(m, sequences)` (method of `stats::logLik`), then the `stats` functions `AIC()` and
  `BIC()`: `AIC(m)`, `AIC(m1, m2)`, `BIC(logLik(m, sequences))`;
* laws along the sequence: `stationary_law()`, `state_probabilities()`;
* local and sliding window frequencies: `local_frequencies()`, `sliding_frequencies()`;
* B-spline basis: `spline_basis()`.

The function names follow the conventions of `drimmR` (`fit_sdmm()` ~ `fit_dmm()`,
`transition_matrix()`, `stationary_law()`, `simulate()`, ...). The names of sdrimmR 0.2.0
(`fitsdmm()`, `getTransitionMatrix()`, ...) are kept as aliases.

## Getting help and contributing

Questions, bug reports and suggestions are welcome as issues on
<https://github.com/nicolasv-dev/sdrimmR/issues>; see [CONTRIBUTING.md](https://github.com/nicolasv-dev/sdrimmR/blob/master/CONTRIBUTING.md) and the
[code of conduct](https://github.com/nicolasv-dev/sdrimmR/blob/master/CODE_OF_CONDUCT.md).

## Citation

`citation("sdrimmR")` gives the references of the package and of the methods.

## Reference

Vergne, N. (2008). Drifting Markov models with polynomial drift and applications to DNA
sequences. *Statistical Applications in Genetics and Molecular Biology*, 7(1).
<https://doi.org/10.2202/1544-6115.1326>

Vergne, N. (2008). *Chaînes de Markov régulées et approximation de Poisson pour l'analyse de
séquences biologiques*. PhD thesis, Université d'Évry Val d'Essonne.
