# sdrimmR 0.2.0

* New arguments `fit.method` and `model.size` of `fitsdmm()`, as in `drimmR::fitdmm()` and
  `gdrimmR::fitgdmm()`: the transition into `X_t` of the sequence `h` has the position
  `t / n_h`, with `n_h` given by `positions` (`"absolute"`: length of the longest sequence
  minus one; `"relative"`: length of the sequence minus one) or by `model.size` (one size
  common to all the sequences, possibly larger than the longest one, or one size per
  sequence: beginnings of chains of known sizes). The sequences are combined by
  `fit.method = "sum"` (default, criteria summed, DRIMM option `-ss`) or `"mean"` (mean of the
  spline coefficients of the fits of the sequences, DRIMM option `-sm`). The default of
  `positions` is now `NULL` (`"absolute"` for `"sum"`, `"relative"` for `"mean"`): unchanged
  results with the default `"sum"`. New components `model.sizes` and `fit.method`;
  `positions` can be `"given"`; `logLik()`, `cvsdmm()` and `bootsdmm()` use the sizes `n_h`.

* `fitsdmm(positions = "relative")`: positions normalized by the length of each sequence, to
  describe a common drift (beginning, middle, end) of sequences of different lengths; the
  log-likelihood (`logLik()`), the simulation (any length) and the bootstrap follow.
* `method = "bspline"`: the B-splines are evaluated locally in C++ (Cox-de Boor recursion, only
  the `degree + 1` non-zero ones at each position) for the estimation and for the transition
  matrices, instead of building the `n x p` design matrix: thousands of segments can be used on
  a bacterial genome (memory independent of `N`; banded linear systems).
* Least squares criteria: every fit stores its residual sum of squares (`rss`) and its generalized
  cross-validation criterion (`gcv`); `selectsdmm(criterion = "GCV")` selects the least squares
  estimators with the criterion they minimize; `cvsdmm()` also returns the root mean squared
  error of prediction (`rmse`, in units of probability).
* New `cvsdmm()`: blocked cross-validation (interleaved blocks of positions), out-of-sample
  logarithmic and quadratic (Brier) scores, to compare models of any kind without counting
  parameters; `fitsdmm(subset = )` fits the model on a subset of the transitions.
* New `bootsdmm()`: parametric bootstrap pointwise confidence bands for `P(X_t = v)` or for the
  transition probabilities, with `print()` and `plot()` methods.
* `init.estim = "stationary"` (default): stationary law of `Pi_{(k-1)/n}`, the transition matrix
  at the position of the last letter of the initial `k`-word, as in `drimmR` and DRIMM (it was
  `Pi_{k/n}`).
* `fitsdmm()$loglik`, `logLik()`, `AIC()`, `BIC()`, `selectsdmm()`: the log-likelihood contains the
  log probability of the first `k`-word of each sequence under the initial law, as in `drimmR` and
  DRIMM (it was conditional on the first `k` letters). BIC uses the number of states `n + 1` of
  the sequences (`nobs`), as in `drimmR` (it used the number of transitions).
* Log-likelihood and information criteria through the generic functions of `stats`, as in
  `smmR`: `logLik(m)` (training sequences) or `logLik(m, sequences)` (any sequences; one value
  per sequence in the attribute `by.sequence`), `AIC()`, `BIC()`, `nobs()`; `AIC(m1, m2)` gives the
  usual table. The functions `loglik()`, `aic()` and `bic()` are removed: they had the same names
  as those of `drimmR` and `gdrimmR`, which masked each other.
* `simulate()`: argument `sequence_size` (number of simulated states, `m + 1` for `X_0, ..., X_m`),
  as in `drimmR`; it replaces `model_size`.
* Example DRIMM 2.8 model file in `inst/extdata`; examples for all exported functions; more tests.
* `inst/CITATION`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`; repository on GitHub.

# sdrimmR 0.1.0

* `fitsdmm()`: the default of `update` (methods `"hermite"` and `"sequential"`) is now
  `"two-sided"` (convergent allers et retours); `"one-sided"` (thesis version) is kept for comparison.

* `plot()` draws one panel per state: marginal probabilities `P(X_t = v)` with sliding window
  frequencies (`type = "states"`, default, as in gdrimmR) or transition probabilities with local
  transition frequencies (`type = "transitions"`); other models can be overlaid (`compare`).
* `slidingFrequencies()`; `readDrimm(version = )` reads files of DRIMM 2.5 to 2.8 and WebDRIMM 2.0.
* Fixed `localFrequencies()` (wrong frequencies for some contexts).

* First version: drifting Markov models with polynomial splines.
* C++/RcppArmadillo implementation of the three spline estimators of DRIMM (global, Hermite and
  sequential "allers et retours").
* New estimators: B-spline (penalized) least squares, constrained maximum likelihood (EM),
  penalized softmax maximum likelihood.
* Model selection (`selectsdmm()`), simulation, distances, local frequencies, reading of DRIMM
  configuration files (`readDrimm()`).
