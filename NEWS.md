# sdrimmR 0.4.0

* `sdrimmR` and `drimmR` can be attached together, in any order: `transition_matrix()` and
  `stationary_law()`, which exist in both packages, accept the models of both.
* `state_probabilities()` is a generic function.
* Arguments of `fit_sdmm()` in snake_case, as in `drimmR`: `init_estim`, `fit_method`,
  `pen_order`, and `model_length` instead of `model.size`. The former names are still accepted
  (also in `cv_sdmm()` and `select_sdmm()`), and the components of the fitted models are
  unchanged.
* `boot_sdmm()` repeats all the settings of the fit: a common size `model_length` larger than the
  sequences, the initial law `init_estim`, the options `control` and `subset` were lost (error,
  or bands of another model). It refuses the models given by `sdmm()`.
* Contexts never observed: same rule for all the methods. Their transition probabilities are
  uniform, they are not counted in the number of parameters, and one warning names them
  (component `unseen`). With the least squares methods, their rows were null, so that the laws
  along the sequence did not sum to one, and they were counted by some methods only. With
  `fit_method = "mean"`, a context is averaged over the sequences that contain it.
* Warnings when the log-likelihood is `-Inf` (observed transition with an estimated probability 0,
  a negative estimate being set to 0) and when `"em"` or `"softmax"` stops at `control$maxit`
  (component `converged`). `cv_sdmm()` gives the number of held-out transitions with predicted
  probability 0, and its help the value `1e-300` that replaces it in the logarithmic score.
* Help of `"softmax"`: the penalty applies to the logarithms of the ratios to the last state, so
  that the penalized fit and its AIC depend on the choice of the reference state.
* `simulate()` and `boot_sdmm()`: `seed` no longer changes the state of the random generator after
  the call; `simulate()` and `logLik()` refuse unknown arguments.
* `pi_distance()` compares two models of different lengths at the same relative positions; it
  compared the same positions `t`, i.e., different fractions of the drift.
* `select_sdmm()` returns an object of class `"selectsdmm"` (still a list with `table` and `best`),
  with a `print()` method. `summary()` works for the models given by `sdmm()`. New help page of
  `coef()`; `print()` tells that a polynomial DMM is computed in the Legendre basis; `sdmm()`
  accepts the array returned by `coef()`.
* Argument checks: `knots`, `pen_order`, `subset`, `control`, `init_estim`, `order` (too many
  contexts), `positions`, `contexts`; `fdmm()` and `sdmm()` check their matrices and `init`.
* The help no longer says that time and memory do not depend on, or are linear in, the number of
  segments: the least squares are linear in the length of the sequences only.

# sdrimmR 0.3.1

* Polynomial DMMs (`N = 1`, no penalty) fitted by least squares (`method = "bspline"`, the
  default) are computed in the orthonormal shifted Legendre basis (new basis type
  `"legendre"`, also available in `spline_basis()`): the estimator is unchanged, but its
  linear system is well conditioned for any degree. In the power basis (`method = "global"`)
  and in the Bernstein basis, it becomes ill conditioned beyond a degree of about 10, and the
  rows of the estimated transition matrices no longer sum exactly to one.
* `method = "global"` warns when its linear system is ill conditioned.
* The number of parameters `npar` of an unpenalized least squares fit is a whole number.

# sdrimmR 0.3.0

* Consistent snake_case function names, as in `drimmR` (>= 1.2.1): `fit_sdmm()`,
  `select_sdmm()`, `cv_sdmm()`, `boot_sdmm()`, `transition_matrix()`, `stationary_law()`,
  `state_probabilities()`, `local_frequencies()`, `sliding_frequencies()`, `spline_basis()`,
  `pi_distance()`. The former names (`fitsdmm()`, `getTransitionMatrix()`, ...) are kept as
  aliases.
* The methods `AIC.sdmm()` and `BIC.sdmm()` are removed: `logLik()` returns an object of class
  `"logLik"`, so the functions `AIC()` and `BIC()` of `stats` apply directly, `AIC(m)`,
  `AIC(m1, m2)`; for other sequences, `AIC(logLik(m, sequences = x))` replaces
  `AIC(m, sequences = x)`. The log-likelihood of any sequences can still be computed for any
  model, fitted or given by its parameters (`sdmm()`, `fdmm()`).
* `readDrimm()`, `writeFasta()` and the example file of `inst/extdata` are removed.
* Help pages: titles in title case, descriptions completed, proofreading.
* Stricter argument checks with clear messages (`simulate()`, `fit_sdmm()`, `select_sdmm()`,
  `cv_sdmm()`, `spline_basis()`, `local_frequencies()`, `sliding_frequencies()`, `sdmm()`,
  `fdmm()`); `transition_matrix()` and `stationary_law()` have a default method with an
  explicit error.

# sdrimmR 0.2.0

* New arguments `fit.method` and `model.size` of `fitsdmm()`, as in `drimmR::fitdmm()`:
  the transition into `X_t` of the sequence `h` has the position
  `t / n_h`, with `n_h` given by `positions` (`"absolute"`: length of the longest sequence
  minus one; `"relative"`: length of the sequence minus one) or by `model.size` (one size
  common to all the sequences, possibly larger than the longest one, or one size per
  sequence: beginnings of chains of known sizes). The sequences are combined by
  `fit.method = "sum"` (default, criteria summed) or `"mean"` (mean of the
  spline coefficients of the fits of the sequences). The default of
  `positions` is now `NULL` (`"absolute"` for `"sum"`, `"relative"` for `"mean"`): unchanged
  results with the default `"sum"`. New components `model.sizes` and `fit.method`;
  `positions` can be `"given"`; `logLik()`, `cvsdmm()` and `bootsdmm()` use the sizes `n_h`.

* `fitsdmm(positions = "relative")`: positions normalized by the length of each sequence, to
  describe a common drift (beginning, middle, end) of sequences of different lengths; the
  log-likelihood (`logLik()`), the simulation (any length) and the bootstrap follow.
* `method = "bspline"`: the B-splines are evaluated locally in C++ (Cox-de Boor recursion, only
  the `degree + 1` non-zero ones at each position) for the estimation and for the transition
  matrices, instead of building the `n x p` design matrix, whose size made a few hundred segments
  impractical on a bacterial genome (the `p x p` Gram matrices are still stored in full).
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
  at the position of the last letter of the initial `k`-word, as in `drimmR` (it was `Pi_{k/n}`).
* `fitsdmm()$loglik`, `logLik()`, `AIC()`, `BIC()`, `selectsdmm()`: the log-likelihood contains the
  log probability of the first `k`-word of each sequence under the initial law, as in `drimmR`
  (it was conditional on the first `k` letters). BIC uses the number of states `n + 1` of
  the sequences (`nobs`), as in `drimmR` (it used the number of transitions).
* Log-likelihood and information criteria through the generic functions of `stats`, as in
  `smmR`: `logLik(m)` (training sequences) or `logLik(m, sequences)` (any sequences; one value
  per sequence in the attribute `by.sequence`), `AIC()`, `BIC()`, `nobs()`; `AIC(m1, m2)` gives the
  usual table. The functions `loglik()`, `aic()` and `bic()` are removed: they had the same names
  as those of `drimmR`, which masked each other.
* `simulate()`: argument `sequence_size` (number of simulated states, `m + 1` for `X_0, ..., X_m`),
  as in `drimmR`; it replaces `model_size`.
* Examples for all exported functions; more tests.
* `inst/CITATION`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`; repository on GitHub.

# sdrimmR 0.1.0

* `fitsdmm()`: the default of `update` (methods `"hermite"` and `"sequential"`) is now
  `"two-sided"` (convergent back-and-forth sweeps); `"one-sided"` (thesis version) is kept for comparison.

* `plot()` draws one panel per state: marginal probabilities `P(X_t = v)` with sliding window
  frequencies (`type = "states"`, default) or transition probabilities with local
  transition frequencies (`type = "transitions"`); other models can be overlaid (`compare`).
* `slidingFrequencies()`.
* Fixed `localFrequencies()` (wrong frequencies for some contexts).

* First version: drifting Markov models with polynomial splines.
* C++/RcppArmadillo implementation of the three spline least squares estimators of the thesis
  (global, Hermite and sequential back-and-forth sweeps).
* New estimators: B-spline (penalized) least squares, constrained maximum likelihood (EM),
  penalized softmax maximum likelihood.
* Model selection (`selectsdmm()`), simulation, distances, local frequencies.
