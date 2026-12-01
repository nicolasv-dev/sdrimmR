# sdrimmR 0.1.0

* `fitsdmm()`: the default of `update` (methods `"hermite"` and `"sequential"`) is now
  `"two-sided"` (convergent allers et retours); `"one-sided"` (thesis version) is kept for comparison.

* `plot()` draws one panel per state: marginal probabilities `P(X_t = v)` with sliding window
  frequencies (`type = "states"`, default, as in gdrimmR) or transition probabilities with local
  transition frequencies (`type = "transitions"`); other models can be overlaid (`compare`).
* `slidingFrequencies()`; `readDrimm(version = )` reads files of DRIMM 2.5 to 2.8 and WebDRIMM 2.0.
* Fixed `localFrequencies()` (wrong frequencies for some contexts).

* First version: drifting Markov models with polynomial splines.
* Port to C++/RcppArmadillo of the three spline estimators of DRIMM 2.5 (global, Hermite and
  sequential "allers et retours"), with corrections.
* New estimators: B-spline (penalized) least squares, constrained maximum likelihood (EM),
  penalized softmax maximum likelihood.
* Model selection (`selectsdmm()`), simulation, distances, local frequencies, reading of DRIMM
  configuration files (`readDrimm()`).
