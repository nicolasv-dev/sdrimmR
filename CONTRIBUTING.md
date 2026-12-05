# Contributing to sdrimmR

Thank you for your interest in sdrimmR.

## Reporting a problem or asking for help

Please open an issue on https://github.com/nicolasv-dev/sdrimmR/issues with:

* a short description of the problem or of the question;
* a minimal reproducible example (a few lines of R code, using `data(lambda)` or a small
  simulated sequence if possible);
* the output of `sessionInfo()`.

## Proposing a change

1. Fork the repository and create a branch.
2. Make your changes. New functions need roxygen2 documentation with an example, and tests in
   `tests/testthat/`.
3. Run `roxygen2::roxygenise()` and `R CMD check` (no ERROR, WARNING or NOTE should be added).
4. Open a pull request describing the change.

The C++ code is in `src/sdrimmR.cpp` (Rcpp / RcppArmadillo); after changing the exported C++
functions, run `Rcpp::compileAttributes()`.

## Code of conduct

Please note that this project is released with a [Contributor Code of Conduct](CODE_OF_CONDUCT.md).
By participating in this project you agree to abide by its terms.
