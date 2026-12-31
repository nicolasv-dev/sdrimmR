// sdrimmR: estimation of drifting Markov models by polynomial splines
//
// C++ implementation (RcppArmadillo) of the spline estimators of the thesis of
// N. Vergne (2008: models SpM, Spl and SpH) and of the other estimators (B-spline least squares,
// constrained maximum likelihood by EM, penalized softmax maximum likelihood).
//
// Conventions (all functions):
//   ctx : context index of each transition, 0 .. nctx-1 (nctx = |E|^k)
//   y   : current state of each transition, 0 .. s-1
//   x   : normalized position t/n of each transition, in [0, 1]
//   alpha : knots 0 = alpha_0 < alpha_1 < ... < alpha_N = 1
//
// Copyright (C) 2008-2026 Nicolas Vergne. GPL-3.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

// Segment of x: largest i (0..N-1) with alpha_i <= x
static inline int segment_of(double x, const arma::vec& alpha) {
  int N = alpha.n_elem - 1;
  int i = 0;
  while (i < N - 1 && x >= alpha[i + 1]) i++;
  return i;
}

static double fact(int n) {
  double f = 1.0;
  for (int i = 2; i <= n; i++) f *= i;
  return f;
}

// Solve A X = B; pseudo-inverse if A is singular. Returns rcond in rc.
static arma::mat robust_solve(const arma::mat& A, const arma::mat& B, double& rc) {
  arma::mat X;
  bool ok = false;
  if (A.n_rows > 300) {
    // large (banded) systems of splines with many knots: the dense reciprocal condition number
    // costs O(p^3); solve() detects the band structure. rc is not computed (NA).
    rc = NA_REAL;
    ok = arma::solve(X, A, B, arma::solve_opts::no_approx);
    if (!ok) X = arma::pinv(A) * B;
    return X;
  }
  rc = arma::rcond(A);
  if (std::isfinite(rc) && rc > 1e-15) {
    ok = arma::solve(X, A, B, arma::solve_opts::no_approx);
  }
  if (!ok) {
    X = arma::pinv(A) * B;
  }
  return X;
}

// ---------------------------------------------------------------------------
// Least squares on a basis: sufficient statistics and solution
//
// All the least squares estimators are computed for the indicators minus 1/s (deviation from
// the uniform law), the constant 1/s being added to the solution. Nothing changes when the
// system of a context is regular. When it is singular (context never observed, or observed at
// too few positions), the minimum norm solution is then the smallest deviation from the uniform
// law: the rows sum to one everywhere, and a context never observed has uniform rows.
// ---------------------------------------------------------------------------

// Compact representation of a design matrix whose rows have their non-zero entries in a
// band (B-splines of degree d: at most d+1 consecutive non-zero values per row).
struct Banded {
  int n, p, w;
  std::vector<int> first;
  std::vector<double> val;   // n x w, row-major
};

static Banded make_banded(const arma::mat& D) {
  Banded B;
  B.n = D.n_rows; B.p = D.n_cols;
  B.first.assign(B.n, 0);
  std::vector<int> last(B.n, -1);
  for (int j = 0; j < B.p; j++) {
    const double* col = D.colptr(j);
    for (int i = 0; i < B.n; i++) if (col[i] != 0.0) {
      if (last[i] < 0) B.first[i] = j;
      last[i] = j;
    }
  }
  B.w = 1;
  for (int i = 0; i < B.n; i++) if (last[i] >= 0) B.w = std::max(B.w, last[i] - B.first[i] + 1);
  B.val.assign((size_t)B.n * B.w, 0.0);
  for (int i = 0; i < B.n; i++) {
    int f = B.first[i];
    for (int k = 0; k < B.w && f + k < B.p; k++) B.val[(size_t)i * B.w + k] = D(i, f + k);
  }
  return B;
}

//' Sufficient statistics of the least squares criterion (internal)
//' @noRd
// [[Rcpp::export]]
List cpp_ls_stats(IntegerVector ctx, IntegerVector y, const arma::mat& D,
                  int nctx, int s) {
  int p = D.n_cols;
  Banded B = make_banded(D);
  arma::cube G(p, p, nctx, arma::fill::zeros);
  arma::cube R(p, s, nctx, arma::fill::zeros);
  arma::vec cnt(nctx, arma::fill::zeros);
  for (int i = 0; i < B.n; i++) {
    int u = ctx[i], f = B.first[i];
    const double* d = &B.val[(size_t)i * B.w];
    arma::mat& Gu = G.slice(u);
    for (int a = 0; a < B.w && f + a < p; a++) {
      if (d[a] == 0.0) continue;
      R(f + a, y[i], u) += d[a];
      for (int c = 0; c < B.w && f + c < p; c++) Gu(f + a, f + c) += d[a] * d[c];
    }
    cnt[u] += 1.0;
  }
  return List::create(_["G"] = G, _["R"] = R, _["count"] = cnt);
}

//' Penalized least squares solution (G_u + lambda P) theta_u = R_u (internal)
//' one: coefficients of the constant function 1 in the basis (P * one = 0)
//' @noRd
// [[Rcpp::export]]
List cpp_ls_solve(const arma::cube& G, const arma::cube& R, const arma::mat& P,
                  double lambda, const arma::vec& one) {
  int p = G.n_rows, nctx = G.n_slices, s = R.n_cols;
  arma::cube theta(p, s, nctx, arma::fill::zeros);
  arma::vec rc(nctx), edf(nctx);
  for (int u = 0; u < nctx; u++) {
    arma::mat A = G.slice(u) + lambda * P;
    double r;
    arma::mat Rc = R.slice(u);
    Rc.each_col() -= G.slice(u) * one / s;
    theta.slice(u) = robust_solve(A, Rc, r);
    theta.slice(u).each_col() += one / s;
    rc[u] = r;
    // effective number of parameters of one column: tr((G + lambda P)^-1 G)
    double r2;
    arma::mat H = robust_solve(A, G.slice(u), r2);
    edf[u] = arma::trace(H);
  }
  return List::create(_["theta"] = theta, _["rcond"] = rc, _["edf"] = edf);
}

// ---------------------------------------------------------------------------
// Method "global" (thesis section 1.3.2, model SpM)
// Pi_t^i = sum_j (t/n)^j M_j^i on segment i, continuity of the derivatives of
// order 0, ..., d-1 at the knots, Lagrange multipliers: one linear system of
// size N(d+1) + d(N-1) for each context u.
// ---------------------------------------------------------------------------

//' Global estimation of a spline DMM in the power basis (internal)
//' @noRd
// [[Rcpp::export]]
List cpp_global_power(IntegerVector ctx, IntegerVector y, NumericVector x,
                      const arma::vec& alpha, int d, int nctx, int s) {
  int N = alpha.n_elem - 1;
  int nb = N * (d + 1);
  int nc = d * (N - 1);
  int dim = nb + nc;
  int size = 2 * d + 1;
  int nobs = x.size();
  // sums of powers per context and segment
  arma::cube sumM(size, N, nctx, arma::fill::zeros);
  arma::field<arma::cube> sumB(nctx);
  for (int u = 0; u < nctx; u++) sumB(u) = arma::cube(d + 1, N, s, arma::fill::zeros);
  for (int o = 0; o < nobs; o++) {
    int i = segment_of(x[o], alpha);
    int u = ctx[o];
    double pt = 1.0;
    for (int j = 0; j < size; j++) {
      sumM(j, i, u) += pt;
      if (j <= d) sumB(u)(j, i, y[o]) += pt;
      pt *= x[o];
    }
  }
  arma::cube coef(nb, s, nctx, arma::fill::zeros);
  arma::vec rc(nctx);
  for (int u = 0; u < nctx; u++) {
    arma::mat K(dim, dim, arma::fill::zeros);
    arma::mat B(dim, s, arma::fill::zeros);
    for (int i = 0; i < N; i++)
      for (int j = 0; j <= d; j++) {
        for (int k = 0; k <= d; k++) K(i * (d + 1) + k, i * (d + 1) + j) = sumM(k + j, i, u);
        for (int v = 0; v < s; v++) B(i * (d + 1) + j, v) = sumB(u)(j, i, v) - sumM(j, i, u) / s;
      }
    for (int i = 0; i < N - 1; i++) {
      double a = alpha[i + 1];
      for (int j = 0; j < d; j++) {
        int row = nb + i * d + j;
        for (int k = j; k <= d; k++) {
          double c = fact(k) / fact(k - j) * std::pow(a, k - j);
          K(row, i * (d + 1) + k) = c;
          K(i * (d + 1) + k, row) = c;
          K(row, (i + 1) * (d + 1) + k) = -c;
          K((i + 1) * (d + 1) + k, row) = -c;
        }
      }
    }
    double r;
    arma::mat X = robust_solve(K, B, r);
    rc[u] = r;
    coef.slice(u) = X.rows(0, nb - 1);
    for (int i = 0; i < N; i++) coef.slice(u).row(i * (d + 1)) += 1.0 / s;
  }
  return List::create(_["coef"] = coef, _["rcond"] = rc);
}

// ---------------------------------------------------------------------------
// Method "hermite" (thesis section 1.3.3 "fonctions de base", class Splines)
// C1 cubic spline written with the Hermite basis: on segment i,
//   Pi(x) = A_i a(k) + h S_i b(k) + A_{i+1} c(k) - h S_{i+1} d(k),
//   k = (x - alpha_i)/h, h = alpha_{i+1} - alpha_i,
//   a = 2k^3-3k^2+1, b = k^3-2k^2+k, c = -2k^3+3k^2, d = -k^3+k^2,
// A_i = Pi(alpha_i), S_i = Pi'(alpha_i). Estimation by back-and-forth sweeps:
// initialization on the first segment, then (A_i, S_i) re-estimated knot after
// knot.  update = 0 ("one-sided", original version): each knot is estimated from the data
// of one adjacent segment only.  update = 1 ("two-sided"): block Gauss-Seidel,
// each knot is estimated from the data of its two adjacent segments, which
// converges to the global least squares estimator.
// ---------------------------------------------------------------------------

static inline void hermite_row(double x, double a0, double a1, double* phi) {
  double h = a1 - a0;
  double k = (x - a0) / h;
  double k2 = k * k, k3 = k2 * k;
  phi[0] = 2 * k3 - 3 * k2 + 1;
  phi[1] = h * (k3 - 2 * k2 + k);
  phi[2] = -2 * k3 + 3 * k2;
  phi[3] = h * (k3 - k2);
}

//' Hermite design matrix (internal)
//' @noRd
// [[Rcpp::export]]
arma::mat cpp_hermite_design(NumericVector x, const arma::vec& alpha) {
  int N = alpha.n_elem - 1;
  int n = x.size();
  arma::mat D(n, 2 * (N + 1), arma::fill::zeros);
  double phi[4];
  for (int o = 0; o < n; o++) {
    int i = segment_of(x[o], alpha);
    hermite_row(x[o], alpha[i], alpha[i + 1], phi);
    for (int j = 0; j < 4; j++) D(o, 2 * i + j) = phi[j];
  }
  return D;
}

// Least squares criterion sum_t (Pi_t(u, .) - e_{y_t})^2 from the statistics
static double ls_crit(const arma::mat& G, const arma::mat& R, const arma::mat& th,
                      double cnt) {
  // sum_v th_v' G th_v - 2 th_v' R_v + cnt, cnt = sum_t sum_v (response)^2
  return arma::accu(th % (G * th)) - 2.0 * arma::accu(th % R) + cnt;
}

//' Hermite spline estimation by back-and-forth sweeps (internal)
//' @noRd
// [[Rcpp::export]]
List cpp_hermite(IntegerVector ctx, IntegerVector y, NumericVector x,
                 const arma::vec& alpha, int nctx, int s, int nar, int update,
                 const arma::mat& start) {
  int N = alpha.n_elem - 1;
  int p = 2 * (N + 1);
  int nobs = x.size();
  // statistics per context and segment
  arma::field<arma::mat> Gs(nctx, N), Rs(nctx, N);
  for (int u = 0; u < nctx; u++)
    for (int i = 0; i < N; i++) {
      Gs(u, i) = arma::mat(4, 4, arma::fill::zeros);
      Rs(u, i) = arma::mat(4, s, arma::fill::zeros);
    }
  arma::vec cnt(nctx, arma::fill::zeros);
  double phi[4];
  for (int o = 0; o < nobs; o++) {
    int i = segment_of(x[o], alpha);
    int u = ctx[o];
    hermite_row(x[o], alpha[i], alpha[i + 1], phi);
    arma::vec f(phi, 4);
    Gs(u, i) += f * f.t();
    Rs(u, i).col(y[o]) += f;
    cnt[u] += 1.0;
  }
  // indicators minus 1/s: the constant 1 has the values A_i = 1 and the derivatives S_i = 0
  for (int u = 0; u < nctx; u++)
    for (int i = 0; i < N; i++) Rs(u, i).each_col() -= (Gs(u, i).col(0) + Gs(u, i).col(2)) / s;
  cnt *= 1.0 - 1.0 / s;
  arma::cube theta(p, s, nctx, arma::fill::zeros);
  arma::mat crit(nctx, 2 * nar + 1, arma::fill::zeros);
  arma::uvec I01 = {0, 1}, I23 = {2, 3};
  for (int u = 0; u < nctx; u++) {
    arma::mat th(p, s, arma::fill::zeros);
    // starting values (used by the two-sided update only)
    for (int j = 0; j <= N; j++) {
      th.row(2 * j) = start.row(u) - 1.0 / s;
    }
    // full Gram matrix (for the criterion)
    arma::mat Gf(p, p, arma::fill::zeros), Rf(p, s, arma::fill::zeros);
    for (int i = 0; i < N; i++) {
      Gf.submat(2 * i, 2 * i, 2 * i + 3, 2 * i + 3) += Gs(u, i);
      Rf.rows(2 * i, 2 * i + 3) += Rs(u, i);
    }
    double r;
    // initialization: knots 0 and 1 from the first segment
    th.rows(0, 3) = robust_solve(Gs(u, 0), Rs(u, 0), r);
    if (update == 1) {
      // one one-sided forward sweep to initialize all the knots
      for (int i = 0; i < N; i++) {
        arma::mat A = Gs(u, i).submat(I23, I23);
        arma::mat b = Rs(u, i).rows(2, 3) - Gs(u, i).submat(I23, I01) * th.rows(2 * i, 2 * i + 1);
        th.rows(2 * i + 2, 2 * i + 3) = robust_solve(A, b, r);
      }
    }
    crit(u, 0) = ls_crit(Gf, Rf, th, cnt[u]);
    for (int ar = 0; ar < nar; ar++) {
      if (update == 1) {
        // two-sided: knot m re-estimated with segments m-1 and m (block Gauss-Seidel),
        // forward sweep m = 0..N then backward sweep m = N..0
        for (int sw = 0; sw < 2; sw++) {
          for (int mm = 0; mm <= N; mm++) {
            int m = (sw == 0) ? mm : N - mm;
            arma::mat A(2, 2, arma::fill::zeros), b(2, s, arma::fill::zeros);
            if (m <= N - 1) {
              A += Gs(u, m).submat(I01, I01);
              b += Rs(u, m).rows(0, 1) - Gs(u, m).submat(I01, I23) * th.rows(2 * m + 2, 2 * m + 3);
            }
            if (m >= 1) {
              A += Gs(u, m - 1).submat(I23, I23);
              b += Rs(u, m - 1).rows(2, 3) - Gs(u, m - 1).submat(I23, I01) * th.rows(2 * m - 2, 2 * m - 1);
            }
            th.rows(2 * m, 2 * m + 1) = robust_solve(A, b, r);
          }
          crit(u, 2 * ar + 1 + sw) = ls_crit(Gf, Rf, th, cnt[u]);
        }
        continue;
      }
      // forward sweep: knots 1, ..., N (one-sided: data of segment i only)
      for (int i = 0; i < N; i++) {
        arma::mat A = Gs(u, i).submat(I23, I23);
        arma::mat b = Rs(u, i).rows(2, 3) - Gs(u, i).submat(I23, I01) * th.rows(2 * i, 2 * i + 1);
        th.rows(2 * i + 2, 2 * i + 3) = robust_solve(A, b, r);
      }
      crit(u, 2 * ar + 1) = ls_crit(Gf, Rf, th, cnt[u]);
      // backward sweep: knots N-1, ..., 0
      for (int i = N - 1; i >= 0; i--) {
        arma::mat A = Gs(u, i).submat(I01, I01);
        arma::mat b = Rs(u, i).rows(0, 1) - Gs(u, i).submat(I01, I23) * th.rows(2 * i + 2, 2 * i + 3);
        th.rows(2 * i, 2 * i + 1) = robust_solve(A, b, r);
      }
      crit(u, 2 * ar + 2) = ls_crit(Gf, Rf, th, cnt[u]);
    }
    for (int j = 0; j <= N; j++) th.row(2 * j) += 1.0 / s;
    theta.slice(u) = th;
  }
  return List::create(_["coef"] = theta, _["criterion"] = crit);
}

// ---------------------------------------------------------------------------
// Method "sequential" (thesis section 1.3.3 "sans fonctions de base",
// model SpH): cubic polynomials in the power basis on each
// segment, estimated segment after segment with the value and the derivative
// imposed at the knot shared with the previous (forward sweep) or next (backward sweep)
// segment.
// ---------------------------------------------------------------------------

static inline arma::rowvec cval(double a) {
  return arma::rowvec({1.0, a, a * a, a * a * a});
}
static inline arma::rowvec cder(double a) {
  return arma::rowvec({0.0, 1.0, 2 * a, 3 * a * a});
}

// min th' G th - 2 th' R  s.t.  cval(a) th = V, cder(a) th = S   (KKT 6x6)
static arma::mat ls_pinned(const arma::mat& G, const arma::mat& R, double a,
                           const arma::rowvec& V, const arma::rowvec& S, double& rc) {
  int s = R.n_cols;
  arma::mat K(6, 6, arma::fill::zeros), B(6, s, arma::fill::zeros);
  K.submat(0, 0, 3, 3) = G;
  K.submat(4, 0, 4, 3) = cval(a);
  K.submat(5, 0, 5, 3) = cder(a);
  K.submat(0, 4, 3, 4) = cval(a).t();
  K.submat(0, 5, 3, 5) = cder(a).t();
  B.rows(0, 3) = R;
  B.row(4) = V;
  B.row(5) = S;
  arma::mat X = robust_solve(K, B, rc);
  return X.rows(0, 3);
}

//' Sequential (forward/backward) cubic spline estimation (internal)
//' @noRd
// [[Rcpp::export]]
List cpp_sequential(IntegerVector ctx, IntegerVector y, NumericVector x,
                    const arma::vec& alpha, int nctx, int s, int nar, int update) {
  int N = alpha.n_elem - 1;
  int nobs = x.size();
  arma::field<arma::mat> Gs(nctx, N), Rs(nctx, N);
  for (int u = 0; u < nctx; u++)
    for (int i = 0; i < N; i++) {
      Gs(u, i) = arma::mat(4, 4, arma::fill::zeros);
      Rs(u, i) = arma::mat(4, s, arma::fill::zeros);
    }
  for (int o = 0; o < nobs; o++) {
    int i = segment_of(x[o], alpha);
    int u = ctx[o];
    arma::vec f = cval(x[o]).t();
    Gs(u, i) += f * f.t();
    Rs(u, i).col(y[o]) += f;
  }
  // indicators minus 1/s (see the beginning of the least squares section)
  for (int u = 0; u < nctx; u++)
    for (int i = 0; i < N; i++) Rs(u, i).each_col() -= Gs(u, i).col(0) / s;
  arma::cube coef(4 * N, s, nctx, arma::fill::zeros);
  arma::vec rcmin(nctx);
  for (int u = 0; u < nctx; u++) {
    double rc = 1.0, r;
    std::vector<arma::mat> fw(N), bw(N);
    if (N == 1) {
      fw[0] = robust_solve(Gs(u, 0), Rs(u, 0), r);
      coef.slice(u) = fw[0];
      coef.slice(u).row(0) += 1.0 / s;
      rcmin[u] = r;
      continue;
    }
    // initialization: segments 0 and 1, continuity of value and derivative
    {
      arma::mat K(10, 10, arma::fill::zeros), B(10, s, arma::fill::zeros);
      double a = alpha[1];
      K.submat(0, 0, 3, 3) = Gs(u, 0);
      K.submat(4, 4, 7, 7) = Gs(u, 1);
      arma::mat C(2, 8, arma::fill::zeros);
      C.submat(0, 0, 0, 3) = cval(a);
      C.submat(0, 4, 0, 7) = -cval(a);
      C.submat(1, 0, 1, 3) = cder(a);
      C.submat(1, 4, 1, 7) = -cder(a);
      K.submat(8, 0, 9, 7) = C;
      K.submat(0, 8, 7, 9) = C.t();
      B.rows(0, 3) = Rs(u, 0);
      B.rows(4, 7) = Rs(u, 1);
      arma::mat X = robust_solve(K, B, r);
      rc = std::min(rc, r);
      bw[0] = X.rows(0, 3);   // first segment (used by the first forward sweep)
      fw[1] = X.rows(4, 7);
    }
    if (update == 1) {
      // one one-sided forward sweep, then two-sided back-and-forth sweeps: the two
      // segments adjacent to knot m are re-estimated jointly, C1 at knot m, with the value and
      // derivative imposed at knots m-1 and m+1 by the (fixed) neighbouring segments.
      std::vector<arma::mat> S(N);
      S[0] = bw[0];
      for (int m = 0; m < N - 1; m++) {
        double a = alpha[m + 1];
        S[m + 1] = ls_pinned(Gs(u, m + 1), Rs(u, m + 1), a, cval(a) * S[m], cder(a) * S[m], r);
      }
      for (int ar = 0; ar < nar; ar++) {
        for (int sw = 0; sw < 2; sw++) {
          for (int mm = 0; mm <= N; mm++) {
            int m = (sw == 0) ? mm : N - mm;
            int L = m - 1, R = m;
            bool hasL = L >= 0, hasR = R <= N - 1;
            int nseg = hasL + hasR, first = hasL ? L : R, nunk = 4 * nseg;
            bool cL = hasL && L >= 1, cR = hasR && R <= N - 2, cM = hasL && hasR;
            int dim = nunk + 2 * (cL + cR + cM);
            arma::mat K(dim, dim, arma::fill::zeros), B(dim, s, arma::fill::zeros);
            for (int q = 0; q < nseg; q++) {
              K.submat(4 * q, 4 * q, 4 * q + 3, 4 * q + 3) = Gs(u, first + q);
              B.rows(4 * q, 4 * q + 3) = Rs(u, first + q);
            }
            int row = nunk;
            if (cL) {
              double a = alpha[m - 1];
              K.submat(row, 0, row, 3) = cval(a); K.submat(row + 1, 0, row + 1, 3) = cder(a);
              B.row(row) = cval(a) * S[L - 1]; B.row(row + 1) = cder(a) * S[L - 1];
              row += 2;
            }
            if (cR) {
              double a = alpha[m + 1];
              int off = 4 * (nseg - 1);
              K.submat(row, off, row, off + 3) = cval(a); K.submat(row + 1, off, row + 1, off + 3) = cder(a);
              B.row(row) = cval(a) * S[R + 1]; B.row(row + 1) = cder(a) * S[R + 1];
              row += 2;
            }
            if (cM) {
              double a = alpha[m];
              K.submat(row, 0, row, 3) = cval(a); K.submat(row, 4, row, 7) = -cval(a);
              K.submat(row + 1, 0, row + 1, 3) = cder(a); K.submat(row + 1, 4, row + 1, 7) = -cder(a);
              row += 2;
            }
            K.submat(nunk, 0, dim - 1, nunk - 1) = K.submat(nunk, 0, dim - 1, nunk - 1);
            K.submat(0, nunk, nunk - 1, dim - 1) = K.submat(nunk, 0, dim - 1, nunk - 1).t();
            arma::mat X = robust_solve(K, B, r);
            rc = std::min(rc, r);
            for (int q = 0; q < nseg; q++) S[first + q] = X.rows(4 * q, 4 * q + 3);
          }
        }
      }
      for (int m = 0; m < N; m++) bw[m] = S[m];
    } else
    for (int ar = 0; ar < std::max(nar, 1); ar++) {
      // forward sweep: segment m+1 given segment m at alpha_{m+1}
      for (int m = 0; m < N - 1; m++) {
        const arma::mat& prev = (m == 0) ? bw[0] : fw[m];
        double a = alpha[m + 1];
        fw[m + 1] = ls_pinned(Gs(u, m + 1), Rs(u, m + 1), a, cval(a) * prev, cder(a) * prev, r);
        rc = std::min(rc, r);
      }
      // backward sweep: segment m-1 given segment m at alpha_m
      bw[N - 1] = fw[N - 1];
      for (int m = N - 1; m >= 1; m--) {
        double a = alpha[m];
        bw[m - 1] = ls_pinned(Gs(u, m - 1), Rs(u, m - 1), a, cval(a) * bw[m], cder(a) * bw[m], r);
        rc = std::min(rc, r);
      }
    }
    for (int m = 0; m < N; m++) {
      coef.slice(u).rows(4 * m, 4 * m + 3) = bw[m];
      coef.slice(u).row(4 * m) += 1.0 / s;
    }
    rcmin[u] = rc;
  }
  return List::create(_["coef"] = coef, _["rcond"] = rcmin);
}

// ---------------------------------------------------------------------------
// Constrained maximum likelihood by the EM algorithm.
// Pi_t(u, v) = sum_j B_j(x_t) Theta_j(u, v) with B_j >= 0, sum_j B_j = 1 and
// stochastic Theta_j(u, .): Pi_t is a mixture with known weights B_j(x_t) of
// the stochastic "support" matrices Theta_j.
// ---------------------------------------------------------------------------

//' EM algorithm for the constrained maximum likelihood estimator (internal)
//' @noRd
// [[Rcpp::export]]
List cpp_em(IntegerVector ctx, IntegerVector y, const arma::mat& D,
            arma::cube theta, int maxit, double tol) {
  int nobs = D.n_rows, p = D.n_cols;
  int s = theta.n_cols, nctx = theta.n_slices;
  Banded B = make_banded(D);
  int w = B.w;
  std::vector<std::vector<int> > obs(nctx);
  for (int o = 0; o < nobs; o++) obs[ctx[o]].push_back(o);
  arma::vec ll(nctx, arma::fill::zeros);
  arma::ivec iters(nctx, arma::fill::zeros), conv(nctx, arma::fill::ones);
  for (int u = 0; u < nctx; u++) {
    if (obs[u].empty()) continue;
    conv[u] = 0;
    arma::mat th = theta.slice(u);
    double old = -INFINITY;
    int it;
    for (it = 0; it < maxit; it++) {
      arma::mat Nn(p, s, arma::fill::zeros);
      double l = 0.0;
      for (int o : obs[u]) {
        int v = y[o], f = B.first[o];
        const double* d = &B.val[(size_t)o * w];
        double pi = 0.0;
        for (int k = 0; k < w && f + k < p; k++) pi += d[k] * th(f + k, v);
        if (pi <= 0) continue;
        l += std::log(pi);
        for (int k = 0; k < w && f + k < p; k++) if (d[k] > 0) Nn(f + k, v) += d[k] * th(f + k, v) / pi;
      }
      for (int j = 0; j < p; j++) {
        double tot = arma::accu(Nn.row(j));
        if (tot > 0) th.row(j) = Nn.row(j) / tot;
      }
      if (std::fabs(l - old) < tol * (1.0 + std::fabs(l))) { old = l; conv[u] = 1; break; }
      old = l;
    }
    theta.slice(u) = th;
    ll[u] = old;
    iters[u] = it;
  }
  return List::create(_["theta"] = theta, _["loglik"] = ll, _["iter"] = iters, _["conv"] = conv);
}

// ---------------------------------------------------------------------------
// Penalized maximum likelihood with the softmax link (Newton-Raphson):
// Pi_t(u, .) = softmax(B(x_t) beta_u), last column of beta_u set to 0,
// criterion  l(beta_u) - lambda/2 sum_v beta_v' P beta_v.
// ---------------------------------------------------------------------------

static inline void eta_row(const Banded& B, int o, const arma::mat& beta, arma::rowvec& eta) {
  int s = beta.n_cols, f = B.first[o];
  const double* d = &B.val[(size_t)o * B.w];
  eta.zeros();
  for (int k = 0; k < B.w && f + k < B.p; k++) {
    if (d[k] == 0.0) continue;
    for (int v = 0; v < s; v++) eta[v] += d[k] * beta(f + k, v);
  }
}

static double softmax_pll(const std::vector<int>& ob, IntegerVector& y, const Banded& B,
                          const arma::mat& beta, const arma::mat& P, double lambda) {
  int s = beta.n_cols;
  double l = 0.0;
  arma::rowvec eta(s);
  for (int o : ob) {
    eta_row(B, o, beta, eta);
    double m = eta.max();
    double lse = m + std::log(arma::accu(arma::exp(eta - m)));
    l += eta[y[o]] - lse;
  }
  l -= 0.5 * lambda * arma::accu(beta % (P * beta));
  return l;
}

//' Penalized softmax maximum likelihood by Newton-Raphson (internal)
//' @noRd
// [[Rcpp::export]]
List cpp_softmax(IntegerVector ctx, IntegerVector y, const arma::mat& D,
                 arma::cube beta, const arma::mat& P, double lambda,
                 int maxit, double tol) {
  int nobs = D.n_rows, p = D.n_cols;
  int s = beta.n_cols, nctx = beta.n_slices;
  int q = p * (s - 1);
  Banded B = make_banded(D);
  int w = B.w;
  std::vector<std::vector<int> > obs(nctx);
  for (int o = 0; o < nobs; o++) obs[ctx[o]].push_back(o);
  arma::vec ll(nctx, arma::fill::zeros), edf(nctx, arma::fill::zeros);
  arma::ivec iters(nctx, arma::fill::zeros), conv(nctx, arma::fill::zeros);
  arma::mat Pbig = arma::kron(arma::eye(s - 1, s - 1), P);
  for (int u = 0; u < nctx; u++) {
    arma::mat b = beta.slice(u);
    b.col(s - 1).zeros();
    double ridge = 1e-8;
    double cur = softmax_pll(obs[u], y, B, b, P, lambda);
    int it;
    arma::mat H(q, q);
    arma::rowvec eta(s);
    for (it = 0; it < maxit; it++) {
      arma::vec g(q, arma::fill::zeros);
      H.zeros();
      for (int o : obs[u]) {
        eta_row(B, o, b, eta);
        double m = eta.max();
        arma::rowvec pr = arma::exp(eta - m);
        pr /= arma::accu(pr);
        int f = B.first[o];
        const double* d = &B.val[(size_t)o * w];
        int wk = std::min(w, p - f);
        for (int v = 0; v < s - 1; v++) {
          double r = (y[o] == v ? 1.0 : 0.0) - pr[v];
          for (int a = 0; a < wk; a++) g[v * p + f + a] += r * d[a];
          for (int vv = 0; vv < s - 1; vv++) {
            double c = (v == vv ? pr[v] : 0.0) - pr[v] * pr[vv];
            for (int a = 0; a < wk; a++) {
              if (d[a] == 0.0) continue;
              for (int bb = 0; bb < wk; bb++) H(v * p + f + a, vv * p + f + bb) += c * d[a] * d[bb];
            }
          }
        }
      }
      arma::vec bv = arma::vectorise(b.cols(0, s - 2));
      g -= lambda * Pbig * bv;
      arma::mat Ht = H + lambda * Pbig + ridge * arma::eye(q, q);
      double rc;
      arma::vec step = robust_solve(Ht, g, rc);
      double t = 1.0, nw = -INFINITY;
      arma::mat nb;
      for (int ls = 0; ls < 30; ls++) {
        arma::vec bn = bv + t * step;
        nb = b;
        nb.cols(0, s - 2) = arma::reshape(bn, p, s - 1);
        nw = softmax_pll(obs[u], y, B, nb, P, lambda);
        if (nw >= cur - 1e-12) break;
        t /= 2;
      }
      double diff = nw - cur;
      b = nb;
      cur = nw;
      if (std::fabs(diff) < tol * (1.0 + std::fabs(cur))) { it++; conv[u] = 1; break; }
    }
    {
      double rc;
      arma::mat Ht = H + lambda * Pbig + ridge * arma::eye(q, q);
      edf[u] = arma::trace(robust_solve(Ht, H, rc));
    }
    beta.slice(u) = b;
    ll[u] = softmax_pll(obs[u], y, B, b, P, 0.0);
    iters[u] = it;
  }
  return List::create(_["beta"] = beta, _["loglik"] = ll, _["edf"] = edf, _["iter"] = iters,
                      _["conv"] = conv);
}

// ---------------------------------------------------------------------------
// Simulation of a sequence given the array of transition matrices
// A[t, u, v] (dimensions L x nctx x s), t = 0..L-1.
// ---------------------------------------------------------------------------

//' Simulation of a non-homogeneous Markov chain (internal)
//' @noRd
// [[Rcpp::export]]
IntegerVector cpp_simulate(NumericVector A, int L, int nctx, int s, int k,
                           IntegerVector start) {
  IntegerVector z(L);
  for (int i = 0; i < k && i < L; i++) z[i] = start[i];
  for (int t = k; t < L; t++) {
    int u = 0;
    for (int m = 0; m < k; m++) u = u * s + z[t - k + m];
    double tot = 0.0;
    for (int v = 0; v < s; v++) {
      double a = A[t + L * (u + nctx * v)];
      if (a > 0) tot += a;
    }
    double r = R::unif_rand() * tot, c = 0.0;
    int v;
    for (v = 0; v < s - 1; v++) {
      double a = A[t + L * (u + nctx * v)];
      if (a > 0) c += a;
      if (r < c) break;
    }
    z[t] = v;
  }
  return z;
}

// Marginal laws P(X_t = v), t = 0..L-1, of a drifting Markov chain of order k:
// A = transition matrices [L x nctx x s] (column-major), mu = law of the first k-word
// (contexts indexed with the last letter varying fastest).
// [[Rcpp::export]]
NumericMatrix cpp_marginals(NumericVector A, NumericVector mu, int L, int nctx, int s, int k) {
  NumericMatrix marg(L, s);
  int sk1 = 1;
  for (int m = 0; m < k - 1; m++) sk1 *= s;          // s^(k-1)
  // first k positions: letters of the first k-word
  for (int t = 0; t < k && t < L; t++) {
    int p = 1;
    for (int m = 0; m < k - 1 - t; m++) p *= s;
    for (int w = 0; w < nctx; w++) marg(t, (w / p) % s) += mu[w];
  }
  std::vector<double> v(mu.begin(), mu.end()), vn(nctx);
  for (int t = k; t < L; t++) {
    std::fill(vn.begin(), vn.end(), 0.0);
    for (int u = 0; u < nctx; u++) {
      if (v[u] == 0.0) continue;
      int base = (u % sk1) * s;
      for (int y = 0; y < s; y++) {
        double j = v[u] * A[t + L * (u + nctx * y)];
        marg(t, y) += j;
        vn[base + y] += j;
      }
    }
    v.swap(vn);
  }
  return marg;
}

// ---------------------------------------------------------------------------
// B-splines evaluated locally (Cox-de Boor), without building the n x p design matrix: at each x,
// only the ord = d + 1 B-splines of the knot interval of x are non-zero. Used for many knots on
// long sequences (memory independent of the number of segments).
// ---------------------------------------------------------------------------

// non-zero B-splines of order ord at x for the full knot vector kn (with multiplicities, as
// splines::splineDesign); returns the index (0-based) of the first one, values in out[0..ord-1]
static int bsp_local(double x, const arma::vec& kn, int ord, double* out) {
  int nk = kn.n_elem, p = nk - ord;
  // knot interval [kn[mu], kn[mu+1]) with ord - 1 <= mu <= p - 1 (right end closed)
  int lo = ord - 1, hi = p;            // search mu in [lo, hi)
  if (x >= kn[p]) { // last interval, closed on the right
    int mu = p - 1;
    while (mu > lo && kn[mu] == kn[mu + 1]) mu--;
    lo = mu; hi = mu + 1;
  }
  while (hi - lo > 1) { int mid = (lo + hi) / 2; if (kn[mid] <= x) lo = mid; else hi = mid; }
  int mu = lo;
  std::vector<double> left(ord), right(ord);
  out[0] = 1.0;
  for (int j = 1; j < ord; j++) {
    left[j] = x - kn[mu + 1 - j];
    right[j] = kn[mu + j] - x;
    double saved = 0.0;
    for (int r = 0; r < j; r++) {
      double den = right[r + 1] + left[j - r];
      double temp = den > 0 ? out[r] / den : 0.0;
      out[r] = saved + right[r + 1] * temp;
      saved = left[j - r] * temp;
    }
    out[j] = saved;
  }
  return mu - ord + 1;
}

//' Least squares statistics G_u, R_u with locally evaluated B-splines (internal)
//' @noRd
// [[Rcpp::export]]
List cpp_ls_stats_local(IntegerVector ctx, IntegerVector y, NumericVector x, const arma::vec& kn,
                        int ord, int nctx, int s) {
  int p = kn.n_elem - ord;
  arma::cube G(p, p, nctx, arma::fill::zeros);
  arma::cube R(p, s, nctx, arma::fill::zeros);
  arma::vec cnt(nctx, arma::fill::zeros);
  std::vector<double> b(ord);
  for (int i = 0; i < x.size(); i++) {
    int u = ctx[i], f = bsp_local(x[i], kn, ord, b.data());
    arma::mat& Gu = G.slice(u);
    for (int a = 0; a < ord; a++) {
      R(f + a, y[i], u) += b[a];
      for (int c = 0; c < ord; c++) Gu(f + a, f + c) += b[a] * b[c];
    }
    cnt[u] += 1.0;
  }
  return List::create(_["G"] = G, _["R"] = R, _["count"] = cnt);
}

//' Rows of the transition matrices at x for contexts ctx (1-based), local B-splines (internal)
//' @noRd
// [[Rcpp::export]]
NumericMatrix cpp_rows_local(NumericVector x, IntegerVector ctx, const arma::vec& kn, int ord,
                             const arma::cube& coef, bool softmax) {
  int n = x.size(), s = coef.n_cols;
  NumericMatrix out(n, s);
  std::vector<double> b(ord), e(s);
  for (int i = 0; i < n; i++) {
    int f = bsp_local(x[i], kn, ord, b.data()), u = ctx[i] - 1;
    for (int v = 0; v < s; v++) {
      double acc = 0.0;
      for (int a = 0; a < ord; a++) acc += b[a] * coef(f + a, v, u);
      e[v] = acc;
    }
    if (softmax) {
      double m = *std::max_element(e.begin(), e.end()), tot = 0.0;
      for (int v = 0; v < s; v++) { e[v] = std::exp(e[v] - m); tot += e[v]; }
      for (int v = 0; v < s; v++) e[v] /= tot;
    }
    for (int v = 0; v < s; v++) out(i, v) = e[v];
  }
  return out;
}

// Orthonormal shifted Legendre polynomials on [0, 1]: Q_j(x) = sqrt(2j + 1) P_j(2x - 1),
// evaluated by the three-term recurrence of P_j (stable for any degree).
static inline void legendre_local(double x, int degree, double* out) {
  double z = 2.0 * x - 1.0, p0 = 1.0, p1 = z;
  out[0] = 1.0;
  if (degree >= 1) out[1] = std::sqrt(3.0) * z;
  for (int j = 1; j < degree; j++) {
    double p2 = ((2.0 * j + 1.0) * z * p1 - j * p0) / (j + 1.0);
    out[j + 1] = std::sqrt(2.0 * j + 3.0) * p2;
    p0 = p1; p1 = p2;
  }
}

//' Least squares statistics G_u, R_u in the orthonormal Legendre basis (internal)
//' @noRd
// [[Rcpp::export]]
List cpp_ls_stats_legendre(IntegerVector ctx, IntegerVector y, NumericVector x, int degree,
                           int nctx, int s) {
  int p = degree + 1;
  arma::cube G(p, p, nctx, arma::fill::zeros);
  arma::cube R(p, s, nctx, arma::fill::zeros);
  arma::vec cnt(nctx, arma::fill::zeros);
  std::vector<double> b(p);
  for (int i = 0; i < x.size(); i++) {
    int u = ctx[i];
    legendre_local(x[i], degree, b.data());
    arma::mat& Gu = G.slice(u);
    for (int a = 0; a < p; a++) {
      R(a, y[i], u) += b[a];
      for (int c = 0; c <= a; c++) Gu(a, c) += b[a] * b[c];
    }
    cnt[u] += 1.0;
  }
  for (int u = 0; u < nctx; u++) G.slice(u) = arma::symmatl(G.slice(u));
  return List::create(_["G"] = G, _["R"] = R, _["count"] = cnt);
}

//' Rows of the transition matrices at x for contexts ctx (1-based), Legendre basis (internal)
//' @noRd
// [[Rcpp::export]]
NumericMatrix cpp_rows_legendre(NumericVector x, IntegerVector ctx, int degree,
                                const arma::cube& coef, bool softmax) {
  int n = x.size(), s = coef.n_cols, p = degree + 1;
  NumericMatrix out(n, s);
  std::vector<double> b(p), e(s);
  for (int i = 0; i < n; i++) {
    int u = ctx[i] - 1;
    legendre_local(x[i], degree, b.data());
    for (int v = 0; v < s; v++) {
      double acc = 0.0;
      for (int a = 0; a < p; a++) acc += b[a] * coef(a, v, u);
      e[v] = acc;
    }
    if (softmax) {
      double m = *std::max_element(e.begin(), e.end()), tot = 0.0;
      for (int v = 0; v < s; v++) { e[v] = std::exp(e[v] - m); tot += e[v]; }
      for (int v = 0; v < s; v++) e[v] /= tot;
    }
    for (int v = 0; v < s; v++) out(i, v) = e[v];
  }
  return out;
}
