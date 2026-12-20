// Tests for ordered categories (header-only, C++17).
//
// Multinomial counts, X ~ Mult(n, p): discrete Kolmogorov-Smirnov (exact; certified bounds
// for a p-value near 1e-300 or below), Cramer-von Mises and Anderson-Darling (exact or
// certified bounds), Watson U^2 (exact for small cases, else certified bounds), largest |z|
// (exact).  2 x k tables, conditional on the column totals: KS (exact, as above), CvM (exact
// or certified bounds).
// Boxes: P(X_i <= b_i for all i) for the multinomial and the multivariate hypergeometric law.
//
// Method (paper, Section "Ordered categories"): the cumulative counts S_c form a Markov
// chain; given S_{c-1} = s, X_c ~ Bin(n - s, p_c / (1 - P_{c-1})) (multinomial counts) or a
// hypergeometric law (2 x k tables).  Boxes use Levin's (1981) representation and a
// truncated convolution.  The result names the method "dp" (dynamic programming), as the
// paper does.
//
// Ties: an outcome with T >= t_obs (1 - 1e-9) counts as at least as extreme.
//
// Time limits: each public function has max_seconds (0 or infinite: no limit). The exact
// lists of CvM, AD and Watson have half of the time, and binning the rest; KS and binning
// have no certified fallback, and throw TimeLimit at the time limit.
#pragma once

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "control.hpp"
#include "fft.hpp"
#include "lpmf.hpp"
#include "result.hpp"

// No implicit fused multiply-add in this header: the statistics and the grid indices are
// computed with the same rounding as dp.py (NumPy does not fuse).  The inner loops use
// std::fma explicitly.
#if defined(__clang__)
#pragma float_control(push)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#endif

namespace exactcounts {
namespace detail_ordered {

constexpr double kRtol = 1e-9;      // relative tolerance for ties
constexpr double kDrop = 1e-18;     // bound DPs: states below this mass are removed (mass -> upper bound)
constexpr double kPmfCut = 1e-40;   // transition probabilities below this are taken as 0
constexpr double kSkip = 1e-30;     // bound DPs: transitions with weight * mass below: mass -> upper bound
constexpr double kLn2Pi = 1.837877066409345483560659472811;
constexpr double k2Pi = 6.283185307179586476925286766559;

// ---------------------------------------------------------------- accurate pmfs (Loader 2000)

using detail_lpmf::bd0;       // lpmf.hpp
using detail_lpmf::stirlerr;

// ---------------------------------------------------------------- rounding of the probabilities

// gam_n(m) = m u / (1 - m u), u = 2^-53: the relative error of a sum of m products of
// numbers >= 0 (Higham 2002, eq. 3.4).
inline double gam_n(double m) { return detail_fft::gam(m); }

// Relative rounding bound of one value of a transition row of `width` values (binom_row,
// hyper_row, pois_row): Loader's form (|log value| <= 100 for the values above kPmfCut:
// about 400 u), 127 steps of the ratio recurrence (762 u), and the rounding of the
// parameter r of the row, which moves log P(x) by about |x - m r| u / (1 - r) <= 2 width u
// (r <= 1/2; |x - m r| <= width).
inline double row_rel(double width) { return detail_fft::kU * (2000.0 + 2.0 * width); }

// Memory budget of the transition rows of one step of the chain (all the sources): 400 MB.
constexpr double kMaxRowCells = 5e7;

// The time limit of a test with no certified bounds: throws TimeLimit after the deadline,
// and Interrupted after Ctrl-C (dl == nullptr: no time limit).
inline void check_time(const Deadline *dl, const char *test) {
  if (dl == nullptr) {
    check_interrupt();
    return;
  }
  if (dl->passed()) throw TimeLimit(time_limit_message(test));
}

// Compensated sum (Neumaier): the error is about u |sum|, for any number of terms.
struct CSum {
  double s = 0, c = 0;
  void add(double v) {
    const double t = s + v;
    c += std::fabs(s) >= std::fabs(v) ? (s - t) + v : (v - t) + s;
    s = t;
  }
  double val() const { return s + c; }
};

// P(Bin(n, p) = x), q = 1 - p.
inline double dbinom_raw(double x, double n, double p, double q) {
  if (p == 0) return x == 0 ? 1.0 : 0.0;
  if (q == 0) return x == n ? 1.0 : 0.0;
  if (x < 0 || x > n) return 0.0;
  if (x == 0) {
    if (n == 0) return 1.0;
    double lc = p < 0.1 ? -bd0(n, n * q) - n * p : n * std::log(q);
    return std::exp(lc);
  }
  if (x == n) {
    double lc = q < 0.1 ? -bd0(n, n * p) - n * q : n * std::log(p);
    return std::exp(lc);
  }
  double lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(x, n * p) - bd0(n - x, n * q);
  double lf = kLn2Pi + std::log(x) + std::log1p(-x / n);
  return std::exp(lc - 0.5 * lf);
}

// P(Pois(lam) = x).
inline double dpois_raw(double x, double lam) {
  if (lam == 0) return x == 0 ? 1.0 : 0.0;
  if (x < 0) return 0.0;
  if (x == 0) return std::exp(-lam);
  return std::exp(-stirlerr(x) - bd0(x, lam)) / std::sqrt(k2Pi * x);
}

// P(X = x), X hypergeometric: r marked items, b others, m draws.
inline double dhyper_raw(double x, double r, double b, double m) {
  if (m == 0) return x == 0 ? 1.0 : 0.0;
  double p = m / (r + b), q = (r + b - m) / (r + b);
  return dbinom_raw(x, r, p, q) * dbinom_raw(m - x, b, p, q) / dbinom_raw(m, r + b, p, q);
}

// ---------------------------------------------------------------- pmf rows

// Values f[j - lo] for j in [lo, hi]; outside, the value is taken as 0.
struct Row {
  int lo = 0, hi = -1;
  std::vector<double> f;
};

// Upper bound of the sum of cnt terms of a unimodal pmf that start at t and move away from
// the mode, q = the ratio of the second term to the first: the pmfs here are log-concave, so
// the next ratios are at most q (geometric rule: t / (1 - q)), and each term is at most t.
inline double geo_sum(double t, double q, double cnt) {
  if (!(cnt > 0) || !(t > 0)) return 0.0;
  const double b = t * cnt;
  return q >= 0 && q < 1 ? std::min(b, t / (1 - q)) : b;
}

// Fills a unimodal pmf on the window [wlo, whi]: start at the window point nearest to the
// mode, move outward with the ratios, stop below `cut`.  The exact pmf is used again every
// kRowExact steps, so the error of the recurrence does not grow (each ratio adds about u at
// random: about 11 u after 127 steps, less than the error of Loader's form far from the
// mode).  left_out (if not null): adds an upper bound of the mass of the window that the
// row leaves out (the values below cut).
constexpr int kRowExact = 128;

template <class Pmf, class Up, class Down>
inline void fill_row(Row &row, int wlo, int whi, int mode, double cut, Pmf pmf, Up up,
                     Down down, double *left_out = nullptr) {
  row.f.clear();
  row.lo = 0;
  row.hi = -1;
  if (wlo > whi) return;
  int a = std::min(std::max(mode, wlo), whi);
  double fa = pmf(a);
  if (!(fa >= cut)) {
    // fa is the largest value of the window, below cut
    if (left_out) {
      const double t = std::fmin(fa, cut);
      *left_out += t + (a > wlo ? geo_sum(t * down(a), down(a), a - wlo) : 0.0) +
                   (a < whi ? geo_sum(t * up(a), up(a), whi - a) : 0.0);
    }
    return;
  }
  std::vector<double> &f = row.f;
  f.push_back(fa);
  int lo = a;
  double v = fa;
  for (int j = a; j > wlo; --j) {
    double nv = ((a - (j - 1)) % kRowExact == 0) ? pmf(j - 1) : v * down(j);
    if (!(nv >= cut)) {  // the values j - 1, ..., wlo are left out
      if (left_out) *left_out += geo_sum(std::fmin(nv, cut), j - 1 > wlo ? down(j - 1) : 0.0, j - wlo);
      break;
    }
    f.push_back(nv);
    v = nv;
    lo = j - 1;
  }
  std::reverse(f.begin(), f.end());
  int hi = a;
  v = fa;
  for (int j = a; j < whi; ++j) {
    double nv = ((j + 1 - a) % kRowExact == 0) ? pmf(j + 1) : v * up(j);
    if (!(nv >= cut)) {  // the values j + 1, ..., whi are left out
      if (left_out) *left_out += geo_sum(std::fmin(nv, cut), j + 1 < whi ? up(j + 1) : 0.0, whi - j);
      break;
    }
    f.push_back(nv);
    v = nv;
    hi = j + 1;
  }
  row.lo = lo;
  row.hi = hi;
}

inline void delta_row(Row &row, int at, int wlo, int whi) {
  row.f.clear();
  row.lo = 0;
  row.hi = -1;
  if (at < wlo || at > whi) return;
  row.lo = row.hi = at;
  row.f.push_back(1.0);
}

// The laws of the transitions: the pmf, the ratios up(j) = f(j + 1) / f(j) and
// down(j) = f(j - 1) / f(j), the support [lo, hi] (one point: a delta row), the mode, and
// stay(j): the probability that one more draw adds 0 to a count j (ks_step).

// Bin(m, r).
struct BinomLaw {
  double md, r, q;
  int lo, hi, mode;
  BinomLaw(int m, double r_) : md(m), r(r_), q(1.0 - r_), lo(0), hi(m) {
    if (r <= 0) hi = 0;
    else if (q <= 0) lo = m;
    mode = std::min(std::max(static_cast<int>(std::floor((m + 1.0) * r)), lo), hi);
  }
  double pmf(int j) const { return dbinom_raw(j, md, r, q); }
  double up(int j) const { return ((md - j) * r) / ((j + 1.0) * q); }
  double down(int j) const { return (j * q) / ((md - j + 1.0) * r); }
  double stay(int) const { return q; }
};

// Hypergeometric: `left` items, `cc` marked, `dr` draws (dhyper_raw, with its
// denominator computed once).
struct HyperLaw {
  double C, O, D, N, p, q, den;
  int lo, hi, mode;
  HyperLaw(int cc, int left, int dr)
      : C(cc), O(left - cc), D(dr), N(C + O), p(D / N), q((N - D) / N),
        lo(std::max(0, dr - (left - cc))), hi(std::min(cc, dr)) {
    if (dr == 0 || left == 0) lo = hi = 0;
    den = lo == hi ? 1.0 : dbinom_raw(D, N, p, q);
    mode = std::min(std::max(static_cast<int>(std::floor((dr + 1.0) * (cc + 1.0) / (left + 2.0))), lo), hi);
  }
  double pmf(int j) const {
    if (lo == hi) return j == lo ? 1.0 : 0.0;
    return dbinom_raw(j, C, p, q) * dbinom_raw(D - j, O, p, q) / den;
  }
  double up(int j) const { return ((C - j) * (D - j)) / ((j + 1.0) * (O - D + j + 1.0)); }
  double down(int j) const { return (j * (O - D + j)) / ((C - j + 1.0) * (D - j + 1.0)); }
  double stay(int j) const { return N > D ? (O - D + j) / (N - D) : 0.0; }
};

// The law L on [wlo, whi].
template <class Law>
inline void law_row(Row &row, const Law &L, int wlo, int whi, double cut,
                    double *left_out = nullptr) {
  wlo = std::max(wlo, L.lo);
  whi = std::min(whi, L.hi);
  if (L.lo == L.hi) return delta_row(row, L.lo, wlo, whi);
  fill_row(
      row, wlo, whi, L.mode, cut, [&](int j) { return L.pmf(j); },
      [&](int j) { return L.up(j); }, [&](int j) { return L.down(j); }, left_out);
}

// Bin(m, r) on [wlo, whi].
inline void binom_row(Row &row, int m, double r, int wlo, int whi, double cut,
                      double *left_out = nullptr) {
  law_row(row, BinomLaw(m, r), wlo, whi, cut, left_out);
}

// Hypergeometric: `left` items, `cc` marked, `dr` draws, on [wlo, whi].
inline void hyper_row(Row &row, int cc, int left, int dr, int wlo, int whi, double cut,
                      double *left_out = nullptr) {
  law_row(row, HyperLaw(cc, left, dr), wlo, whi, cut, left_out);
}

// Pois(lam) on [wlo, whi].
inline void pois_row(Row &row, double lam, int wlo, int whi, double cut) {
  wlo = std::max(wlo, 0);
  if (lam <= 0) return delta_row(row, 0, wlo, whi);
  double md = std::floor(lam);
  int mode = md > INT_MAX / 2 ? INT_MAX / 2 : static_cast<int>(md);
  fill_row(
      row, wlo, whi, mode, cut, [&](int j) { return dpois_raw(j, lam); },
      [&](int j) { return lam / (j + 1.0); }, [&](int j) { return j / lam; });
}

// ---------------------------------------------------------------- tails of a unimodal pmf
// Sums of a unimodal pmf on [lo, hi] over j >= j0 (up) or j <= j0 (down), summed from j0
// outward, so a small tail has full relative precision; a tail that contains the mode is
// 1 minus the other (small) tail. The exact pmf is used again every 32 steps.  The sum
// stops at the first term t <= 1e-18 of the sum; rest (if not null): adds an upper bound of
// the terms after it (geo_sum), so the error of the result is at most this bound, with
// either sign (1 minus a tail is too large by the rest of that tail).
template <class Pmf, class Up, class Down>
inline double tail_down(int j0, int lo, int hi, int mode, Pmf pmf, Up up, Down down,
                        double *rest = nullptr);

template <class Pmf, class Up, class Down>
inline double tail_up(int j0, int lo, int hi, int mode, Pmf pmf, Up up, Down down,
                      double *rest = nullptr) {
  if (j0 > hi) return 0.0;
  if (j0 <= lo) return 1.0;
  if (j0 <= mode) return std::max(0.0, 1.0 - tail_down(j0 - 1, lo, hi, mode, pmf, up, down, rest));
  double t = pmf(j0), sum = t, c = 0.0;
  for (int j = j0; j < hi; ++j) {
    t = ((j + 1 - j0) % 32 == 0) ? pmf(j + 1) : t * up(j);
    double y = t - c, z = sum + y;
    c = (z - sum) - y;
    sum = z;
    if (!(t > sum * 1e-18)) {  // the terms j + 2, ..., hi are left out
      if (rest && j + 1 < hi) {
        const double q = up(j + 1);
        *rest += geo_sum(t * q, q, hi - j - 1);
      }
      break;
    }
  }
  return sum;
}

template <class Pmf, class Up, class Down>
inline double tail_down(int j0, int lo, int hi, int mode, Pmf pmf, Up up, Down down,
                        double *rest) {
  if (j0 < lo) return 0.0;
  if (j0 >= hi) return 1.0;
  if (j0 >= mode) return std::max(0.0, 1.0 - tail_up(j0 + 1, lo, hi, mode, pmf, up, down, rest));
  double t = pmf(j0), sum = t, c = 0.0;
  for (int j = j0; j > lo; --j) {
    t = ((j0 - (j - 1)) % 32 == 0) ? pmf(j - 1) : t * down(j);
    double y = t - c, z = sum + y;
    c = (z - sum) - y;
    sum = z;
    if (!(t > sum * 1e-18)) {  // the terms j - 2, ..., lo are left out
      if (rest && j - 1 > lo) {
        const double q = down(j - 1);
        *rest += geo_sum(t * q, q, j - 1 - lo);
      }
      break;
    }
  }
  return sum;
}

// P(X < a) and P(X > b), X of the law L.  rest: see tail_up.
template <class Law>
inline double law_below(const Law &L, int a, double *rest = nullptr) {
  if (L.lo == L.hi) return L.lo < a ? 1.0 : 0.0;
  return tail_down(
      a - 1, L.lo, L.hi, L.mode, [&](int j) { return L.pmf(j); },
      [&](int j) { return L.up(j); }, [&](int j) { return L.down(j); }, rest);
}
template <class Law>
inline double law_above(const Law &L, int b, double *rest = nullptr) {
  if (L.lo == L.hi) return L.lo > b ? 1.0 : 0.0;
  return tail_up(
      b + 1, L.lo, L.hi, L.mode, [&](int j) { return L.pmf(j); },
      [&](int j) { return L.up(j); }, [&](int j) { return L.down(j); }, rest);
}

// P(X < a) + P(X > b): the mass that leaves the window [a, b].
template <class Law>
inline double law_outside(const Law &L, int a, int b, double *rest = nullptr) {
  if (L.lo == L.hi) return (L.lo < a || L.lo > b) ? 1.0 : 0.0;
  if (a > b) return 1.0;
  return law_below(L, a, rest) + law_above(L, b, rest);
}

// P(Bin(m, r) < a) + P(Bin(m, r) > b).
inline double binom_outside(int m, double r, int a, int b, double *rest = nullptr) {
  return law_outside(BinomLaw(m, r), a, b, rest);
}

// P(a <= Bin(m, r) <= b), summed from the end nearest the mode, so a small
// probability has full relative precision.
inline double binom_between(int m, double r, int a, int b) {
  a = std::max(a, 0);
  b = std::min(b, m);
  if (a > b) return 0.0;
  const double q = 1.0 - r, md = m;
  if (r <= 0) return a == 0 ? 1.0 : 0.0;
  if (q <= 0) return b == m ? 1.0 : 0.0;
  int mode = std::min(std::max(static_cast<int>(std::floor((m + 1.0) * r)), 0), m);
  if (a <= mode && mode <= b) return std::max(0.0, 1.0 - binom_outside(m, r, a, b));
  auto pmf = [&](int j) { return dbinom_raw(j, md, r, q); };
  double t, sum, c = 0.0;
  if (b < mode) {  // from b down to a
    t = sum = pmf(b);
    for (int j = b; j > a; --j) {
      t = ((b - (j - 1)) % 32 == 0) ? pmf(j - 1) : t * ((j * q) / ((md - j + 1.0) * r));
      double y = t - c, z = sum + y;
      c = (z - sum) - y;
      sum = z;
      if (!(t > sum * 1e-18)) break;
    }
  } else {  // from a up to b
    t = sum = pmf(a);
    for (int j = a; j < b; ++j) {
      t = ((j + 1 - a) % 32 == 0) ? pmf(j + 1) : t * (((md - j) * r) / ((j + 1.0) * q));
      double y = t - c, z = sum + y;
      c = (z - sum) - y;
      sum = z;
      if (!(t > sum * 1e-18)) break;
    }
  }
  return sum;
}

// The same for the hypergeometric law of hyper_row.
inline double hyper_outside(int cc, int left, int dr, int a, int b, double *rest = nullptr) {
  return law_outside(HyperLaw(cc, left, dr), a, b, rest);
}

// ---------------------------------------------------------------- small helpers

inline double dot(const double *a, const double *b, std::size_t m) {
  double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
  std::size_t i = 0;
  for (; i + 4 <= m; i += 4) {
    s0 = std::fma(a[i], b[i], s0);
    s1 = std::fma(a[i + 1], b[i + 1], s1);
    s2 = std::fma(a[i + 2], b[i + 2], s2);
    s3 = std::fma(a[i + 3], b[i + 3], s3);
  }
  for (; i < m; ++i) s0 = std::fma(a[i], b[i], s0);
  return (s0 + s1) + (s2 + s3);
}

inline double sum_range(const double *a, std::size_t m) {
  double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
  std::size_t i = 0;
  for (; i + 4 <= m; i += 4) {
    s0 += a[i];
    s1 += a[i + 1];
    s2 += a[i + 2];
    s3 += a[i + 3];
  }
  for (; i < m; ++i) s0 += a[i];
  return (s0 + s1) + (s2 + s3);
}

// Sum in the order of numpy's pairwise summation (np.sum), so that p / sum(p) is the same
// as in dp.py.
inline double np_sum(const double *a, std::size_t n) {
  if (n < 8) {
    double r = 0.0;
    for (std::size_t i = 0; i < n; ++i) r += a[i];
    return r;
  }
  if (n <= 128) {
    double r[8];
    for (int j = 0; j < 8; ++j) r[j] = a[j];
    std::size_t i = 8;
    for (; i < n - (n % 8); i += 8)
      for (int j = 0; j < 8; ++j) r[j] += a[i + j];
    double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; ++i) res += a[i];
    return res;
  }
  std::size_t n2 = n / 2;
  n2 -= n2 % 8;
  return np_sum(a, n2) + np_sum(a + n2, n - n2);
}

// p / np.sum(p)
inline std::vector<double> renorm(const std::vector<double> &p) {
  const double s = np_sum(p.data(), p.size());
  std::vector<double> q(p);
  for (double &v : q) v /= s;
  return q;
}

inline std::vector<double> normalized(const std::vector<double> &p, std::size_t k,
                                      const char *fn) {
  if (p.size() != k) throw std::invalid_argument(std::string(fn) + ": x and p differ in length");
  double s = 0;
  for (double v : p) {
    if (!std::isfinite(v) || v < 0)
      throw std::invalid_argument(std::string(fn) + ": p must be finite and >= 0");
    s += v;
  }
  if (!(s > 0)) throw std::invalid_argument(std::string(fn) + ": p must have a positive sum");
  return renorm(p);
}

inline int total(const std::vector<int> &x, const char *fn, std::size_t kmin = 2) {
  if (x.size() < kmin)
    throw std::invalid_argument(std::string(fn) + ": need at least " + std::to_string(kmin) +
                                " categories");
  long long n = 0;
  for (int v : x) {
    if (v < 0) throw std::invalid_argument(std::string(fn) + ": counts must be >= 0");
    n += v;
  }
  if (n < 1) throw std::invalid_argument(std::string(fn) + ": the total count must be >= 1");
  if (n > INT_MAX / 4) throw std::invalid_argument(std::string(fn) + ": total count too large");
  return static_cast<int>(n);
}

inline std::vector<double> cumsum(const std::vector<double> &p) {
  std::vector<double> P(p.size());
  double s = 0;
  for (std::size_t i = 0; i < p.size(); ++i) P[i] = (s += p[i]);
  return P;
}

// r_c = p_c / (1 - P_{c-1}), as in dp.py (rem decreases by p_c).
inline std::vector<double> chain_ratios(const std::vector<double> &p) {
  std::vector<double> r(p.size());
  double rem = 1.0;
  for (std::size_t c = 0; c < p.size(); ++c) {
    r[c] = std::min(1.0, p[c] / rem);
    rem -= p[c];
  }
  return r;
}

// ---------------------------------------------------------------- statistics

inline double ks_stat(const std::vector<int> &x, const std::vector<double> &p) {
  const std::size_t k = x.size();
  double n = 0;
  for (int v : x) n += v;
  std::vector<double> P = cumsum(p);
  double S = 0, D = 0;
  for (std::size_t c = 0; c + 1 < k; ++c) {
    S += x[c];
    D = std::max(D, std::fabs(S - n * P[c]));
  }
  return D / n;
}

inline double ks2_stat(const std::vector<int> &x, const std::vector<int> &y) {
  double n1 = 0, n2 = 0;
  for (int v : x) n1 += v;
  for (int v : y) n2 += v;
  double S1 = 0, S2 = 0, D = 0;
  for (std::size_t c = 0; c < x.size(); ++c) {
    S1 += x[c];
    S2 += y[c];
    D = std::max(D, std::fabs(S1 / n1 - S2 / n2));
  }
  return D;
}

// sum_c a_c Z_c^2 / n, Z_c = S_c - n P_c, c = 0..k-1.
inline double quad_stat(const std::vector<int> &x, const std::vector<double> &p,
                        const std::vector<double> &a) {
  double n = 0;
  for (int v : x) n += v;
  std::vector<double> P = cumsum(p);
  double S = 0, W = 0;
  for (std::size_t c = 0; c < x.size(); ++c) {
    S += x[c];
    double Z = S - n * P[c];
    W += Z * Z * a[c];
  }
  return W / n;
}

// Weights of Choulakian, Lockhart and Stephens (1994).
inline std::vector<double> cls_weights(const std::vector<double> &p0, const std::string &stat,
                                       const std::string &w) {
  const std::vector<double> p = renorm(p0);  // as dp.cls_weights
  const std::size_t k = p.size();
  std::vector<double> t(k);
  for (std::size_t i = 0; i < k; ++i) t[i] = w == "t" ? (p[i] + p[(i + 1) % k]) / 2 : p[i];
  if (stat == "cvm") return t;
  std::vector<double> P = cumsum(p), a(k, 0.0);
  for (std::size_t c = 0; c + 1 < k; ++c) {
    double d = P[c] * (1 - P[c]);
    if (!(d > 0))
      throw std::invalid_argument("cvm_test: Anderson-Darling needs 0 < P_c < 1 for c < k-1");
    a[c] = t[c] / d;
  }
  return a;
}

inline double watson_stat(const std::vector<int> &x, const std::vector<double> &p) {
  const std::size_t k = x.size();
  double n = 0;
  for (int v : x) n += v;
  std::vector<double> P = cumsum(p);
  double S = 0, A = 0, B = 0;
  for (std::size_t c = 0; c < k; ++c) {
    S += x[c];
    double t = (p[c] + p[(c + 1) % k]) / 2;
    double Z = S - n * P[c];
    A += t * Z;
    B += t * Z * Z;
  }
  return (B - A * A) / n;
}

// Brown (1994) U_d^2 for grouped circular data (Humphreys and Ruxton 2017, eq. 4
// and 5): with D_j = O_j - n p_j and Y_j = sum_{i<j} D_i + D_j / 2,
// U_d^2 = (sum p_j Y_j^2 - (sum p_j Y_j)^2) / n + (1/6) sum p_j^2 (1 - p_j / 2)
//         + sum p_j D_j^2 / (12 n).
// With S_j = sum_{i<=j} D_i (S_k = 0) and t_j = (p_j + p_{j+1}) / 2:
// sum p_j Y_j = sum t_j S_j = A and sum p_j Y_j^2 = sum t_j S_j^2 - sum p_j D_j^2 / 4,
// so U_d^2 = (B - A^2) / n + C0 with B = sum t_j S_j^2 - sum p_j D_j^2 / 6 (Watson's
// A and B, and a term of each cell) and C0 = (1/6) sum p_j^2 (1 - p_j / 2).
inline double brown_c0(const std::vector<double> &p) {
  double c = 0;
  for (double q : p) c += q * q * (1 - q / 2);
  return c / 6;
}
inline double brown_stat(const std::vector<int> &x, const std::vector<double> &p) {
  const std::size_t k = x.size();
  double n = 0;
  for (int v : x) n += v;
  double S = 0, A = 0, B = 0;  // S: sum of D before cell j
  for (std::size_t c = 0; c < k; ++c) {
    const double D = x[c] - n * p[c], Y = S + D / 2;
    A += p[c] * Y;
    B += p[c] * Y * Y + p[c] * D * D / 12;
    S += D;
  }
  return (B - A * A) / n + brown_c0(p);
}

inline double zstat(int j, double p, double n, bool cc) {
  double dev = std::fabs(j / n - p);
  double num = dev;
  if (cc && 1 / (2 * n) < dev) num = dev - 1 / (2 * n);
  return num / std::sqrt(p * (1 - p) / n);
}

// ---------------------------------------------------------------- exact KS
//
// The DP keeps, inside the band, the transitions with a probability of at least `cut`; it
// leaves out the others, and their mass could leave the band at a later step.  The mass
// that leaves the band is a sum of tails (ks_step), summed to 1e-18 of their value.  KsRun
// has bounds of these two errors.
struct KsRun {
  double exit = 0;  // sum of the masses that leave the band
  double comp = 0;  // 1 - the mass in the band at the end
  double cut = 0;   // the mass left out (upper bound): exit <= p <= exit + cut (up to `tail`),
                    // comp - cut <= p <= comp
  double tail = 0;  // bound of the error of exit from the rest of the tails (either sign)
};

constexpr double kKsMinCut = 1e-300;  // the smallest cut of a run again

// One step of the KS DP: from the masses v of the sources to the masses nv of the
// destinations in the band [lo, hi]; add(m) for the mass m that leaves the band.  law(s) is
// the law of X_s, the transition of source s (BinomLaw, HyperLaw).  X_s is X_{s+1} plus one
// more draw, which adds 0 with probability stay_{s+1}(x) when X_{s+1} = x.  So the tails
// L_s = P(s + X_s < lo) and U_s = P(s + X_s > hi) follow from one value f_{s+1}(x) of the
// pmf of the next source:
//   U_{s+1} = U_s + f_{s+1}(hi - s) stay_{s+1}(hi - s),
//   L_s = L_{s+1} + f_{s+1}(lo - s - 1) stay_{s+1}(lo - s - 1).
// The terms are >= 0 (no cancellation): U goes up from the first source and L down from the
// last, each from one tail summed directly (law_above, law_below), with compensated sums.
// f_{s+1}(x) is the end of the row of source s + 1 when the row reaches x (with one more
// ratio for hi - s), else a value of the pmf.  The error bound of the two direct tails
// applies to all the tails of the step.  el: a buffer of size v.size().
template <class LawOf, class Add>
inline void ks_step(const std::vector<double> &v, std::vector<double> &nv, int lo, int hi,
                    double cut, LawOf law, Add add, KsRun &out, Row &row, std::vector<double> &el,
                    std::int64_t &work, const Deadline *dl) {
  const int n = static_cast<int>(v.size()) - 1;
  int sa = 0, sb = n;  // the sources with a mass > 0 are in [sa, sb]
  while (sa <= sb && !(v[sa] > 0)) ++sa;
  while (sb >= sa && !(v[sb] > 0)) --sb;
  const int se = lo > hi ? sa - 1 : std::min(sb, hi);
  for (int s = std::max(sa, se + 1); s <= sb; ++s) add(v[s]);  // all the mass leaves
  if (se < sa) return;
  CSum U;
  double rest = 0, wsum = 0;
  for (int s = sa; s <= se; ++s) {
    if ((s & 255) == 0) check_time(dl, "ks_test");
    const auto L = law(s);
    const int a = lo - s, b = hi - s;  // the window of the source
    const double vs = v[s];
    double fa = -1, fb = -1;           // f_s(a) and f_s(b + 1) from the row (-1: not known)
    if (vs > 0) {
      double left_out = 0;
      law_row(row, L, a, b, cut, &left_out);
      out.cut += vs * left_out;
      for (int j = row.lo; j <= row.hi; ++j) nv[s + j] = std::fma(vs, row.f[j - row.lo], nv[s + j]);
      work += row.hi - row.lo + 1;
      if (row.lo <= row.hi) {
        if (row.lo == a) fa = row.f.front();
        if (row.hi == b) fb = b < L.hi ? row.f.back() * L.up(b) : 0.0;
      }
      wsum += vs;
    }
    if (s == sa) {
      U.add(law_above(L, b, &rest));
    } else {
      const double f = fb >= 0 ? fb : L.pmf(b + 1);
      if (f > 0) U.add(f * L.stay(b + 1));
      const double g = fa >= 0 ? fa : L.pmf(a);
      el[s] = g > 0 ? g * L.stay(a) : 0.0;
    }
    if (vs > 0) add(vs * U.val());
  }
  CSum D;
  D.add(law_below(law(se), lo - se, &rest));
  for (int s = se; s >= sa; --s) {
    if (s < se) D.add(el[s + 1]);
    if (v[s] > 0) add(v[s] * D.val());
  }
  out.tail += wsum * rest;
}

// P(D >= d), X ~ Mult(n, p) (dp.ks1_pvalue), with the transitions below `cut` left out.
inline KsRun ks1_run(double d, const std::vector<double> &p, int n, double cut,
                     std::int64_t &work, const Deadline *dl = nullptr) {
  const std::size_t k = p.size();
  std::vector<double> P = cumsum(p), r = chain_ratios(p);
  const double lim = d * n * (1 - kRtol);
  std::vector<double> v(n + 1, 0.0), nv(n + 1, 0.0), el(n + 1, 0.0);
  v[0] = 1.0;
  Row row;
  double exit_sum = 0.0, exit_c = 0.0;  // compensated sum of the mass that leaves the band
  auto add = [&](double t) { double y = t - exit_c, z = exit_sum + y; exit_c = (z - exit_sum) - y; exit_sum = z; };
  KsRun out;
  for (std::size_t c = 0; c + 1 < k; ++c) {
    long long lo = std::max<long long>(static_cast<long long>(std::floor(n * P[c] - lim)) + 1, 0);
    long long hi = std::min<long long>(static_cast<long long>(std::ceil(n * P[c] + lim)) - 1, n);
    std::fill(nv.begin(), nv.end(), 0.0);
    const double rc = r[c];
    ks_step(v, nv, static_cast<int>(std::min<long long>(lo, n + 1)), static_cast<int>(hi), cut,
            [&](int s) { return BinomLaw(n - s, rc); }, add, out, row, el, work, dl);
    std::swap(v, nv);
  }
  out.exit = exit_sum;
  out.comp = std::max(0.0, 1.0 - sum_range(v.data(), v.size()));
  return out;
}

// P(D >= d_obs | pooled counts) (dp.ks2_pvalue), with the transitions below `cut` left out.
inline KsRun ks2_run(const std::vector<int> &x, const std::vector<int> &y, double cut,
                     std::int64_t &work, const Deadline *dl = nullptr) {
  const std::size_t k = x.size();
  int n1 = 0, n2 = 0;
  for (int v : x) n1 += v;
  for (int v : y) n2 += v;
  const double d = ks2_stat(x, y) * (1 - kRtol);
  std::vector<double> v(n1 + 1, 0.0), nv(n1 + 1, 0.0), el(n1 + 1, 0.0);
  v[0] = 1.0;
  double exit_sum = 0.0, exit_c = 0.0;  // compensated sum of the mass that leaves the band
  auto add = [&](double t) { double y = t - exit_c, z = exit_sum + y; exit_c = (z - exit_sum) - y; exit_sum = z; };
  KsRun out;
  int left = n1 + n2, C = 0;
  Row row;
  const double dn1 = n1, dn2 = n2;
  for (std::size_t c = 0; c + 1 < k; ++c) {
    const int cc = x[c] + y[c];
    const int Cn = C + cc;
    // destinations kept: |s/n1 - (C - s)/n2| < d (an interval in s)
    int glo = n1 + 1, ghi = -1;
    for (int s = 0; s <= n1; ++s)
      if (!(std::fabs(s / dn1 - (Cn - s) / dn2) >= d)) {
        glo = std::min(glo, s);
        ghi = std::max(ghi, s);
      }
    std::fill(nv.begin(), nv.end(), 0.0);
    ks_step(v, nv, glo, ghi, cut, [&](int s) { return HyperLaw(cc, left, n1 - s); }, add, out,
            row, el, work, dl);
    // the window is the hull of the kept set: a point inside it that is not kept also leaves
    for (int s = std::max(glo, 0); s <= ghi; ++s)
      if (std::fabs(s / dn1 - (Cn - s) / dn2) >= d) {
        add(nv[s]);
        nv[s] = 0.0;
      }
    C = Cn;
    left -= cc;
    std::swap(v, nv);
  }
  out.exit = exit_sum;
  out.comp = std::max(0.0, 1.0 - sum_range(v.data(), v.size()));
  return out;
}

struct KsP {
  double lo = 0, hi = 1;
  bool exact = false;  // lo == hi == the p-value
  double cut = 0;      // the cut of the last run
};

// The KS p-value from run(cut) -> KsRun: exit (comp from 1e-2).  It is exact when the bound
// of its error (the mass left out, the rest of the tails, and 5e-324 per operation for the
// underflow) is at most 1e-12 of it.  Else the DP runs again with a cut at least 100 times
// smaller, aimed at a mass left out below 1e-13 of the p-value (this mass is about
// proportional to the cut), at most twice, down to kKsMinCut; if the last run is not exact,
// the result has certified bounds, widened by `rel` (relative rounding of the probabilities).
template <class Run>
inline KsP ks_pvalue(Run run, double rel, std::int64_t &work) {
  double cut = kPmfCut;
  KsP res;
  for (int pass = 0;; ++pass) {
    const KsRun o = run(cut);
    res.cut = cut;
    const double under = 5e-324 * static_cast<double>(work);
    if (o.comp >= 1e-2) {
      res.hi = o.comp;
      res.lo = std::max(0.0, o.comp - o.cut - under);
      res.exact = o.cut + under <= 1e-12 * o.comp;
    } else {
      const double p = std::min(1.0, o.exit);
      res.lo = std::max(0.0, p - o.tail - under);
      res.hi = std::min(1.0, p + o.cut + o.tail + under);
      res.exact = o.cut + o.tail + under <= 1e-12 * p;
    }
    if (res.exact) {
      res.lo = res.hi = o.comp >= 1e-2 ? o.comp : std::min(1.0, o.exit);
      return res;
    }
    const double p = res.lo;
    if (pass == 2 || cut <= kKsMinCut || !(o.cut > 0.5e-12 * p)) break;
    cut = std::max(kKsMinCut, cut * std::min(1e-2, 1e-13 * p / o.cut));
  }
  res.lo = res.lo * (1 - rel);
  res.hi = std::min(1.0, res.hi * (1 + rel));
  return res;
}

// Relative rounding bound of a KS DP: per step, the values of the rows (row_rel, with
// |log value| <= 700 for the small cuts) and the sums of a destination (fan-in m + 1).
inline double ks_rel(int steps, int m) {
  return (steps + 1.0) * (7 * row_rel(m + 1.0) + gam_n(m + 2.0));
}

// ---------------------------------------------------------------- grid DP (CvM, AD, Watson)

constexpr int kJB = 4;  // destinations computed together by block_kernel

inline std::size_t pad8(std::size_t m) { return (m + 7) & ~static_cast<std::size_t>(7); }

// One source state and its weights to the kJB destinations of a block; [lo, hi] is the
// range of its nonzero cells.
struct Contrib {
  std::size_t row;
  int lo, hi;
  double w[kJB];
};

// acc[t * astride + g] = sum_e e.w[t] * V[e.row * stride + g], for g in [g0, g1) (g0, g1
// multiples of 8, g1 <= stride).  Blocks of 4 x 8 sums stay in registers.
#if defined(__GNUC__) || defined(__clang__)
#if !defined(__clang__)
__attribute__((optimize("fp-contract=fast")))
#endif
inline void block_kernel(const double *V, std::size_t stride, const std::vector<Contrib> &cs,
                         int g0, int g1, double *acc, std::size_t astride) {
#if defined(__clang__)
#pragma clang fp contract(fast)
#endif
  typedef double v2 __attribute__((vector_size(16), aligned(8)));
  for (int g = g0; g < g1; g += 8) {
    v2 c[kJB][4];
    for (int t = 0; t < kJB; ++t)
      for (int u = 0; u < 4; ++u) c[t][u] = v2{0.0, 0.0};
    for (const Contrib &e : cs) {
      if (e.hi < g || e.lo >= g + 8) continue;
      const v2 *v = reinterpret_cast<const v2 *>(V + e.row * stride + g);
      const v2 x0 = v[0], x1 = v[1], x2 = v[2], x3 = v[3];
      for (int t = 0; t < kJB; ++t) {
        const v2 w = v2{e.w[t], e.w[t]};
        c[t][0] += w * x0;
        c[t][1] += w * x1;
        c[t][2] += w * x2;
        c[t][3] += w * x3;
      }
    }
    for (int t = 0; t < kJB; ++t) {
      v2 *o = reinterpret_cast<v2 *>(acc + t * astride + g);
      for (int u = 0; u < 4; ++u) o[u] = c[t][u];
    }
  }
}
#else
inline void block_kernel(const double *V, std::size_t stride, const std::vector<Contrib> &cs,
                         int g0, int g1, double *acc, std::size_t astride) {
  for (int g = g0; g < g1; g += 8) {
    double c[kJB][8] = {};
    for (const Contrib &e : cs) {
      if (e.hi < g || e.lo >= g + 8) continue;
      const double *v = V + e.row * stride + g;
      for (int t = 0; t < kJB; ++t)
        for (int u = 0; u < 8; ++u) c[t][u] = std::fma(e.w[t], v[u], c[t][u]);
    }
    for (int t = 0; t < kJB; ++t)
      for (int u = 0; u < 8; ++u) acc[t * astride + g + u] = c[t][u];
  }
}
#endif

// The states of the chain before a step, with the exact values of their partial sums: what
// exact_lists gives to grid_bounds when it stops.
struct ChainStart {
  int c = 0;                    // next step
  double h = 1, ext = 0, lost = 0;
  double rel = 0;               // relative rounding bound of the masses (grid_bounds)
  std::vector<int> src;         // state i: value lo[e] with mass m[e], off[i] <= e < off[i + 1]
  std::vector<std::size_t> off;
  std::vector<double> lo, m, mass;
};

// One run over the state (s, g); g = sum of the terms rounded down, in units of h (G h =
// the threshold).  rowfn(c, s, row) fills the transition row (absolute destinations);
// qfn(c, j) = term of state j at step c, divided by h.  Returns certified (lo, hi).
// Mass with g >= G is in the tail (lower bound).  The sum of the first steps - 1 terms is
// below (their g + steps - 1) h, and the last term needs no rounding to compare the total
// with G h; so an outcome in the tail ends with g >= G - (steps - 1), and the mass of
// these cells at the end is the uncertain part.  (A second run with the terms rounded up
// gives the same upper bound with steps in place of steps - 1.)  With `start`, the run
// starts from these states.
//
// Rounding of the probabilities: each step adds row_rel (the weights) and gam_n(fan-in + 1)
// (the sums of a cell) to the relative error of the masses; ext, lost and unc are
// compensated sums. The bounds are widened by this relative error.
// dl: the time limit (TimeLimit with the name `test`); the rows of a step have at most
// kMaxRowCells values (else MemoryLimit).
template <class RowFn, class QFn>
inline std::pair<double, double> grid_bounds(int steps, int G, double cutmass, RowFn rowfn,
                                             QFn qfn, std::int64_t &work,
                                             const ChainStart *start = nullptr,
                                             const Deadline *dl = nullptr,
                                             const char *test = "cvm_test") {
  const std::size_t Gp = pad8(static_cast<std::size_t>(G));  // row stride (zero padding)
  {
    std::vector<int> src{0}, glo{0}, ghi{0};
    std::vector<double> mass{1.0}, V(Gp, 0.0);
    V[0] = 1.0;
    CSum ext, lost;
    double rel = start ? start->rel : 0.0;
    int c0 = 0, rounded = steps - 1;  // sums rounded down: one cell each
    if (start) {
      // the states before step start->c with the exact values of their partial sums: each
      // value goes to its cell (one rounding, in place of those of the steps before)
      c0 = start->c;
      rounded = steps - c0;
      ext.add(start->ext);
      lost.add(start->lost);
      src = start->src;
      mass = start->mass;
      const std::size_t ns = src.size();
      glo.assign(ns, G);
      ghi.assign(ns, -1);
      V.assign(ns * Gp, 0.0);
      for (std::size_t i = 0; i < ns; ++i)
        for (std::size_t e = start->off[i]; e < start->off[i + 1]; ++e) {
          const int g = std::min(G - 1, std::max(0, static_cast<int>(std::floor(start->lo[e] / start->h))));
          V[i * Gp + g] += start->m[e];
          glo[i] = std::min(glo[i], g);
          ghi[i] = std::max(ghi[i], g);
        }
    }
    std::vector<Row> rows;
    std::vector<double> acc(kJB * Gp, 0.0);
    std::vector<Contrib> cs;
    std::vector<int> nsrc, nglo, nghi;
    std::vector<double> nmass, nV;
    for (int c = c0; c < steps && !src.empty(); ++c) {
      const std::size_t nr = src.size();
      rows.resize(nr);
      int jlo = INT_MAX, jhi = INT_MIN, widest = 0;
      double cells = 0;
      for (std::size_t i = 0; i < nr; ++i) {
        rowfn(c, src[i], rows[i]);
        lost.add(cutmass * mass[i]);
        if (rows[i].lo <= rows[i].hi) {
          jlo = std::min(jlo, rows[i].lo);
          jhi = std::max(jhi, rows[i].hi);
          widest = std::max(widest, rows[i].hi - rows[i].lo + 1);
          cells += rows[i].hi - rows[i].lo + 1;
        }
        if (cells > kMaxRowCells)
          throw MemoryLimit(std::string(test) + ": the transition rows of a step need more than "
                            "400 MB (n too large for the memory limit)");
      }
      std::size_t fanin = 1;
      nsrc.clear(); nglo.clear(); nghi.clear(); nmass.clear(); nV.clear();
      for (int jb = jlo; jb <= jhi; jb += kJB) {
        check_time(dl, test);
        // sources of the destinations jb .. jb + kJB - 1
        int tlo[kJB], thi[kJB];
        for (int t = 0; t < kJB; ++t) {
          tlo[t] = G;
          thi[t] = -1;
        }
        int blo = G, bhi = -1;
        cs.clear();
        for (std::size_t i = 0; i < nr; ++i) {
          const Row &R = rows[i];
          if (jb + kJB - 1 < R.lo || jb > R.hi) continue;
          Contrib e{i, glo[i], ghi[i], {0, 0, 0, 0}};
          bool any = false;
          for (int t = 0; t < kJB; ++t) {
            const int j = jb + t;
            if (j < R.lo || j > R.hi || j > jhi) continue;
            const double w = R.f[j - R.lo];
            const double wm = w * mass[i];
            if (wm < kSkip) {
              lost.add(wm);
              continue;
            }
            e.w[t] = w;
            any = true;
            tlo[t] = std::min(tlo[t], glo[i]);
            thi[t] = std::max(thi[t], ghi[i]);
          }
          if (!any) continue;
          cs.push_back(e);
          blo = std::min(blo, glo[i]);
          bhi = std::max(bhi, ghi[i]);
        }
        if (bhi < 0) continue;
        fanin = std::max(fanin, cs.size());
        const int g0 = blo & ~7, g1 = static_cast<int>(pad8(static_cast<std::size_t>(bhi) + 1));
        block_kernel(V.data(), Gp, cs, g0, g1, acc.data(), Gp);
        work += static_cast<std::int64_t>(cs.size()) * (g1 - g0);
        for (int t = 0; t < kJB; ++t) {
          const int j = jb + t, alo = tlo[t], ahi = thi[t];
          if (ahi < 0) continue;
          const double *a = &acc[t * Gp];
          double qd = qfn(c, j);
          qd = std::floor(qd);
          if (!(qd < G)) {
            ext.add(sum_range(a + alo, ahi - alo + 1));
            continue;
          }
          const int q = std::max(0, static_cast<int>(qd));
          const std::size_t base = nV.size();
          nV.resize(base + Gp, 0.0);
          double *out = &nV[base];
          const int last = std::min(ahi, G - 1 - q);
          if (q > 0 && ahi >= G - q) {
            int h0 = std::max(alo, G - q);
            ext.add(sum_range(a + h0, ahi - h0 + 1));
          }
          // cells below kSkip at both ends are removed (mass -> upper bound)
          int first = alo, fin = last;
          while (first <= fin && a[first] < kSkip) lost.add(a[first++]);
          while (fin >= first && a[fin] < kSkip) lost.add(a[fin--]);
          double m = 0;
          for (int g = first; g <= fin; ++g) {
            out[g + q] = a[g];
            m += a[g];
          }
          if (m > kDrop && first <= fin) {
            nsrc.push_back(j);
            nglo.push_back(first + q);
            nghi.push_back(fin + q);
            nmass.push_back(m);
          } else {
            lost.add(m);
            nV.resize(base);
          }
        }
      }
      rel += row_rel(widest) + gam_n(static_cast<double>(fanin) + 1.0);
      std::swap(src, nsrc); std::swap(glo, nglo); std::swap(ghi, nghi);
      std::swap(mass, nmass); std::swap(V, nV);
      if (src.empty()) break;
    }
    CSum unc;
    for (std::size_t i = 0; i < src.size(); ++i)
      for (int g = std::max(glo[i], G - rounded); g <= ghi[i]; ++g) unc.add(V[i * Gp + g]);
    rel += gam_n(G + 2.0);  // sum_range of a row of cells
    const double e = ext.val(), all = e + unc.val() + lost.val();
    return {std::min(1.0, e * (1.0 - rel)), std::min(1.0, all * (1.0 + rel))};
  }
}

// ---------------------------------------------------------------- grid with one FFT per step
//
// The chain of grid_bounds, with the law in a product form. For multinomial counts, with
// Y_c ~ Pois(m_c) independent (m_c = n p_c), P(X = x) = prod_c P(Y_c = x_c) / P(Pois(n) = n);
// for the first row of a 2 x k table, with Y_c ~ Bin(c_c, theta) (theta = n_1 / N),
// P(X = x) = prod_c P(Y_c = x_c) / P(Bin(N, theta) = n_1). So the state A_c(s, g) = P(Y_0 + ...
// + Y_c = s, cell g) (no conditioning) follows from
//   A_c(j, g + q_c(j)) = sum_x A_{c-1}(j - x, g) P(Y_c = x):
// for each cell g, a convolution in s with the same kernel, then a shift of the row j by its
// term q_c(j) (the term depends on S_c only). A state (s, g) has the probability A_c(s, g)
// w_c(s), with w_c(s) = P(rest = n - s) / P(total = n) (law.weight). The rows j with q_c(j)
// >= G are surely in the tail; for convex terms they are outside an interval [jl, jr], and
// the probability of each state to reach them is a binomial or hypergeometric tail
// (law.outside). The convolutions are FFTs in s (overlap-save in strips, two cells in one
// complex column), or direct sums when this is cheaper (first steps).
//
// Rounding error of the FFT: as in GofChain::run_fft (multinomial.hpp), the bounds move by at
// most err = sum over the steps and strips of ||z' - z||_2 sqrt(sum of w_c(j)^2 over the
// cells used) (times sqrt 2: real and imaginary parts), with ||z' - z||_2 <= ||a||_2 K_inf
// (2 e + sqrt 2 gam(2)) + ||kappa'||_2 min(||a||_2, ||a||_1 / sqrt(N_s)) to first order (e:
// error of the FFT of N_s points, a: the input of a strip, kappa' <= e sqrt(N_s) ||kappa||_2
// the error of the kernel spectrum). err is subtracted from p_lower and added to p_upper.
struct FftLaw {
  int nmax = 0;                // largest value of S_c
  std::vector<double> center;  // center[c]: the value of S_c with the smallest term
  std::function<double(int, int)> kernel;               // P(Y_c = x)
  std::function<double(int, int)> weight;               // w_c(j); c = -1: 1 at s = 0
  std::function<double(int, int, int, int)> outside;    // P(X_c outside [a, b] | S_{c-1} = s)
};

struct FftGrid {
  double lo = 0, hi = 1, err = 0;
  bool fft = false;  // at least one step used the FFT
};

// Work of grid_bounds_fft, in multiply-adds of grid_bounds (0.23 ns on an Apple M4 Max): a
// butterfly of the FFT is about 3.5 of them, a multiply-add of its dense direct sums about
// 0.8. The choices use these work counts, not the time measured.
constexpr double kFftButterfly = 3.5;
constexpr double kFftDense = 0.8;

template <class QFn>
inline FftGrid grid_bounds_fft(int steps, int G, const FftLaw &law, QFn qfn, std::int64_t &work,
                               const ChainStart *start, double max_cells, int mode = 0,
                               const Deadline *dl = nullptr, const char *test = "cvm_test") {
  namespace f = detail_fft;
  FftGrid res;
  CSum ext, lost, unc;
  double err = 0, rel = start ? start->rel : 0.0;
  int c0 = 0, rounded = steps - 1;
  int s0 = 0, S = 1, gw = 1;
  std::vector<double> A{1.0}, An, wj, v, kap;
  std::vector<int> qj;
  if (start) {
    c0 = start->c;
    rounded = steps - c0;
    ext.add(start->ext);
    lost.add(start->lost);
    int smin = INT_MAX, smax = INT_MIN;
    for (int s : start->src) {
      smin = std::min(smin, s);
      smax = std::max(smax, s);
    }
    if (smin > smax) {
      res.lo = std::min(1.0, ext.val() * (1 - rel));
      res.hi = std::min(1.0, (ext.val() + lost.val()) * (1 + rel));
      return res;
    }
    s0 = smin;
    S = smax - smin + 1;
    gw = G;
    if (static_cast<double>(S) * gw > max_cells) throw std::length_error("grid_bounds_fft");
    A.assign(static_cast<std::size_t>(S) * gw, 0.0);
    for (std::size_t i = 0; i < start->src.size(); ++i) {
      const int s = start->src[i];
      const double w = law.weight(c0 - 1, s);
      for (std::size_t e = start->off[i]; e < start->off[i + 1]; ++e) {
        if (!(w > 0) || !std::isfinite(start->m[e] / w)) {
          lost.add(start->m[e]);
          continue;
        }
        const int g = std::min(G - 1, std::max(0, static_cast<int>(std::floor(start->lo[e] / start->h))));
        A[static_cast<std::size_t>(s - s0) * gw + g] += start->m[e] / w;
      }
    }
  }
  f::FFT1 fs;
  std::vector<f::cplx> D, kh;
  for (int c = c0; c < steps && S > 0; ++c) {
    check_time(dl, test);
    const int smin = s0, smax = s0 + S - 1;
    auto qof = [&](int j) {
      const double qd = std::floor(qfn(c, j));
      return qd < G ? static_cast<int>(std::max(0.0, qd)) : G;
    };
    // the rows with a term below G: [jl, jr] (the terms are convex in j)
    const int jc = std::min(law.nmax, std::max(0, static_cast<int>(std::lround(law.center[c]))));
    int jl = jc, jr = jc - 1;
    if (qof(jc) < G) {
      jr = jc;
      while (jl > 0 && qof(jl - 1) < G) --jl;
      while (jr < law.nmax && qof(jr + 1) < G) ++jr;
    }
    const int ja = std::max(jl, smin), jb = std::min(jr, law.nmax);
    // each state: its probability to leave [ja, jb] is in the tail
    for (int i = 0; i < S; ++i) {
      const int s = s0 + i;
      const double M = law.weight(c - 1, s) * sum_range(A.data() + static_cast<std::size_t>(i) * gw, gw);
      if (M > 0) ext.add(M * (ja <= jb ? law.outside(c, s, ja - s, jb - s) : 1.0));
    }
    if (ja > jb) {
      S = 0;
      break;
    }
    const int xl = std::max(0, ja - smax), xr = jb - smin, X = xr - xl + 1, Wd = jb - ja + 1;
    rel += row_rel(X) + gam_n(X + 1.0);  // the weights and the sums of a cell
    kap.resize(X);
    double k1 = 0, k2 = 0;
    for (int x = xl; x <= xr; ++x) {
      kap[x - xl] = law.kernel(c, x);
      k1 += kap[x - xl];
      k2 += kap[x - xl] * kap[x - xl];
    }
    wj.resize(Wd);
    qj.resize(Wd);
    int qmax = 0;
    for (int j = ja; j <= jb; ++j) {
      wj[j - ja] = law.weight(c, j);
      qj[j - ja] = qof(j);
      qmax = std::max(qmax, qj[j - ja]);
    }
    const int gn = std::min(G, gw + qmax);
    if (static_cast<double>(Wd) * gn > max_cells) throw std::length_error("grid_bounds_fft");
    An.assign(static_cast<std::size_t>(Wd) * gn, 0.0);
    // a computed row of the convolution (cells 0 .. gw - 1), before its shift
    auto take = [&](int j, const double *row, double scale) {
      const int q = qj[j - ja];
      double *out = An.data() + static_cast<std::size_t>(j - ja) * gn;
      const int keep = std::min(gw, G - q);  // g + q < G
      for (int g = 0; g < keep; ++g) {
        const double t = row[g] * scale;
        out[g + q] = t > 0 ? t : 0.0;
      }
      double tail = 0;
      for (int g = std::max(keep, 0); g < gw; ++g) tail += row[g];
      ext.add(wj[j - ja] * tail * scale);
    };
    // FFT sizes: N_s >= (one strip) or memory limit; two cells g in one complex column
    const int Gc = (gw + 1) / 2;
    int Ns = 2;
    while (Ns < Wd + X - 1) Ns <<= 1;
    while (Ns > 2 && static_cast<double>(Ns) * Gc > max_cells / 2 && Ns / 2 >= X + 1) Ns >>= 1;
    const bool fits = static_cast<double>(Ns) * Gc <= max_cells / 2 && Ns >= X;
    const int Bs = Ns - X + 1, strips = fits ? (Wd + Bs - 1) / Bs : 0;
    int lns = 0;
    while ((1 << lns) < Ns) ++lns;
    const double direct_cost = static_cast<double>(S) * X * gw * kFftDense;
    const double fft_cost = fits ? static_cast<double>(strips) * Ns * Gc * lns * kFftButterfly
                                 : std::numeric_limits<double>::infinity();
    const bool use_fft = mode == 1 ? (fits && S > 1) : mode == 2 ? false : fft_cost < direct_cost;
    if (!use_fft) {
      v.assign(gw, 0.0);
      for (int j = ja; j <= jb; ++j) {
        std::fill(v.begin(), v.end(), 0.0);
        const int xa = std::max(xl, j - smax), xb = std::min(xr, j - smin);
        for (int x = xa; x <= xb; ++x) {
          const double w = kap[x - xl];
          const double *src = A.data() + static_cast<std::size_t>(j - x - s0) * gw;
          for (int g = 0; g < gw; ++g) v[g] += w * src[g];
        }
        work += static_cast<std::int64_t>(std::max(0, xb - xa + 1) * gw * kFftDense);
        take(j, v.data(), 1.0);
      }
    } else {
      res.fft = true;
      if (fs.n != Ns) fs.init(Ns);
      const double es = fs.relerr(), g2 = std::sqrt(2.0) * f::gam(2);
      const double cfac = es + g2 * (1 + es) + es * (1 + g2) * (1 + es);
      // kernel spectrum
      kh.assign(Ns, f::cplx(0, 0));
      for (int i = 0; i < X; ++i) kh[i] = kap[i];
      fs.run(kh.data(), 1);
      const double Kd = 1.01 * es * std::sqrt(static_cast<double>(Ns)) * std::sqrt(k2 * (1 + f::gam(X + 2.0)));
      const double Kinf = k1 * (1 + f::gam(X + 1.0)) + Kd;
      const std::size_t N = static_cast<std::size_t>(Ns) * Gc;
      D.resize(N);
      const int *rs = fs.rev.data();
      std::vector<double> col1(Gc);
      v.assign(2 * Gc, 0.0);
      for (int st = 0; st < strips; ++st) {
        const int j0 = ja + st * Bs, j1 = std::min(jb, j0 + Bs - 1);
        std::fill(D.begin(), D.end(), f::cplx(0, 0));
        std::fill(col1.begin(), col1.end(), 0.0);
        double a2 = 0;
        for (int i = 0; i < Ns; ++i) {
          const int s = j0 - xr + i;
          if (s < smin || s > smax) continue;
          const double *row = A.data() + static_cast<std::size_t>(s - s0) * gw;
          f::cplx *drow = D.data() + static_cast<std::size_t>(rs[i]) * Gc;
          for (int m = 0; m < Gc; ++m) {
            const double u = row[2 * m], w = 2 * m + 1 < gw ? row[2 * m + 1] : 0.0;
            drow[m] = f::cplx(u, w);
            a2 += u * u + w * w;
            col1[m] += u + w;
          }
        }
        double c1 = 0;
        for (double t : col1) c1 += t * t;
        a2 = std::sqrt(a2 * (1 + f::gam(N + 2.0))) * (1 + f::kU);
        c1 = std::sqrt(c1 * (1 + f::gam(Gc + 2.0))) * (1 + f::gam(Ns + 2.0));
        fs.stages(D.data(), Gc);
        for (int xi = 0; xi < Ns; ++xi) {
          f::cplx *drow = D.data() + static_cast<std::size_t>(xi) * Gc;
          const f::cplx kv = kh[xi];
          for (int m = 0; m < Gc; ++m) drow[m] = std::conj(f::cmul(drow[m], kv));
        }
        fs.run(D.data(), Gc);
        work += static_cast<std::int64_t>(static_cast<double>(N) * lns * kFftButterfly);
        // the result is conj(D) / N_s
        const double inv = 1.0 / Ns;
        double w2 = 0;
        for (int j = j0; j <= j1; ++j) {
          const f::cplx *drow = D.data() + static_cast<std::size_t>(j - j0 + X - 1) * Gc;
          for (int m = 0; m < Gc; ++m) {
            v[2 * m] = drow[m].real();
            v[2 * m + 1] = -drow[m].imag();
          }
          take(j, v.data(), inv);
          w2 += wj[j - ja] * wj[j - ja];
        }
        const double ez = 1.01 * (Kinf * cfac * a2 + Kd * std::min(a2, c1 / std::sqrt(static_cast<double>(Ns))));
        err += 1.01 * std::sqrt(2.0) * ez * std::sqrt(static_cast<double>(Gc) * w2 * (1 + f::gam(Wd + 4.0)));
      }
    }
    // trim the rows of small probability at both ends
    int first = 0, last = Wd - 1;
    auto rowmass = [&](int i) { return wj[i] * sum_range(An.data() + static_cast<std::size_t>(i) * gn, gn); };
    double m;
    while (first <= last && (m = rowmass(first)) <= kDrop) {
      lost.add(m);
      ++first;
    }
    while (last > first && (m = rowmass(last)) <= kDrop) {
      lost.add(m);
      --last;
    }
    if (first > last) {
      S = 0;
      break;
    }
    s0 = ja + first;
    S = last - first + 1;
    gw = gn;
    A.assign(An.begin() + static_cast<std::size_t>(first) * gn, An.begin() + static_cast<std::size_t>(last + 1) * gn);
  }
  for (int i = 0; i < S; ++i) {
    const double w = law.weight(steps - 1, s0 + i);
    const double *row = A.data() + static_cast<std::size_t>(i) * gw;
    double t = 0;
    for (int g = std::max(0, G - rounded); g < gw; ++g) t += row[g];
    unc.add(w * t);
  }
  res.err = err;
  rel += gam_n(G + 2.0);
  const double e = ext.val(), all = e + unc.val() + lost.val();
  res.lo = std::min(1.0, std::max(0.0, e - err) * (1 - rel));
  res.hi = std::min(1.0, (all + err) * (1 + rel));
  return res;
}

// ---------------------------------------------------------------- exact lists

constexpr int kListBuckets = 2;  // a union of T values uses kListBuckets * min(T, B) buckets
constexpr int kListSmall = 64;   // a union of at most kListSmall values is sorted
constexpr int kListSort = 4;     // at most kListSort * B values of shared buckets are sorted

// a value of the partial sum, known to be in [lo, hi] (the rounding bounds), and its mass
struct Interval {
  double lo, hi, m;
};

struct ListOpts {
  int B = 2000;              // values of a state, at most
  double thi = 0, tlo = 0;   // a sum >= thi is in the tail; a sum < tlo is not (tlo <= thi)
  double tol = 0;            // values closer than tol are one value
  double wtol = -1;          // a bucket wider than wtol holds several values (default: tol)
  double drop = kDrop;       // states below this mass are removed (mass -> upper bound)
  bool widths = false;       // the terms have rounding bounds (lo < hi), or tlo < thi
  std::int64_t max_work = 0; // stop above this work (0: no limit)
  std::size_t max_items = 0; // stop above this number of values of a step (0: no limit)
  double max_row_cells = kMaxRowCells;  // stop above this number of values of the rows of a step
  const Deadline *deadline = nullptr;   // stop at this time (time_limit = true)
  ChainStart *start = nullptr;  // gets the states at the stop
};

struct ListOut {
  double lo = 0, hi = 1;
  bool exact = false;       // the uncertain part is below 1e-12 of the lower bound
  bool stopped = false;     // the run stopped (lo, hi not set)
  bool time_limit = false;  // it stopped at o.deadline
};

// The same chain as grid_bounds, with no grid.  Each state keeps the law of its partial sum:
// the list of the different values, sorted, each with its mass.  A step to the state j adds
// the term of the step to the list of each source, then takes the union of these lists.
// Values that differ by at most tol are one value.  The run stops at the first state with
// more than B values; `start` then gets the states before this step, all exact, and the grid
// can continue from them.  If the run does not stop, the result is exact.
//
// Union of T values: they go to kListBuckets * min(T, B) buckets of equal width between the
// smallest and the largest one.  A bucket with one value needs no sort; the values of the
// other buckets are sorted.  Mass with lo + term + rest >= thi is final and enters no list,
// with rest(c, j) a lower bound of the terms after step c from the state j.  The last step
// builds no list: for each source and each j, the mass with lo + dlo >= thi is in the tail
// and the mass with lo + dlo < thi and hi + dhi >= tlo is uncertain.
//
// rowfn(c, s, row): transition row of the state s at step c (absolute destinations);
// returns the part of the mass of s that the row leaves out (-> upper bound).
// shift(c, s, j, dlo, dhi): the term.  tick(): called once per destination (may throw).
//
// Rounding of the probabilities: as in grid_bounds, each step adds row_rel and gam_n(T + 1)
// (T: the values united into one destination) to the relative error of the masses; lo and
// hi are widened by it (exact results are not).
template <class RowFn, class ShiftFn, class RestFn, class Tick>
inline ListOut exact_lists(int steps, const ListOpts &o, RowFn rowfn, ShiftFn shift,
                               RestFn rest, Tick tick, std::int64_t &work) {
  const std::size_t B = static_cast<std::size_t>(o.B);
  const std::size_t Mmax = B * kListBuckets;
  const double tol = o.tol, wtol = o.wtol >= 0 ? o.wtol : o.tol, inf = HUGE_VAL;
  ListOut out;
  // state i: source src[i], intervals off[i] .. off[i + 1] - 1 of (LO, HI, MS)
  std::vector<int> src{0}, nsrc;
  std::vector<std::size_t> off{0, 1}, noff;
  std::vector<double> LO{0.0}, HI{0.0}, MS{1.0}, mass{1.0}, nLO, nHI, nMS, nmass;
  std::vector<double> SUF{1.0};  // SUF[e]: mass of the intervals e, e + 1, ... of the state
  CSum ext, unc, lost;
  double rel = 0;
  struct In {  // a source of a destination: state, weight, term, end of its intervals
    std::size_t i;
    double w, dlo, dhi;
    std::size_t e1;
  };
  std::vector<Row> rows;
  std::vector<In> in;
  std::vector<Interval> cand, split;  // intervals of a destination, sorted by lo
  std::vector<double> bm, blo, bhi;
  std::vector<int> ids;
  const std::int64_t work0 = work;
  const auto by_lo = [](const Interval &a, const Interval &b) {
    return a.lo < b.lo || (a.lo == b.lo && a.hi < b.hi);
  };
  // adds the masses of equal intervals of a sorted list
  const auto unite_sorted = [&](std::vector<Interval> &v) {
    if (v.empty()) return;
    std::size_t e0 = 0;
    for (std::size_t e = 1; e < v.size(); ++e) {
      if (v[e].lo - v[e0].lo <= tol && std::fabs(v[e].hi - v[e0].hi) <= tol) {
        v[e0].hi = std::max(v[e0].hi, v[e].hi);
        v[e0].m += v[e].m;
      } else {
        v[++e0] = v[e];
      }
    }
    v.resize(e0 + 1);
  };
  // exact union
  const auto unite = [&](std::vector<Interval> &v) {
    std::sort(v.begin(), v.end(), by_lo);
    unite_sorted(v);
  };
  for (int c = 0; c + 1 < steps && !src.empty(); ++c) {
    const std::size_t nr = src.size();
    const double ext0 = ext.val(), lost0 = lost.val(), rel0 = rel;
    const auto stop_here = [&]() {
      if (o.start) {
        o.start->c = c;
        o.start->ext = ext0;
        o.start->lost = lost0;
        o.start->rel = rel0;
        o.start->src.swap(src);
        o.start->off.swap(off);
        o.start->lo.swap(LO);
        o.start->m.swap(MS);
        o.start->mass.swap(mass);
      }
      out.stopped = true;
      return out;
    };
    rows.resize(nr);
    int jlo = INT_MAX, jhi = INT_MIN, widest = 0;
    double cells = 0;
    std::size_t Tmax = 1;
    for (std::size_t i = 0; i < nr; ++i) {
      lost.add(mass[i] * rowfn(c, src[i], rows[i]));
      if (rows[i].lo <= rows[i].hi) {
        jlo = std::min(jlo, rows[i].lo);
        jhi = std::max(jhi, rows[i].hi);
        widest = std::max(widest, rows[i].hi - rows[i].lo + 1);
        cells += rows[i].hi - rows[i].lo + 1;
      }
      if (cells > o.max_row_cells) {  // before the next rows are made
        std::vector<Row>().swap(rows);
        return stop_here();
      }
    }
    nsrc.clear(); noff.assign(1, 0); nLO.clear(); nHI.clear(); nMS.clear(); nmass.clear();
    for (int j = jlo; j <= jhi; ++j) {
      if (o.deadline && o.deadline->passed()) {
        out.time_limit = true;
        return stop_here();
      }
      in.clear();
      std::size_t T = 0;
      double vmin = inf, vmax = -inf;
      const double thr = o.thi - rest(c, j);
      for (std::size_t i = 0; i < nr; ++i) {
        const Row &R = rows[i];
        if (j < R.lo || j > R.hi) continue;
        const double w = R.f[j - R.lo], wm = w * mass[i];
        if (wm < kSkip) {
          lost.add(wm);
          continue;
        }
        In s{i, w, 0.0, 0.0, 0};
        shift(c, src[i], j, s.dlo, s.dhi);
        // the intervals with lo + term >= thr are surely in the tail: final
        const double *l0 = LO.data() + off[i], *l1 = LO.data() + off[i + 1];
        s.e1 = off[i] + static_cast<std::size_t>(std::lower_bound(l0, l1, thr - s.dlo) - l0);
        if (s.e1 < off[i + 1]) ext.add(w * SUF[s.e1]);
        if (s.e1 == off[i]) continue;
        in.push_back(s);
        T += s.e1 - off[i];
        vmin = std::min(vmin, LO[off[i]] + s.dlo);
        vmax = std::max(vmax, LO[s.e1 - 1] + s.dlo);
      }
      if (in.empty()) continue;
      tick();
      Tmax = std::max(Tmax, T);
      work += static_cast<std::int64_t>(T);
      if ((o.max_work > 0 && work - work0 > o.max_work) || (o.max_items > 0 && nLO.size() > o.max_items))
        return stop_here();
      bool done = false;
      if (T <= kListSmall || !(vmax > vmin)) {
        cand.clear();
        for (const In &s : in)
          for (std::size_t e = off[s.i]; e < s.e1; ++e)
            cand.push_back(Interval{LO[e] + s.dlo, HI[e] + s.dhi, s.w * MS[e]});
        unite(cand);
        done = true;
      }
      if (!done) {
        if (bm.empty()) {
          bm.resize(Mmax);
          blo.resize(Mmax);
          bhi.resize(Mmax);
        }
        const std::size_t M = std::min(Mmax, T * kListBuckets);  // buckets of this union
        std::fill(bm.begin(), bm.begin() + M, 0.0);
        std::fill(blo.begin(), blo.begin() + M, inf);
        std::fill(bhi.begin(), bhi.begin() + M, -inf);
        const double inv = static_cast<double>(M - 1) / (vmax - vmin);
        for (const In &s : in) {
          const double w = s.w, base = s.dlo - vmin;
          const std::size_t e0 = off[s.i], e1 = s.e1;
          for (std::size_t e = e0; e < e1; ++e) {
            const std::size_t b =
                std::min(M - 1, static_cast<std::size_t>(std::max(0.0, (LO[e] + base) * inv)));
            bm[b] += w * MS[e];
            blo[b] = std::min(blo[b], LO[e] + s.dlo);
            bhi[b] = std::max(bhi[b], HI[e] + s.dhi);
          }
        }
        ids.clear();
        bool pure = true;  // each bucket holds one value
        for (std::size_t b = 0; b < M; ++b)
          if (bm[b] > 0) {
            ids.push_back(static_cast<int>(b));
            if (bhi[b] - blo[b] > wtol) pure = false;
          }
        const std::size_t N = ids.size();
        if (N <= B && pure) {
          cand.clear();
          for (int b : ids) cand.push_back(Interval{blo[b], bhi[b], bm[b]});
          unite_sorted(cand);  // one value at the limit of two buckets
          done = true;
        } else if (N <= B) {
          // some buckets hold several values: sort the values of these buckets
          split.clear();
          for (const In &s : in) {
            const double base = s.dlo - vmin;
            for (std::size_t e = off[s.i]; e < s.e1; ++e) {
              const std::size_t b =
                  std::min(M - 1, static_cast<std::size_t>(std::max(0.0, (LO[e] + base) * inv)));
              if (bhi[b] - blo[b] > wtol)
                split.push_back(Interval{LO[e] + s.dlo, HI[e] + s.dhi, s.w * MS[e]});
            }
            if (split.size() > B * kListSort) break;
          }
          if (split.size() <= B * kListSort) {
            unite(split);
            std::size_t np = 0;
            for (int b : ids) np += !(bhi[b] - blo[b] > wtol);
            if (np + split.size() <= B) {
              cand.clear();
              for (int b : ids)
                if (!(bhi[b] - blo[b] > wtol)) cand.push_back(Interval{blo[b], bhi[b], bm[b]});
              cand.insert(cand.end(), split.begin(), split.end());
              unite(cand);
              done = true;
            }
          }
        }
        if (!done) return stop_here();  // more than B values
      }
      const std::size_t base = nLO.size();
      double m = 0;
      for (const Interval &it : cand) {
        if (it.m < kSkip) {
          lost.add(it.m);
          continue;
        }
        nLO.push_back(it.lo);
        nHI.push_back(it.hi);
        nMS.push_back(it.m);
        m += it.m;
      }
      if (m > o.drop) {
        nsrc.push_back(j);
        noff.push_back(nLO.size());
        nmass.push_back(m);
      } else {
        lost.add(m);
        nLO.resize(base);
        nHI.resize(base);
        nMS.resize(base);
      }
    }
    rel += row_rel(widest) + gam_n(static_cast<double>(Tmax) + 1.0);
    src.swap(nsrc); off.swap(noff); LO.swap(nLO); HI.swap(nHI); MS.swap(nMS); mass.swap(nmass);
    SUF.resize(MS.size());
    for (std::size_t i = 0; i < src.size(); ++i) {
      double acc = 0;
      for (std::size_t e = off[i + 1]; e-- > off[i];) SUF[e] = (acc += MS[e]);
    }
  }
  // last step
  int last_width = 1;
  std::size_t Lmax = 1;
  {
    const int c = steps - 1;
    const bool two = o.widths;
    Row R;
    std::vector<double> slo, shi, his;
    std::vector<std::size_t> ord;
    for (std::size_t i = 0; i < src.size(); ++i) {
      lost.add(mass[i] * rowfn(c, src[i], R));
      last_width = std::max(last_width, R.hi - R.lo + 1);
      const std::size_t e0 = off[i], L = off[i + 1] - off[i];
      Lmax = std::max(Lmax, L);
      const double *lo = &LO[e0], *hi = &HI[e0], *ms = &MS[e0];
      // slo[e]: mass of the intervals e, e + 1, ... in the order of lo; shi: in the order of hi
      slo.assign(L + 1, 0.0);
      for (std::size_t e = L; e-- > 0;) slo[e] = slo[e + 1] + ms[e];
      if (two) {
        ord.resize(L);
        for (std::size_t e = 0; e < L; ++e) ord[e] = e;
        std::sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return hi[a] < hi[b]; });
        his.resize(L);
        shi.assign(L + 1, 0.0);
        for (std::size_t e = 0; e < L; ++e) his[e] = hi[ord[e]];
        for (std::size_t e = L; e-- > 0;) shi[e] = shi[e + 1] + ms[ord[e]];
      }
      for (int j = R.lo; j <= R.hi; ++j) {
        const double w = R.f[j - R.lo];
        double dlo = 0, dhi = 0;
        shift(c, src[i], j, dlo, dhi);
        const std::size_t a = std::lower_bound(lo, lo + L, o.thi - dlo) - lo;
        ext.add(w * slo[a]);
        if (two) {
          const std::size_t b = std::lower_bound(his.begin(), his.end(), o.tlo - dhi) - his.begin();
          unc.add(w * std::max(shi[b] - slo[a], 0.0));
        }
      }
      work += static_cast<std::int64_t>(L) + (R.hi - R.lo + 1);
    }
  }
  // the suffix sums of the lists, and the weights of the last step
  rel += gam_n(static_cast<double>(Lmax) + 2.0) + row_rel(last_width);
  const double e = ext.val(), u = unc.val(), l = lost.val();
  out.exact = u + l <= 1e-12 * e;
  out.lo = std::min(1.0, out.exact ? e : e * (1.0 - rel));
  out.hi = std::min(1.0, out.exact ? e + u + l : (e + u + l) * (1.0 + rel));
  return out;
}

struct SumBounds {
  double lo = 1, hi = 1;
  bool exact = true;
  bool fft = false;     // the grid used the FFT (grid_bounds_fft)
  double fft_err = 0;   // its bound of the rounding error of the FFT (in lo and hi)
  std::string note;     // why the result is not exact
};

// The method argument of the tests that have lists and a grid (CvM, AD, Watson): "auto" or
// "dp" (exact lists, then binning), "binning" (binning from the start; the old name "grid"
// also works). Returns true for binning from the start.
inline bool binning_only(const std::string &method, const char *fn) {
  if (method == "auto" || method == "dp") return false;
  if (method == "binning" || method == "grid") return true;
  throw std::invalid_argument(std::string(fn) + ": method must be 'auto', 'dp' or 'binning'");
}

// The note of a result of binning.
inline std::string binning_note(int grid, bool time_limit) {
  return std::string(time_limit ? "time limit of the exact lists; " : "") + "binning with " +
         std::to_string(grid) + " steps";
}

// P(sum of the terms >= wt) along the chain.  "auto" and "dp": exact lists with at most
// `grid` values per state; when a state has more values, the grid with `grid` steps continues
// from the exact states.  "binning": the grid from the start.
//
// The grid: direct sums (grid_bounds) or one FFT per step (grid_bounds_fft, with the law in
// product form `law`). fft = 0: direct sums; 1: FFT; -1 (automatic): for grid >= 1024, both
// with grid / 16 bins first (about 1/8 of the time); the FFT is used if its work was smaller
// (kFftButterfly), and if its error bound, which grows about as sqrt(grid), stays below 5% of
// the width expected with `grid` bins.  The certified intervals of these trial runs are
// intersected with the interval of the final grid.
//
// max_seconds (0: no limit): the lists stop at half of it, and binning continues from their
// states; binning that does not end in time throws TimeLimit.
constexpr double kFftMaxCells = 33554432;  // grid_bounds_fft: doubles of one array (256 MB)

template <class RowFn, class TFn>
inline SumBounds sum_bounds(int steps, double wt, int grid, double cutmass, RowFn rowfn, TFn tfn,
                            const std::string &method, std::int64_t &work,
                            const FftLaw *law = nullptr, int fft = -1, double max_seconds = 0,
                            const char *test = "cvm_test") {
  SumBounds res;
  if (!(wt > 0)) return res;
  const Deadline dl(max_seconds), half(0.5 * max_seconds);
  const Deadline *pdl = dl.active ? &dl : nullptr;
  bool lists_time = false;
  ChainStart start;
  const bool lists = !binning_only(method, test);
  if (lists) {
    ListOpts o;
    o.B = grid;
    o.thi = o.tlo = wt;
    o.tol = 1e-12 * wt;  // rounding of the sums; the tolerance of ties is 1e-9
    o.start = &start;
    o.deadline = half.active ? &half : nullptr;
    const ListOut r = exact_lists(
        steps, o,
        [&](int c, int s, Row &R) {
          rowfn(c, s, R);
          return cutmass;
        },
        [&](int c, int, int j, double &dlo, double &dhi) { dlo = dhi = tfn(c, j); },
        [](int, int) { return 0.0; }, [] { check_interrupt(); }, work);
    if (!r.stopped) {
      res.lo = r.exact ? r.hi : r.lo;
      res.hi = r.hi;
      res.exact = r.exact;
      if (!r.exact) res.note = "cuts";
      return res;
    }
    lists_time = r.time_limit;
  }
  const ChainStart *st = lists ? &start : nullptr;
  bool use_fft = law != nullptr && fft == 1;
  // [tlo, thi]: the intersection of the certified intervals of the trial runs
  double tlo = 0, thi = 1;
  if (law != nullptr && fft == -1 && grid >= 1024) {
    // the two methods with grid / 16 bins: work, width and error of the FFT
    const int g0 = grid / 16;
    const double h0 = wt / g0;
    start.h = h0;
    auto q0 = [&](int c, int j) { return tfn(c, j) / h0; };
    std::int64_t wd = 0, wf = 0;
    const auto b0 = grid_bounds(steps, g0, cutmass, rowfn, q0, wd, st, pdl, test);
    tlo = b0.first;
    thi = b0.second;
    if (wd > 10000000) {  // more than about 2 ms
      try {
        const FftGrid r0 = grid_bounds_fft(steps, g0, *law, q0, wf, st, kFftMaxCells, 0, pdl, test);
        const double width = std::max(0.0, r0.hi - r0.lo - 2 * r0.err) / 16;
        use_fft = wf < wd && r0.err * 4 <= 0.05 * width;
        tlo = std::max(tlo, r0.lo);
        thi = std::min(thi, r0.hi);
      } catch (const std::length_error &) {
      } catch (const std::bad_alloc &) {
      }
    }
    work += wd + wf;
  }
  // each interval contains p, so the intersection does too, and it can only be narrower than
  // the interval of the final grid (if two intervals do not meet, a bound is wrong: the final
  // interval stays as it is)
  const auto intersect = [&](double lo, double hi) {
    res.lo = lo;
    res.hi = hi;
    const double l = std::max(lo, tlo), u = std::min(hi, thi);
    if (l <= u) {
      res.lo = l;
      res.hi = u;
    }
  };
  const double h = wt / grid;
  start.h = h;
  auto qfn = [&](int c, int j) { return tfn(c, j) / h; };
  res.exact = false;
  res.note = binning_note(grid, lists_time);
  if (use_fft) {
    try {
      const FftGrid r = grid_bounds_fft(steps, grid, *law, qfn, work, st, kFftMaxCells,
                                        fft == 1 ? 1 : 0, pdl, test);
      intersect(r.lo, r.hi);
      res.fft = r.fft;
      res.fft_err = r.err;
      return res;
    } catch (const std::length_error &) {
    } catch (const std::bad_alloc &) {
    }
  }
  const auto b = grid_bounds(steps, grid, cutmass, rowfn, qfn, work, st, pdl, test);
  intersect(b.first, b.second);
  return res;
}

// P(sum_{c<k-1} a_c Z_c^2 / n >= w), X ~ Mult(n, p) (grid: dp.cvm1_bounds).
inline SumBounds cvm1_bounds(double w, const std::vector<double> &p,
                             const std::vector<double> &wgt, int n, int grid,
                             const std::string &method, std::int64_t &work, int fft = -1,
                             double max_seconds = 0) {
  const double wt = w * (1 - kRtol);
  std::vector<double> P = cumsum(p), r = chain_ratios(p);
  const double cutmass = kPmfCut * (n + 1.0);
  auto rowfn = [&](int c, int s, Row &R) {
    binom_row(R, n - s, r[c], 0, n - s, kPmfCut);
    R.lo += s;
    R.hi += s;
  };
  auto tfn = [&](int c, int j) {
    double Z = j - n * P[c];
    return wgt[c] * (Z * Z) / n;
  };
  // product form: Y_c ~ Pois(n p_c); w_c(j) = P(Pois(M_c) = n - j) / P(Pois(n) = n)
  const int k = static_cast<int>(p.size());
  std::vector<double> M(k + 1, 0.0);  // M[i] = n (p_i + ... + p_{k-1}); M_c = M[c + 1]
  for (int i = k - 1; i >= 0; --i) M[i] = M[i + 1] + n * p[i];
  const double pnn = dpois_raw(n, n);
  FftLaw law;
  law.nmax = n;
  law.center.resize(k);
  for (int c = 0; c < k; ++c) law.center[c] = n * P[c];
  law.kernel = [&](int c, int x) { return dpois_raw(x, n * p[c]); };
  law.weight = [&](int c, int j) { return j > n ? 0.0 : dpois_raw(n - j, M[c + 1]) / pnn; };
  law.outside = [&](int c, int s, int a, int b) { return binom_outside(n - s, r[c], a, b); };
  return sum_bounds(k - 1, wt, grid, cutmass, rowfn, tfn, method, work, &law, fft, max_seconds);
}

// CvM of a 2 x k table, with ties (grid: dp.cvm2_bounds).  Sets the statistic w.
inline SumBounds cvm2_bounds(const std::vector<int> &x, const std::vector<int> &y, int grid,
                             const std::string &method, double &w, std::int64_t &work,
                             int fft = -1, double max_seconds = 0) {
  const std::size_t k = x.size();
  std::vector<int> cnt(k);
  long long n1 = 0, n2 = 0;
  for (std::size_t c = 0; c < k; ++c) {
    cnt[c] = x[c] + y[c];
    n1 += x[c];
    n2 += y[c];
  }
  const long long N = n1 + n2;
  const double coef = static_cast<double>(n1 * n2) / static_cast<double>(N * N);
  const double dn1 = static_cast<double>(n1), dn2 = static_cast<double>(n2);
  auto term = [&](long long s, long long C, std::size_t c) {
    double u = s / dn1 - (C - s) / dn2;
    return coef * cnt[c] * (u * u);
  };
  w = 0;
  long long S1 = 0, Cs = 0;
  for (std::size_t c = 0; c < k; ++c) {
    S1 += x[c];
    Cs += cnt[c];
    w += term(S1, Cs, c);
  }
  const double wt = w * (1 - kRtol);
  std::vector<int> leftc(k), Cafter(k);
  {
    long long left = N, C = 0;
    for (std::size_t c = 0; c < k; ++c) {
      leftc[c] = static_cast<int>(left);
      C += cnt[c];
      left -= cnt[c];
      Cafter[c] = static_cast<int>(C);
    }
  }
  const int in1 = static_cast<int>(n1);
  const double cutmass = kPmfCut * (in1 + 1.0);
  auto rowfn = [&](int c, int s, Row &R) {
    hyper_row(R, cnt[c], leftc[c], in1 - s, 0, cnt[c], kPmfCut);
    R.lo += s;
    R.hi += s;
  };
  auto tfn = [&](int c, int j) { return term(j, Cafter[c], static_cast<std::size_t>(c)); };
  // product form: Y_c ~ Bin(c_c, theta), theta = n_1 / N; w_c(j) = P(Bin(R_c, theta) = n_1 - j)
  // / P(Bin(N, theta) = n_1), R_c = the pooled counts after c
  const double th = dn1 / static_cast<double>(N), tq = dn2 / static_cast<double>(N);
  const double pn1 = dbinom_raw(dn1, static_cast<double>(N), th, tq);
  FftLaw law;
  law.nmax = in1;
  law.center.resize(k);
  for (std::size_t c = 0; c < k; ++c) law.center[c] = dn1 * Cafter[c] / static_cast<double>(N);
  law.kernel = [&](int c, int xx) { return dbinom_raw(xx, cnt[c], th, tq); };
  law.weight = [&](int c, int j) {
    const double R = static_cast<double>(N - (c < 0 ? 0 : Cafter[c]));
    return dbinom_raw(dn1 - j, R, th, tq) / pn1;
  };
  law.outside = [&](int c, int s, int a, int b) { return hyper_outside(cnt[c], leftc[c], in1 - s, a, b); };
  return sum_bounds(static_cast<int>(k) - 1, wt, grid, cutmass, rowfn, tfn, method, work, &law, fft,
                    max_seconds);
}

// ---------------------------------------------------------------- Watson U^2

// Smallest integer lam <= maxlam with lam * t_c an integer for all c, or 0.
inline int lattice_scale(const std::vector<double> &t, int maxlam = 2000) {
  for (int lam = 1; lam <= maxlam; ++lam) {
    bool ok = true;
    for (double v : t) {
      double s = lam * v;
      if (!(std::fabs(s - std::nearbyint(s)) < 1e-9)) {
        ok = false;
        break;
      }
    }
    if (ok) return lam;
  }
  return 0;
}

// Certified bounds for P(U^2 >= u), X ~ Mult(n, p) (dp.watson1_bounds).
//
// Rounding: each step adds row_rel and gam_n(fan-in + 1) to the relative error of the masses
// (as grid_bounds); lost is a compensated sum. dl: time limit (TimeLimit).
inline std::pair<double, double> watson1_bounds(double u, const std::vector<double> &p, int n,
                                                double cells, std::int64_t &work,
                                                const Deadline *dl = nullptr) {
  const double nsd = 6.0;
  const int k = static_cast<int>(p.size());
  std::vector<double> P = cumsum(p), r = chain_ratios(p), t(k);
  for (int i = 0; i < k; ++i) t[i] = (p[i] + p[(i + 1) % k]) / 2;
  const double v = n * u * (1 - kRtol);
  if (!(v > 0)) return {1.0, 1.0};
  auto sd_of = [&](int last) {  // sd of sum_{j<=last} t_j Z_j
    double m1 = 0, m2 = 0;
    for (int i = 0; i < k; ++i) {
      const double T = i <= last ? np_sum(&t[i], last + 1 - i) : 0.0;  // t[i:last+1].sum()
      m1 += p[i] * T;
      m2 += p[i] * (T * T);
    }
    return std::sqrt(std::max(n * (m2 - m1 * m1), 0.0));
  };
  double sd = 0;
  for (int c = 0; c + 1 < k; ++c) sd = std::max(sd, sd_of(c));
  const double sd_fin = sd_of(k - 2);
  const double Ac = std::max(nsd * sd, 1.0);
  const double Bc = v + (5 * sd_fin) * (5 * sd_fin) + 1.0;
  const int srange = std::min(n + 1, static_cast<int>(2 * nsd * std::sqrt(n / 4.0) + 3));
  const double per_cells = cells / srange;
  const int lam = lattice_scale(std::vector<double>(t.begin(), t.end() - 1));
  int GA;
  double hA;
  bool exactA;
  if (lam > 0 && 2 * Ac * lam + 3 <= per_cells / 200) {
    hA = 1.0 / lam;
    GA = static_cast<int>(std::ceil(2 * Ac * lam)) + 3;
    exactA = true;
  } else {
    GA = std::max(50, static_cast<int>(std::sqrt(per_cells / 2)));
    hA = 2 * Ac / GA;
    exactA = false;
  }
  const int GB = std::max(100, static_cast<int>(per_cells / GA));
  const double hB = Bc / GB;
  // B cells 0..GB-1, then the overflow cell GB, then zero padding
  const std::size_t W = pad8(static_cast<std::size_t>(GB) + 1);
  const std::size_t per = static_cast<std::size_t>(GA) * W;
  double off = 0.0;
  int base = static_cast<int>(std::floor(-Ac / hA));

  // states: rows of GA x W cells, with the A range [alo, ahi], the last used B index bhi
  // (< GB), the mass, and the sum of each A row
  std::vector<int> src{0}, alo{-base}, ahi{-base}, bhi{0};
  std::vector<double> mass{1.0}, V(per, 0.0), arsum(GA, 0.0);
  V[static_cast<std::size_t>(-base) * W] = 1.0;
  arsum[-base] = 1.0;
  CSum lost;
  double rel = 0.0;
  int m = 0;
  std::vector<Row> rows;
  std::vector<double> acc(kJB * W, 0.0);
  std::vector<Contrib> cur;
  std::vector<std::vector<Contrib>> blks;
  std::vector<long long> pos;
  const double cutmass = kPmfCut * (n + 1.0);
  for (int c = 0; c + 1 < k; ++c) {
    check_time(dl, "watson_test");
    const std::size_t nr = src.size();
    rows.resize(nr);
    int jlo = INT_MAX, jhi = INT_MIN, widest = 0;
    double rcells = 0;
    std::size_t fanin = 1;
    for (std::size_t i = 0; i < nr; ++i) {
      binom_row(rows[i], n - src[i], r[c], 0, n - src[i], kPmfCut);
      rows[i].lo += src[i];
      rows[i].hi += src[i];
      lost.add(cutmass * mass[i]);
      if (rows[i].lo <= rows[i].hi) {
        jlo = std::min(jlo, rows[i].lo);
        jhi = std::max(jhi, rows[i].hi);
        widest = std::max(widest, rows[i].hi - rows[i].lo + 1);
        rcells += rows[i].hi - rows[i].lo + 1;
      }
      if (rcells > kMaxRowCells)
        throw MemoryLimit("watson_test: the transition rows of a step need more than 400 MB "
                          "(n too large for the memory limit)");
    }
    // shifts of A and B for each destination
    int base_new = base;
    double off_new = off;
    if (exactA) {
      off_new = off - t[c] * n * P[c];
      base_new = static_cast<int>(std::floor((-Ac - off_new) / hA));
    }
    struct Dest {
      int j;
      long long qa, qb;
      std::vector<std::pair<std::size_t, double>> in;  // (source row, weight)
    };
    std::vector<Dest> dests;
    for (int j = jlo; j <= jhi; ++j) {
      Dest D;
      D.j = j;
      double incoming = 0;
      for (std::size_t i = 0; i < nr; ++i) {
        const Row &R = rows[i];
        if (j < R.lo || j > R.hi) continue;
        double w = R.f[j - R.lo];
        double wm = w * mass[i];
        if (wm < kSkip) {
          lost.add(wm);
          continue;
        }
        D.in.emplace_back(i, w);
        incoming += wm;
      }
      if (D.in.empty()) continue;
      fanin = std::max(fanin, D.in.size());
      const double Z = j - n * P[c];
      double qa = exactA ? std::nearbyint((lam * t[c]) * j) - (base_new - base)
                         : std::nearbyint(t[c] * Z / hA);
      double qb = std::nearbyint(t[c] * (Z * Z) / hB);
      // whole row out of the A range, or below `drop` (the new row would be removed)
      if (!(std::fabs(qa) < GA) || !(incoming > kDrop)) {
        lost.add(incoming);
        continue;
      }
      D.qa = static_cast<long long>(qa);
      D.qb = qb >= GB ? GB : static_cast<long long>(qb);
      dests.push_back(std::move(D));
    }
    off = off_new;
    base = base_new;
    ++m;
    rel += row_rel(widest) + gam_n(static_cast<double>(fanin) + 1.0);
    const std::size_t nd = dests.size();
    std::vector<double> nV(nd * per, 0.0);
    // sources of the destinations db .. db + kJB - 1, with one weight per destination
    pos.assign(nr, -1);
    blks.assign((nd + kJB - 1) / kJB, std::vector<Contrib>());
    for (std::size_t db = 0; db < nd; db += kJB) {
      std::vector<Contrib> &blk = blks[db / kJB];
      const int T = static_cast<int>(std::min<std::size_t>(kJB, nd - db));
      for (int tt = 0; tt < T; ++tt)
        for (const auto &iw : dests[db + tt].in) {
          if (pos[iw.first] < 0) {
            pos[iw.first] = static_cast<long long>(blk.size());
            blk.push_back(Contrib{iw.first, 0, bhi[iw.first], {0, 0, 0, 0}});
          }
          blk[pos[iw.first]].w[tt] = iw.second;
        }
      for (const Contrib &e : blk) pos[e.row] = -1;
    }
    // A rows outer: the cells of one A row of all states stay in cache for all destinations
    for (int ar = 0; ar < GA; ++ar) {
      for (std::size_t db = 0; db < nd; db += kJB) {
        const std::vector<Contrib> &blk = blks[db / kJB];
        const int T = static_cast<int>(std::min<std::size_t>(kJB, nd - db));
        cur.clear();
        int bmax = -1;
        for (const Contrib &e : blk)
          if (ar >= alo[e.row] && ar <= ahi[e.row]) {
            cur.push_back(e);
            bmax = std::max(bmax, bhi[e.row]);
          }
        bool live[kJB] = {false, false, false, false};
        for (int tt = 0; tt < T; ++tt) {
          const long long dar = ar + dests[db + tt].qa;
          if (dar < 0 || dar >= GA) {  // A out of range: mass lost
            for (const Contrib &e : cur) lost.add(e.w[tt] * arsum[e.row * GA + ar]);
          } else {
            live[tt] = true;
          }
        }
        if (cur.empty() || !(live[0] || live[1] || live[2] || live[3])) continue;
        const int g1 = static_cast<int>(pad8(static_cast<std::size_t>(bmax) + 1));
        const std::size_t aoff = static_cast<std::size_t>(ar) * W;
        block_kernel(V.data() + aoff, per, cur, 0, g1, acc.data(), W);
        work += static_cast<std::int64_t>(cur.size()) * g1;
        for (int tt = 0; tt < T; ++tt) {
          if (!live[tt]) continue;
          const Dest &D = dests[db + tt];
          const double *a = &acc[tt * W];
          double ov = 0;  // overflow cell
          for (const Contrib &e : cur) ov = std::fma(e.w[tt], V[e.row * per + aoff + GB], ov);
          double *out = &nV[(db + tt) * per + static_cast<std::size_t>(ar + D.qa) * W];
          const long long b = D.qb;
          out[GB] = ov;
          if (b >= GB) {
            out[GB] += sum_range(a, bmax + 1);
          } else if (b > 0) {
            const int lastb = static_cast<int>(std::min<long long>(bmax, GB - 1 - b));
            for (int g = 0; g <= lastb; ++g) out[g + b] = a[g];
            if (bmax >= GB - b) {
              int h0 = static_cast<int>(GB - b);
              out[GB] += sum_range(a + h0, bmax - h0 + 1);
            }
          } else {
            for (int g = 0; g <= bmax; ++g) out[g] = a[g];
          }
        }
      }
    }
    // new states: masses, ranges; remove those below `drop`
    std::vector<int> nsrc, nalo, nahi, nbhi;
    std::vector<double> nmass, narsum;
    std::size_t kept = 0;
    for (std::size_t d = 0; d < nd; ++d) {
      const double *row = &nV[d * per];
      double tot = 0;
      int a0 = GA, a1 = -1, b1 = 0;
      std::vector<double> rs(GA, 0.0);
      for (int ar = 0; ar < GA; ++ar) {
        const double *x = row + static_cast<std::size_t>(ar) * W;
        double s = sum_range(x, W);
        rs[ar] = s;
        if (s != 0) {
          a0 = std::min(a0, ar);
          a1 = std::max(a1, ar);
          for (int b = GB - 1; b > b1; --b)
            if (x[b] != 0) {
              b1 = b;
              break;
            }
        }
        tot += s;
      }
      if (tot > kDrop && a1 >= 0) {
        if (kept != d)
          std::copy(nV.begin() + d * per, nV.begin() + (d + 1) * per, nV.begin() + kept * per);
        ++kept;
        nsrc.push_back(dests[d].j);
        nalo.push_back(a0);
        nahi.push_back(a1);
        nbhi.push_back(b1);
        nmass.push_back(tot);
        narsum.insert(narsum.end(), rs.begin(), rs.end());
      } else {
        lost.add(tot);
      }
    }
    nV.resize(kept * per);
    nV.shrink_to_fit();
    std::swap(V, nV);
    src.swap(nsrc);
    alo.swap(nalo);
    ahi.swap(nahi);
    bhi.swap(nbhi);
    mass.swap(nmass);
    arsum.swap(narsum);
    if (src.empty()) break;
  }
  // final classification
  const double eA = exactA ? 0.0 : m * hA / 2;
  const double eB = m * hB / 2;
  std::vector<double> Wt(per, 0.0);
  for (std::size_t i = 0; i < src.size(); ++i)
    for (std::size_t e = 0; e < per; ++e) Wt[e] += V[i * per + e];
  CSum lo, unc;
  for (int g = 0; g < GA; ++g) {
    const double Ag = (g + base) * hA + off;
    const double Alo = Ag - eA, Ahi = Ag + eA;
    const double A2max = std::max(Alo * Alo, Ahi * Ahi);
    const double A2min = (Alo <= 0 && Ahi >= 0) ? 0.0 : std::min(Alo * Alo, Ahi * Ahi);
    const double *x = &Wt[static_cast<std::size_t>(g) * W];
    for (int b = 0; b < GB; ++b) {
      if (x[b] == 0) continue;
      const double Bg = b * hB;
      const bool sure = (Bg - eB - A2max) >= v;
      const bool never = (Bg + eB - A2min) < v;
      if (sure) lo.add(x[b]);
      else if (!never) unc.add(x[b]);
    }
    if ((Bc - eB - A2max) >= v) lo.add(x[GB]);
    else unc.add(x[GB]);
  }
  rel += gam_n(static_cast<double>(src.size()) + 1.0);  // the sum Wt over the states
  const double e = lo.val(), all = e + unc.val() + lost.val();
  return {std::min(1.0, e * (1 - rel)), std::min(1.0, all * (1 + rel))};
}

// ---------------------------------------------------------------- Watson U^2: lists of points

// x rounded to 44 bits (0 below 1e-12): two values with the same key differ by less than
// 2^-43 of their size.  edge = +1 / -1 when x is in the upper / lower quarter of its cell
// (the same value with another rounding can be in the next cell).
inline std::int64_t point_key(double x, int &edge) {
  edge = 0;
  if (!(std::fabs(x) >= 1e-12)) return 0;
  std::uint64_t u;
  std::memcpy(&u, &x, sizeof u);
  const std::uint64_t low = u & 0xFF;
  edge = (low >= 0x40 && low < 0x80) ? 1 : ((low >= 0x80 && low < 0xC0) ? -1 : 0);
  return static_cast<std::int64_t>((u + 0x80) >> 8);
}

// P(U^2 >= u), X ~ Mult(n, p), with no grid: each state of the chain keeps the points
// (A, B) of the paths that reach it, with their mass; a step adds the terms of the new
// state to all points, and equal points are united (a hash on the two values rounded to
// 44 bits, far below the tolerance of ties).  The last step builds no list.  Returns
// false when a step has more than max_points points or the work is above max_work: the
// cost is that of a list of the outcomes, unless many paths have the same (A, B) (a
// lattice: uniform p).  Else lo <= p <= hi, hi - lo = mass removed by the cuts.
// brown = true: Brown's U_d^2 (brown_stat): the term -p_c D_c^2 / 6 of a cell depends on
// the step (D_c = O_c - n p_c, O_c = destination - source), and the last cell
// (D = n - destination - n p_{k-1}) adds its own at the last step; U_d^2 >= u when
// B - A^2 >= n (u - C0).
inline bool watson1_lists(double u, const std::vector<double> &p, int n, std::size_t max_points,
                          std::int64_t max_work, double &lo, double &hi, std::int64_t &work,
                          bool brown = false, const Deadline *dl = nullptr,
                          double *rel_out = nullptr) {
  const int k = static_cast<int>(p.size());
  std::vector<double> P = cumsum(p), r = chain_ratios(p), t(k);
  for (int i = 0; i < k; ++i) t[i] = (p[i] + p[(i + 1) % k]) / 2;
  const double v = brown ? n * (u * (1 - kRtol) - brown_c0(p)) : n * u * (1 - kRtol);
  if (!(v > 0)) {
    lo = hi = 1.0;
    return true;
  }
  // state i: source src[i], points off[i] .. off[i + 1] - 1 of (PA, PB, PM)
  std::vector<int> src{0}, nsrc;
  std::vector<std::size_t> off{0, 1}, noff;
  std::vector<double> PA{0.0}, PB{0.0}, PM{1.0}, mass{1.0}, nPA, nPB, nPM, nmass;
  std::vector<std::int64_t> ka, kb;     // keys of the points of the destination
  std::vector<std::uint32_t> table;     // open addressing: index + 1 of a point, 0 = empty
  std::vector<Row> rows;
  std::vector<std::pair<std::size_t, double>> in;
  CSum tail, lost;
  double rel = 0;
  const double cutmass = kPmfCut * (n + 1.0);
  const std::int64_t work0 = work;
  const int steps = k - 1;
  for (int c = 0; c < steps && !src.empty(); ++c) {
    const std::size_t nr = src.size();
    const bool last = c + 1 == steps;
    rows.resize(nr);
    int jlo = INT_MAX, jhi = INT_MIN, widest = 0;
    double rcells = 0;
    std::size_t fanin = 1;
    for (std::size_t i = 0; i < nr; ++i) {
      binom_row(rows[i], n - src[i], r[c], 0, n - src[i], kPmfCut);
      rows[i].lo += src[i];
      rows[i].hi += src[i];
      lost.add(cutmass * mass[i]);
      if (rows[i].lo <= rows[i].hi) {
        jlo = std::min(jlo, rows[i].lo);
        jhi = std::max(jhi, rows[i].hi);
        widest = std::max(widest, rows[i].hi - rows[i].lo + 1);
        rcells += rows[i].hi - rows[i].lo + 1;
      }
      if (rcells > kMaxRowCells) return false;
    }
    nsrc.clear(); noff.assign(1, 0); nPA.clear(); nPB.clear(); nPM.clear(); nmass.clear();
    for (int j = jlo; j <= jhi; ++j) {
      if (dl && dl->passed()) return false;
      in.clear();
      std::size_t T = 0;
      for (std::size_t i = 0; i < nr; ++i) {
        const Row &R = rows[i];
        if (j < R.lo || j > R.hi) continue;
        const double w = R.f[j - R.lo], wm = w * mass[i];
        if (wm < kSkip) {
          lost.add(wm);
          continue;
        }
        in.emplace_back(i, w);
        T += off[i + 1] - off[i];
      }
      if (in.empty()) continue;
      fanin = std::max(fanin, in.size());
      work += static_cast<std::int64_t>(T);
      if (work - work0 > max_work) return false;
      const double Z = j - n * P[c], da = t[c] * Z, db = t[c] * (Z * Z);
      // Brown: the term of cell c for the step from source i (and of the last cell)
      const auto dbi = [&](std::size_t i) {
        if (!brown) return db;
        const double D = (j - src[i]) - n * p[c];
        double v2 = db - p[c] * D * D / 6;
        if (last) {
          const double Dl = (n - j) - n * p[k - 1];
          v2 -= p[k - 1] * Dl * Dl / 6;
        }
        return v2;
      };
      if (last) {  // the statistic of each point
        for (const auto &iw : in) {
          const double dbs = dbi(iw.first);
          for (std::size_t e = off[iw.first]; e < off[iw.first + 1]; ++e) {
            const double a = PA[e] + da, b = PB[e] + dbs;
            if (b - a * a >= v) tail.add(iw.second * PM[e]);
          }
        }
        continue;
      }
      if (T > 0x7FFFFFF0u) return false;
      std::size_t cap = 16;
      while (cap < 2 * T) cap *= 2;
      table.assign(cap, 0);
      const std::size_t base = nPA.size(), mask = cap - 1;
      ka.clear();
      kb.clear();
      const auto slot = [&](std::int64_t xa, std::int64_t xb) {  // slot of the key, or the empty slot for it
        // the keys of a lattice end with many zero bits: mix all bits (splitmix64)
        std::uint64_t h = static_cast<std::uint64_t>(xa) * 0x9E3779B97F4A7C15ull;
        h ^= static_cast<std::uint64_t>(xb) + (h >> 31);
        h = (h ^ (h >> 30)) * 0xBF58476D1CE4E5B9ull;
        h = (h ^ (h >> 27)) * 0x94D049BB133111EBull;
        h ^= h >> 31;
        std::size_t q = static_cast<std::size_t>(h) & mask;
        while (table[q] != 0 && (ka[table[q] - 1] != xa || kb[table[q] - 1] != xb)) q = (q + 1) & mask;
        return q;
      };
      for (const auto &iw : in) {
        const double w = iw.second, dbs = dbi(iw.first);
        for (std::size_t e = off[iw.first]; e < off[iw.first + 1]; ++e) {
          const double a = PA[e] + da, b = PB[e] + dbs;
          int ea, eb;
          const std::int64_t xa = point_key(a, ea), xb = point_key(b, eb);
          std::size_t q = slot(xa, xb);
          if (table[q] == 0 && (ea != 0 || eb != 0)) {
            // the same point with another rounding: in the next cell
            std::size_t q2 = q;
            if (ea != 0) q2 = slot(xa + ea, xb);
            if (table[q2] == 0 && eb != 0) q2 = slot(xa, xb + eb);
            if (table[q2] == 0 && ea != 0 && eb != 0) q2 = slot(xa + ea, xb + eb);
            if (table[q2] != 0) q = q2;
          }
          if (table[q] != 0) {
            nPM[base + table[q] - 1] += w * PM[e];
          } else {
            ka.push_back(xa);
            kb.push_back(xb);
            table[q] = static_cast<std::uint32_t>(ka.size());
            nPA.push_back(a);
            nPB.push_back(b);
            nPM.push_back(w * PM[e]);
          }
        }
      }
      // remove the points below kSkip
      std::size_t o = base;
      double m = 0;
      for (std::size_t e = base; e < nPA.size(); ++e) {
        if (nPM[e] < kSkip) {
          lost.add(nPM[e]);
          continue;
        }
        nPA[o] = nPA[e];
        nPB[o] = nPB[e];
        nPM[o] = nPM[e];
        m += nPM[e];
        ++o;
      }
      if (!(m > kDrop)) {
        lost.add(m);
        o = base;
      }
      nPA.resize(o);
      nPB.resize(o);
      nPM.resize(o);
      if (o > base) {
        nsrc.push_back(j);
        noff.push_back(o);
        nmass.push_back(m);
      }
      if (o > max_points) return false;
    }
    rel += row_rel(widest) + gam_n(static_cast<double>(fanin) + 1.0);
    if (last) break;
    src.swap(nsrc); off.swap(noff); PA.swap(nPA); PB.swap(nPB); PM.swap(nPM); mass.swap(nmass);
  }
  if (steps == 0) tail.add(brown && v <= 0 ? 1.0 : 0.0);  // k = 1: U^2 = 0
  if (rel_out) *rel_out = rel;
  lo = std::min(1.0, tail.val());
  hi = std::min(1.0, tail.val() + lost.val());
  return true;
}

// ---------------------------------------------------------------- boxes

// A polynomial with nonzero coefficients f[d - lo], d in [lo, lo + f.size() - 1].
struct Poly {
  int lo = 0;
  std::vector<double> f;
};

inline Poly poly_from_row(Row &&row) {
  Poly q;
  if (row.lo > row.hi) return q;
  std::size_t a = 0, b = row.f.size();
  while (a < b && row.f[a] == 0) ++a;
  while (b > a && row.f[b - 1] == 0) --b;
  q.lo = row.lo + static_cast<int>(a);
  q.f.assign(row.f.begin() + a, row.f.begin() + b);
  return q;
}

// Coefficient n of the product of the polynomials (dp._trunc_conv).  Only the
// coefficients that can still reach degree n are computed.
inline double trunc_conv(const std::vector<Poly> &fs, int n, std::int64_t &work) {
  const std::size_t m = fs.size();
  for (const Poly &q : fs)
    if (q.f.empty()) return 0.0;
  std::vector<long long> sufLo(m + 1, 0), sufHi(m + 1, 0);
  for (std::size_t i = m; i-- > 0;) {
    sufLo[i] = sufLo[i + 1] + fs[i].lo;
    sufHi[i] = sufHi[i + 1] + fs[i].lo + static_cast<long long>(fs[i].f.size()) - 1;
  }
  std::vector<double> acc{1.0}, nacc, rev;
  long long alo = 0;
  for (std::size_t i = 0; i < m; ++i) {
    const Poly &q = fs[i];
    const long long flo = q.lo, fhi = q.lo + static_cast<long long>(q.f.size()) - 1;
    const long long ahi = alo + static_cast<long long>(acc.size()) - 1;
    const long long nlo = std::max(alo + flo, n - sufHi[i + 1]);
    const long long nhi = std::min(ahi + fhi, n - sufLo[i + 1]);
    if (nlo > nhi) return 0.0;
    rev.assign(q.f.rbegin(), q.f.rend());  // rev[t] = f at degree fhi - t
    nacc.assign(static_cast<std::size_t>(nhi - nlo + 1), 0.0);
    for (long long d = nlo; d <= nhi; ++d) {
      const long long l0 = std::max(flo, d - ahi), l1 = std::min(fhi, d - alo);
      if (l0 > l1) continue;
      // sum_{l = l1 down to l0} acc[d - l - alo] * f[l]
      nacc[d - nlo] = dot(&acc[d - l1 - alo], &rev[fhi - l1], static_cast<std::size_t>(l1 - l0 + 1));
      work += l1 - l0 + 1;
    }
    acc.swap(nacc);
    alo = nlo;
  }
  const long long idx = n - alo;
  return (idx >= 0 && idx < static_cast<long long>(acc.size())) ? acc[idx] : 0.0;
}

}  // namespace detail_ordered

// ============================================================================ public API
//
// All return the method "dp". max_seconds: 0 or infinite for no limit.
// A category with p = 0 and a positive count: the outcome is impossible under the null,
// and the p-value is 0 (as for the multinomial tests).

namespace detail_ordered {
inline bool impossible(const std::vector<int> &x, const std::vector<double> &q) {
  for (std::size_t i = 0; i < x.size(); ++i)
    if (q[i] == 0 && x[i] > 0) return true;
  return false;
}
constexpr const char *kImpossible = "a category with p = 0 has a positive count";
inline std::string ks_note(const KsP &r) {
  char buf[96];
  std::snprintf(buf, sizeof buf, "transitions with a probability below %.0e left out", r.cut);
  return buf;
}
}  // namespace detail_ordered

// Discrete Kolmogorov-Smirnov of multinomial counts, exact P(D >= d_obs), X ~ Mult(n, p).
inline TestResult ks_counts(const std::vector<int> &x, const std::vector<double> &p,
                            double max_seconds = 0) {
  namespace d = detail_ordered;
  check_max_seconds(max_seconds);
  const int n = d::total(x, "ks_test");
  const std::vector<double> q = d::normalized(p, x.size(), "ks_test");
  const double D = d::ks_stat(x, q);
  if (d::impossible(x, q)) return exact_result(D, 0.0, 0, "trivial", d::kImpossible);
  std::int64_t work = 0;
  const Deadline dl(max_seconds);
  const Deadline *pdl = dl.active ? &dl : nullptr;
  const d::KsP r = d::ks_pvalue(
      [&](double cut) { return d::ks1_run(D, q, n, cut, work, pdl); },
      d::ks_rel(static_cast<int>(x.size()) - 1, n), work);
  if (r.exact) return exact_result(D, r.hi, work, "dp");
  return bounds_result(D, r.lo, r.hi, work, "dp", d::ks_note(r));
}

// Discrete KS of a 2 x k table (rows x and y), exact, conditional on the column totals.
inline TestResult ks_table(const std::vector<int> &x, const std::vector<int> &y,
                           double max_seconds = 0) {
  namespace d = detail_ordered;
  check_max_seconds(max_seconds);
  if (x.size() != y.size()) throw std::invalid_argument("ks_test: x and y differ in length");
  const int n1 = d::total(x, "ks_test"), n2 = d::total(y, "ks_test");
  if (static_cast<long long>(n1) + n2 > INT_MAX / 4)
    throw std::invalid_argument("ks_test: total count too large");
  std::int64_t work = 0;
  const Deadline dl(max_seconds);
  const Deadline *pdl = dl.active ? &dl : nullptr;
  const d::KsP r = d::ks_pvalue([&](double cut) { return d::ks2_run(x, y, cut, work, pdl); },
                                d::ks_rel(static_cast<int>(x.size()) - 1, n1), work);
  const double D = d::ks2_stat(x, y);
  if (r.exact) return exact_result(D, r.hi, work, "dp");
  return bounds_result(D, r.lo, r.hi, work, "dp", d::ks_note(r));
}

// Cramer-von Mises (stat = "cvm") or Anderson-Darling ("ad") of multinomial counts, of
// Choulakian, Lockhart and Stephens (1994), with the weights t_c = (p_c + p_{c+1}) / 2 ("t")
// or p_c ("p").  method "auto" or "dp": each state of the chain keeps the list of the values
// of its partial sum; the p-value is exact when no state has more than `grid` values.  Else
// the partial sums are rounded down to `grid` steps from there on: certified bounds.
// "binning" ("grid": the old name): rounded from the start.  The width of the bounds
// decreases as 1 / grid.
inline TestResult cvm_counts(const std::vector<int> &x, const std::vector<double> &p,
                             const std::string &stat = "cvm", const std::string &weights = "t",
                             int grid = 2000, const std::string &method = "auto",
                             double max_seconds = 0) {
  namespace d = detail_ordered;
  if (stat != "cvm" && stat != "ad")
    throw std::invalid_argument("cvm_test: stat must be 'cvm' or 'ad'");
  if (weights != "t" && weights != "p")
    throw std::invalid_argument("cvm_test: weights must be 't' or 'p'");
  if (grid < 1) throw std::invalid_argument("cvm_test: grid must be >= 1");
  d::binning_only(method, "cvm_test");
  check_max_seconds(max_seconds);
  const int n = d::total(x, "cvm_test");
  const std::vector<double> q = d::normalized(p, x.size(), "cvm_test");
  if (d::impossible(x, q)) return exact_result(HUGE_VAL, 0.0, 0, "trivial", d::kImpossible);
  const std::vector<double> a = d::cls_weights(q, stat, weights);
  const double w = d::quad_stat(x, q, a);
  std::int64_t work = 0;
  const d::SumBounds b = d::cvm1_bounds(w, q, a, n, grid, method, work, -1, max_seconds);
  return b.exact ? exact_result(w, b.hi, work, "dp")
                 : bounds_result(w, b.lo, b.hi, work, "dp", b.note);
}

// Cramer-von Mises of a 2 x k table, with ties, conditional on the column totals.  Exact or
// certified bounds, as cvm_counts.
inline TestResult cvm_table(const std::vector<int> &x, const std::vector<int> &y,
                            int grid = 2000, const std::string &method = "auto",
                            double max_seconds = 0) {
  namespace d = detail_ordered;
  if (x.size() != y.size()) throw std::invalid_argument("cvm_test: x and y differ in length");
  if (grid < 1) throw std::invalid_argument("cvm_test: grid must be >= 1");
  d::binning_only(method, "cvm_test");
  check_max_seconds(max_seconds);
  const int n1 = d::total(x, "cvm_test"), n2 = d::total(y, "cvm_test");
  if (static_cast<long long>(n1) + n2 > INT_MAX / 4)
    throw std::invalid_argument("cvm_test: total count too large");
  double w = 0;
  std::int64_t work = 0;
  const d::SumBounds b = d::cvm2_bounds(x, y, grid, method, w, work, -1, max_seconds);
  return b.exact ? exact_result(w, b.hi, work, "dp")
                 : bounds_result(w, b.lo, b.hi, work, "dp", b.note);
}

// Watson U^2 of Choulakian et al. (1994), multinomial counts.  method "auto" or "dp": each
// state keeps the pairs (A, B) of its paths (watson1_lists); the p-value is exact, at about
// the cost of a list of the outcomes (less when many paths have the same pair: uniform p).
// Above cells / 1.6 pairs in one step (about 60 bytes each), 20 * cells operations or half of
// max_seconds, the grid is used: certified bounds.  `cells` is the number of grid cells of
// the states (memory: about 55 bytes x cells, measured: 0.55 GB for the default 1e7).
// "binning": the grid from the start.
// variant "brown": Brown's (1994) U_d^2 for grouped data (brown_stat). The lists give
// the exact p-value; the grid gives only an upper bound: U_d^2 = U^2 - sum p_j D_j^2 /
// (6 n) + C0 <= U^2 + C0, so P(U_d^2 >= u) <= P(U^2 >= u - C0) (p_lower = 0).
inline TestResult watson_counts(const std::vector<int> &x, const std::vector<double> &p,
                                double cells = 1e7, const std::string &method = "auto",
                                const std::string &variant = "choulakian",
                                double max_seconds = 0) {
  namespace d = detail_ordered;
  if (!(cells >= 1e3) || !std::isfinite(cells))
    throw std::invalid_argument("watson_test: cells must be >= 1000");
  const bool grid_only = d::binning_only(method, "watson_test");
  if (variant != "choulakian" && variant != "brown")
    throw std::invalid_argument("watson_test: variant must be 'choulakian' or 'brown'");
  check_max_seconds(max_seconds);
  const bool brown = variant == "brown";
  const int n = d::total(x, "watson_test");
  const std::vector<double> q = d::normalized(p, x.size(), "watson_test");
  const double u = brown ? d::brown_stat(x, q) : d::watson_stat(x, q);
  if (d::impossible(x, q)) return exact_result(u, 0.0, 0, "trivial", d::kImpossible);
  std::int64_t work = 0;
  const Deadline dl(max_seconds), half(0.5 * max_seconds);
  const Deadline *pdl = dl.active ? &dl : nullptr;
  const std::string grid_note = "binning with " + std::to_string(static_cast<long long>(cells)) + " cells";
  if (!grid_only) {
    double lo = 0, hi = 1, rel = 0;
    const double pts = std::min(cells / 1.6, 4e9), ops = std::min(20 * cells, 4e18);
    if (d::watson1_lists(u, q, n, static_cast<std::size_t>(pts), static_cast<std::int64_t>(ops),
                         lo, hi, work, brown, half.active ? &half : nullptr, &rel)) {
      if (hi - lo <= 1e-12 * lo) return exact_result(u, hi, work, "dp");
      return bounds_result(u, std::min(1.0, lo * (1 - rel)), std::min(1.0, hi * (1 + rel)), work,
                           "dp", "cuts");
    }
  }
  if (brown) {
    // P(U_d^2 >= u) <= P(U^2 >= u - C0); the ties of U^2 at u - C0 are in the tail
    const double u2 = u * (1 - d::kRtol) - d::brown_c0(q);
    if (!(u2 > 0)) return bounds_result(u, 0.0, 1.0, work, "dp", "upper bound from U^2");
    auto b = d::watson1_bounds(u2 * (1 - 2 * d::kRtol), q, n, cells, work, pdl);
    return bounds_result(u, 0.0, b.second, work, "dp", "upper bound from U^2; " + grid_note);
  }
  auto b = d::watson1_bounds(u, q, n, cells, work, pdl);
  return bounds_result(u, b.first, b.second, work, "dp", grid_note);
}

// P(X_i <= b_i for all i), X ~ Mult(n, p) (Levin 1981).
inline double box_multinomial(const std::vector<int> &b, const std::vector<double> &p, int n) {
  namespace d = detail_ordered;
  if (b.empty()) throw std::invalid_argument("box_multinomial: empty b");
  if (n < 0) throw std::invalid_argument("box_multinomial: n must be >= 0");
  const std::vector<double> q = d::normalized(p, b.size(), "box_multinomial");
  std::vector<d::Poly> fs;
  for (std::size_t i = 0; i < b.size(); ++i) {
    const int bi = std::min(b[i], n);
    if (bi < 0) return 0.0;
    d::Row row;
    d::pois_row(row, n * q[i], 0, bi, d::kPmfCut);
    fs.push_back(d::poly_from_row(std::move(row)));
  }
  std::int64_t work = 0;
  return d::trunc_conv(fs, n, work) / d::dpois_raw(n, n);
}

// P(X_i <= b_i for all i), X multivariate hypergeometric: K_i items of color i, n draws.
inline double box_hypergeometric(const std::vector<int> &b, const std::vector<int> &K, int n) {
  namespace d = detail_ordered;
  if (b.empty() || b.size() != K.size())
    throw std::invalid_argument("box_hypergeometric: b and K must have the same nonzero length");
  long long N = 0;
  for (int v : K) {
    if (v < 0) throw std::invalid_argument("box_hypergeometric: K must be >= 0");
    N += v;
  }
  if (N > INT_MAX / 4) throw std::invalid_argument("box_hypergeometric: N too large");
  if (n < 0 || n > N) throw std::invalid_argument("box_hypergeometric: need 0 <= n <= sum(K)");
  if (N == 0) return 1.0;
  const double q = static_cast<double>(n) / static_cast<double>(N);
  std::vector<d::Poly> fs;
  for (std::size_t i = 0; i < b.size(); ++i) {
    const int bi = std::min(std::min(b[i], K[i]), n);
    if (bi < 0) return 0.0;
    d::Row row;
    d::binom_row(row, K[i], q, 0, bi, d::kPmfCut);
    fs.push_back(d::poly_from_row(std::move(row)));
  }
  std::int64_t work = 0;
  return d::trunc_conv(fs, n, work) / d::dbinom_raw(n, static_cast<double>(N), q, 1.0 - q);
}

// Exact family-wise p-value of the largest z_i = |X_i / n - p_i| / sqrt(p_i (1 - p_i) / n)
// (with the continuity correction 1 / (2n) when it is smaller than |X_i / n - p_i|):
// P(max_i z_i >= z_obs) = 1 - P(z_i < z_obs for all i), by Levin's convolution.
inline TestResult maxz_counts(const std::vector<int> &x, const std::vector<double> &p,
                               bool continuity = true) {
  namespace d = detail_ordered;
  const int n = d::total(x, "maxz_counts");
  const std::vector<double> q = d::normalized(p, x.size(), "maxz_counts");
  for (double v : q)
    if (!(v > 0 && v < 1)) throw std::invalid_argument("maxz_counts: need 0 < p_i < 1");
  const double nn = n;
  double tmax = 0;
  for (std::size_t i = 0; i < x.size(); ++i)
    tmax = std::max(tmax, d::zstat(x[i], q[i], nn, continuity));
  const double thr = tmax * (1 - d::kRtol);
  std::vector<d::Poly> fs;
  for (std::size_t i = 0; i < x.size(); ++i) {
    d::Row row;
    d::pois_row(row, n * q[i], 0, n, d::kPmfCut);
    for (int j = row.lo; j <= row.hi; ++j)
      if (!(d::zstat(j, q[i], nn, continuity) < thr)) row.f[j - row.lo] = 0.0;
    fs.push_back(d::poly_from_row(std::move(row)));
  }
  std::int64_t work = 0;
  const double box = d::trunc_conv(fs, n, work) / d::dpois_raw(n, n);
  const double pv = std::min(1.0, std::max(0.0, 1.0 - box));
  return exact_result(tmax, pv, work, "levin");
}

}  // namespace exactcounts

#if defined(__clang__)
#pragma float_control(pop)
#elif defined(__GNUC__)
#pragma GCC pop_options
#endif
