// Barnard and Boschloo unconditional exact tests for 2 x 2 tables
// (header-only, C++17). Port of prototypes/unconditional/fast_unconditional.py.
//
// Table layout as scipy.stats.barnard_exact / boschloo_exact: the two
// columns are the two samples (sizes n1 = t[0][0] + t[1][0],
// n2 = t[0][1] + t[1][1]); x1 = t[0][0], x2 = t[0][1].
//
// For each x1 the rejection set in x2 is one or two intervals
// (x2 <= a[x1] or x2 >= b[x1]), because the statistic is monotone in x2.
// Thus P(pi) = sum_x1 b(x1; n1, pi) [F2(a) + S2(b)] costs O(n1 + n2) per pi.
// The p-value is max over pi in [0, 1] of P(pi): grid (uniform + Chebyshev
// points, ends included, symmetric) then golden-section refinement of the
// best local maxima to 1e-10 in pi.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "result.hpp"

namespace exactcounts {
namespace detail_unconditional {

constexpr double kNegInf = -std::numeric_limits<double>::infinity();
constexpr double kLn2Pi = 1.8378770664093454835606594728112;

// Rejection set: row x1 rejects x2 <= a[x1] (a = -1: none) or
// x2 >= b[x1] (b = n2 + 1: none). If all == true, the whole sample space.
struct RejectionSet {
  int n1 = 0, n2 = 0;
  bool all = false;
  std::vector<int> a, b;
  bool contains(int x1, int x2) const {
    return all || x2 <= a[x1] || x2 >= b[x1];
  }
};

// Wald statistic with the same floating-point operations as SciPy
// (no FMA contraction: one operation per statement).
inline double wald(int x1, int x2, int n1, int n2, bool pooled) {
#ifdef __clang__
#pragma STDC FP_CONTRACT OFF
#endif
  const double p1 = double(x1) / double(n1);
  const double p2 = double(x2) / double(n2);
  if (p1 == p2) return 0.0;
  double v;
  if (pooled) {
    const double p = double(x1 + x2) / double(n1 + n2);
    const double q = 1.0 - p;
    const double pq = p * q;
    const double r1 = 1.0 / double(n1);
    const double r2 = 1.0 / double(n2);
    const double s = r1 + r2;
    v = pq * s;
  } else {
    const double q1 = 1.0 - p1;
    double t1 = p1 * q1;
    t1 = t1 / double(n1);
    const double q2 = 1.0 - p2;
    double t2 = p2 * q2;
    t2 = t2 / double(n2);
    v = t1 + t2;
  }
  const double d = p1 - p2;
  const double sd = std::sqrt(v);
  return d / sd;
}

// pred is T..T F..F on [0, n]: last true index, or -1.
template <class Pred>
inline int last_true(Pred pred, int n) {
  int lo = 0, hi = n + 1;  // answer + 1 in [lo, hi]
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (pred(mid)) lo = mid + 1; else hi = mid;
  }
  return lo - 1;
}

// pred is F..F T..T on [0, n]: first true index, or n + 1.
template <class Pred>
inline int first_true(Pred pred, int n) {
  int lo = 0, hi = n + 1;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (pred(mid)) hi = mid; else lo = mid + 1;
  }
  return lo;
}

// ---- Loader's saddle-point binomial / hypergeometric densities (log) ----

// stirlerr(n) = log(n!) - log(sqrt(2 pi n) (n/e)^n), n integer >= 1.
inline double stirlerr(double n) {
  static constexpr double tab[16] = {
      0.0,
      0.08106146679532725821967, 0.04134069595540929409382,
      0.02767792568499833914878, 0.02079067210376509311152,
      0.01664469118982119216319, 0.01387612882307074799874,
      0.01189670994589177009505, 0.01041126526197209649747,
      0.00925546218271273291772, 0.00833056343336287125646,
      0.00757367548795184079497, 0.00694284010720952986566,
      0.00640899418800420706843, 0.00595137011275884773562,
      0.00555473355196280137103};
  const double S0 = 1.0 / 12, S1 = 1.0 / 360, S2 = 1.0 / 1260,
               S3 = 1.0 / 1680, S4 = 1.0 / 1188;
  if (n <= 15.0) return tab[int(n)];
  const double nn = n * n;
  if (n > 500) return (S0 - S1 / nn) / n;
  if (n > 80) return (S0 - (S1 - S2 / nn) / nn) / n;
  if (n > 35) return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
  return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
}

// bd0(x, np) = x log(x / np) + np - x, computed without cancellation.
inline double bd0(double x, double np) {
  if (std::fabs(x - np) < 0.1 * (x + np)) {
    double v = (x - np) / (x + np);
    double s = (x - np) * v;
    if (std::fabs(s) < std::numeric_limits<double>::min()) return s;
    double ej = 2 * x * v;
    v = v * v;
    for (int j = 1; j < 1000; ++j) {
      ej *= v;
      double s1 = s + ej / (2 * j + 1);
      if (s1 == s) return s1;
      s = s1;
    }
  }
  return x * std::log(x / np) + np - x;
}

// log of the binomial pmf at x for (n, p), q = 1 - p.
inline double log_dbinom_raw(double x, double n, double p, double q) {
  if (x < 0 || x > n) return kNegInf;
  if (p == 0) return x == 0 ? 0.0 : kNegInf;
  if (q == 0) return x == n ? 0.0 : kNegInf;
  if (x == 0) {
    if (n == 0) return 0.0;
    return p < 0.1 ? -bd0(n, n * q) - n * p : n * std::log(q);
  }
  if (x == n) return q < 0.1 ? -bd0(n, n * p) - n * q : n * std::log(p);
  const double lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) -
                    bd0(x, n * p) - bd0(n - x, n * q);
  const double lf = kLn2Pi + std::log(x) + std::log1p(-x / n);
  return lc - 0.5 * lf;
}

// log P(X = x), X ~ hypergeometric: N items, K successes, n draws.
inline double log_dhyper(double x, double N, double K, double n) {
  if (x < 0 || x > K || n - x > N - K || x > n) return kNegInf;
  const double p = n / N, q = (N - n) / N;
  return log_dbinom_raw(x, K, p, q) + log_dbinom_raw(n - x, N - K, p, q) -
         log_dbinom_raw(n, N, p, q);
}

// log P(X <= x) for the same distribution (relative error ~1e-15 * steps).
inline double log_phyper(long long x, long long N, long long K, long long n) {
  const long long lo = std::max(0LL, n - (N - K)), hi = std::min(K, n);
  if (x < lo) return kNegInf;
  if (x >= hi) return 0.0;
  const long long mode = (n + 1) * (K + 1) / (N + 2);
  if (x <= mode) {  // terms decrease going down from x
    double s = 1.0, t = 1.0;
    for (long long j = x; j > lo; --j) {
      t *= double(j) * double(N - K - n + j) /
           (double(K - j + 1) * double(n - j + 1));
      s += t;
      if (t < s * 1e-17) break;
    }
    return log_dhyper(double(x), double(N), double(K), double(n)) +
           std::log(s);
  }
  double s = 1.0, t = 1.0;  // upper tail from x + 1, terms decrease
  for (long long j = x + 1; j < hi; ++j) {
    t *= double(K - j) * double(n - j) /
         (double(j + 1) * double(N - K - n + j + 1));
    s += t;
    if (t < s * 1e-17) break;
  }
  const double lsf =
      log_dhyper(double(x + 1), double(N), double(K), double(n)) +
      std::log(s);
  return std::log1p(-std::exp(lsf));
}

// ---- Rejection sets ----

inline RejectionSet empty_set(int n1, int n2) {
  RejectionSet R;
  R.n1 = n1;
  R.n2 = n2;
  R.a.assign(n1 + 1, -1);
  R.b.assign(n1 + 1, n2 + 1);
  return R;
}

// Barnard: W(x1, x2) is non-increasing in x2 for each x1.
inline RejectionSet barnard_set(int n1, int n2, int t00, int t01,
                                const std::string& alt, bool pooled,
                                double* stat) {
  RejectionSet R = empty_set(n1, n2);
  const double w0 = wald(t00, t01, n1, n2, pooled);
  *stat = w0;
  for (int x1 = 0; x1 <= n1; ++x1) {
    auto W = [&](int x2) { return wald(x1, x2, n1, n2, pooled); };
    if (alt == "greater") {
      R.a[x1] = last_true([&](int x2) { return W(x2) >= w0; }, n2);
    } else if (alt == "less") {
      R.b[x1] = first_true([&](int x2) { return W(x2) <= w0; }, n2);
    } else {
      const double c = std::fabs(w0);
      if (c == 0) {
        R.all = true;
        return R;
      }
      R.a[x1] = last_true([&](int x2) { return W(x2) >= c; }, n2);
      R.b[x1] = first_true([&](int x2) { return W(x2) <= -c; }, n2);
    }
  }
  return R;
}

// Fisher one-sided p-value as SciPy computes it (log scale).
// less: P(X1 <= x1 | x1 + x2), decreasing in x2.
// greater: P(X2 <= x2 | x1 + x2), increasing in x2.
inline double log_fisher(int x1, int x2, int n1, int n2, bool less) {
  const long long N = (long long)n1 + n2, K = (long long)x1 + x2;
  return less ? log_phyper(x1, N, K, n1) : log_phyper(x2, N, K, n2);
}

// Boschloo one-sided ("less" or "greater"); SciPy rule
// p(x1, x2) <= p_obs * (1 + 1e-13).
inline RejectionSet boschloo_set(int n1, int n2, int t00, int t01, bool less,
                                 double* log_stat) {
  RejectionSet R = empty_set(n1, n2);
  const double lf0 = log_fisher(t00, t01, n1, n2, less);
  *log_stat = lf0;
  const double thr = lf0 + std::log1p(1e-13);
  for (int x1 = 0; x1 <= n1; ++x1) {
    auto in = [&](int x2) { return log_fisher(x1, x2, n1, n2, less) <= thr; };
    if (less) R.b[x1] = first_true(in, n2);
    else R.a[x1] = last_true(in, n2);
  }
  return R;
}

// ---- P(pi) evaluation, O(n1 + n2) ----

inline std::vector<double> log_comb(int n) {
  std::vector<double> lc(n + 1);
  const double g = std::lgamma(double(n) + 1);
  for (int k = 0; k <= n; ++k)
    lc[k] = g - std::lgamma(double(k) + 1) - std::lgamma(double(n - k) + 1);
  return lc;
}

class Evaluator {
 public:
  explicit Evaluator(const RejectionSet& R)
      : R_(R), lc1_(log_comb(R.n1)), lc2_(log_comb(R.n2)),
        w1_(R.n1 + 1), f2_(R.n2 + 1), F_(R.n2 + 2), S_(R.n2 + 2) {}

  std::int64_t evaluations() const { return count_; }

  // log P(pi) = log sum over the rejection set of b(x1; n1, pi) b(x2; n2, pi).
  double operator()(double pi) {
    ++count_;
    const int n1 = R_.n1, n2 = R_.n2;
    if (pi <= 0) return R_.contains(0, 0) ? 0.0 : kNegInf;
    if (pi >= 1) return R_.contains(n1, n2) ? 0.0 : kNegInf;
    const double lp = std::log(pi), lq = std::log1p(-pi);
    const double m1 = weights(lc1_, n1, lp, lq, w1_);
    const double m2 = weights(lc2_, n2, lp, lq, f2_);
    // F[j] = sum_{x2 < j} f2, S[j] = sum_{x2 >= j} f2 (compensated sums,
    // each tail summed from its own end for relative accuracy).
    double s = 0, c = 0;
    F_[0] = 0;
    for (int j = 0; j <= n2; ++j) {
      neumaier(s, c, f2_[j]);
      F_[j + 1] = s + c;
    }
    s = 0;
    c = 0;
    S_[n2 + 1] = 0;
    for (int j = n2; j >= 0; --j) {
      neumaier(s, c, f2_[j]);
      S_[j] = s + c;
    }
    const double total2 = F_[n2 + 1];
    double sum = 0;
    c = 0;
    for (int x1 = 0; x1 <= n1; ++x1) {
      double row;
      if (R_.all) {
        row = total2;
      } else {
        const int a = R_.a[x1], b = R_.b[x1];
        row = (a >= 0 ? F_[a + 1] : 0.0) + (b <= n2 ? S_[b] : 0.0);
      }
      if (row > 0) neumaier(sum, c, w1_[x1] * row);
    }
    sum += c;
    if (!(sum > 0)) return kNegInf;
    return m1 + m2 + std::log(sum);
  }

 private:
  static void neumaier(double& s, double& c, double x) {
    const double t = s + x;
    if (std::fabs(s) >= std::fabs(x)) c += (s - t) + x;
    else c += (x - t) + s;
    s = t;
  }
  // w[k] = exp(l[k] - max l), l[k] = lc[k] + k lp + (n - k) lq; returns max.
  static double weights(const std::vector<double>& lc, int n, double lp,
                        double lq, std::vector<double>& w) {
    double m = kNegInf;
    for (int k = 0; k <= n; ++k) {
      w[k] = lc[k] + k * lp + (n - k) * lq;
      m = std::max(m, w[k]);
    }
    for (int k = 0; k <= n; ++k) w[k] = std::exp(w[k] - m);
    return m;
  }

  const RejectionSet& R_;
  std::vector<double> lc1_, lc2_, w1_, f2_, F_, S_;
  std::int64_t count_ = 0;
};

// Golden-section maximization of f on [lo, hi] to width tol.
template <class F>
inline std::pair<double, double> golden_max(F& f, double lo, double hi,
                                            double tol) {
  const double r = 0.6180339887498948482;
  double x1 = hi - r * (hi - lo), x2 = lo + r * (hi - lo);
  double f1 = f(x1), f2 = f(x2);
  while (hi - lo > tol) {
    if (f1 >= f2) {
      hi = x2;
      x2 = x1;
      f2 = f1;
      x1 = hi - r * (hi - lo);
      f1 = f(x1);
    } else {
      lo = x1;
      x1 = x2;
      f1 = f2;
      x2 = lo + r * (hi - lo);
      f2 = f(x2);
    }
  }
  return f1 >= f2 ? std::make_pair(x1, f1) : std::make_pair(x2, f2);
}

// max over pi in [0, 1] of log P(pi). Grid of M uniform and M Chebyshev-
// Lobatto points (symmetric, ends included, M = max(4n, 4 sqrt(n1 + n2), 64)),
// then golden-section on the brackets of the best 12 grid local maxima (for
// equal samples and a two-sided test, P is symmetric: these are 6 different
// ones. With 6, the maximum was missed for some large tables:
// experiments/bench/unconditional_ablation).
inline double maximize_log_p(Evaluator& f, int n1, int n2, int n,
                             double* argmax = nullptr) {
  const int M = std::max({4 * n, 64,
                          int(std::ceil(4 * std::sqrt(double(n1 + n2))))});
  const double PI = 3.14159265358979323846;
  std::vector<double> x;
  x.reserve(2 * M + 2);
  for (int i = 0; i <= M; ++i) {
    x.push_back(double(i) / M);
    x.push_back(0.5 * (1 - std::cos(PI * i / M)));
  }
  std::sort(x.begin(), x.end());
  std::vector<double> xs;
  for (double v : x)
    if (xs.empty() || v - xs.back() > 1e-14) xs.push_back(v);
  xs.front() = 0.0;
  xs.back() = 1.0;
  const int G = int(xs.size());
  std::vector<double> g(G);
  for (int i = 0; i < G; ++i) g[i] = f(xs[i]);

  std::vector<int> peaks;
  for (int i = 0; i < G; ++i) {
    if (g[i] == kNegInf) continue;
    if ((i == 0 || g[i] >= g[i - 1]) && (i == G - 1 || g[i] >= g[i + 1]))
      peaks.push_back(i);
  }
  std::sort(peaks.begin(), peaks.end(),
            [&](int i, int j) { return g[i] > g[j]; });
  double best = kNegInf, best_x = 0.5;
  for (int i = 0; i < G; ++i)
    if (g[i] > best) { best = g[i]; best_x = xs[i]; }
  const int K = std::min<int>(12, int(peaks.size()));
  for (int k = 0; k < K; ++k) {
    const int i = peaks[k];
    const double lo = xs[std::max(0, i - 1)], hi = xs[std::min(G - 1, i + 1)];
    auto r = golden_max(f, lo, hi, 1e-10);
    if (r.second > best) { best = r.second; best_x = r.first; }
  }
  if (argmax) *argmax = best_x;
  return best;
}

inline void check_table(const std::vector<std::vector<int>>& t, int n) {
  if (n <= 0) throw std::invalid_argument("n must be strictly positive");
  if (t.size() != 2 || t[0].size() != 2 || t[1].size() != 2)
    throw std::invalid_argument("table must be 2 x 2");
  for (const auto& r : t)
    for (int v : r)
      if (v < 0) throw std::invalid_argument("table values must be >= 0");
}

inline void check_alternative(const std::string& alt) {
  if (alt != "two-sided" && alt != "less" && alt != "greater")
    throw std::invalid_argument(
        "alternative must be 'two-sided', 'less' or 'greater'");
}

inline TestResult maximize_set(const RejectionSet& R, double stat, int n,
                               const std::string& method) {
  Evaluator f(R);
  const double lp = maximize_log_p(f, R.n1, R.n2, n);
  const double p = std::min(1.0, std::max(0.0, std::exp(lp)));
  return exact_result(stat, p, f.evaluations(), method);
}

}  // namespace detail_unconditional

// Barnard's unconditional exact test (Wald statistic, pooled or unpooled
// variance), as scipy.stats.barnard_exact. Columns are the two samples.
inline TestResult barnard(const std::vector<std::vector<int>>& table,
                          const std::string& alternative = "two-sided",
                          bool pooled = true, int n = 32) {
  namespace d = detail_unconditional;
  d::check_table(table, n);
  d::check_alternative(alternative);
  const int n1 = table[0][0] + table[1][0], n2 = table[0][1] + table[1][1];
  if (n1 == 0 || n2 == 0)
    return exact_result(std::numeric_limits<double>::quiet_NaN(), 1.0, 0,
                        "barnard");
  double stat = 0;
  const d::RejectionSet R = d::barnard_set(n1, n2, table[0][0], table[0][1],
                                           alternative, pooled, &stat);
  return d::maximize_set(R, stat, n, "barnard");
}

// Boschloo's unconditional exact test (Fisher one-sided p-value as the
// statistic), as scipy.stats.boschloo_exact. Two-sided: twice the smaller
// one-sided p-value (statistic of that side).
inline TestResult boschloo(const std::vector<std::vector<int>>& table,
                           const std::string& alternative = "two-sided",
                           int n = 32) {
  namespace d = detail_unconditional;
  d::check_table(table, n);
  d::check_alternative(alternative);
  const int n1 = table[0][0] + table[1][0], n2 = table[0][1] + table[1][1];
  if (n1 == 0 || n2 == 0) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    return exact_result(nan, nan, 0, "boschloo");
  }
  if (alternative == "two-sided") {
    TestResult rl = boschloo(table, "less", n);
    TestResult rg = boschloo(table, "greater", n);
    TestResult r = rl.pvalue < rg.pvalue ? rl : rg;
    return exact_result(r.statistic, std::min(1.0, 2 * r.pvalue),
                        rl.work + rg.work, "boschloo");
  }
  double lstat = 0;
  const d::RejectionSet R = d::boschloo_set(
      n1, n2, table[0][0], table[0][1], alternative == "less", &lstat);
  return d::maximize_set(R, std::exp(lstat), n, "boschloo");
}

}  // namespace exactcounts
