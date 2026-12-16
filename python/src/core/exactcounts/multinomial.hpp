// multinomial.hpp: exact p-values, distribution, critical values and power
// of separable convex test statistics of the multinomial distribution
// (Pearson X^2, log-likelihood ratio G, Cressie-Read, probability), by
// binomial row sums ("rows") and meet in the middle ("mitm"), and certified
// bounds for large n by a chain over the cells ("chain"). Part of the
// header-only library exactcounts (Python package `exactcounts`, R package
// `ExactCounts`).
//
// Method: the paper in paper/ of this repository.
// The branch and bound of Bejerano, Friedman and Tishby (2004) is included
// as a reference method for the benchmarks.
//
// Copyright (c) 2026 Louis Abraham. MIT license.

#pragma once

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "ordered.hpp"
#include "tail_update.hpp"

#ifdef _MSC_VER
#define FM_NOINLINE __declspec(noinline)
#define FM_ALWAYS_INLINE __forceinline
#define FM_LIKELY(x) (x)
#define FM_UNLIKELY(x) (x)
#else
#define FM_NOINLINE __attribute__((noinline))
#define FM_ALWAYS_INLINE inline __attribute__((always_inline))
#define FM_LIKELY(x) __builtin_expect(!!(x), 1)
#define FM_UNLIKELY(x) __builtin_expect(!!(x), 0)
#endif

namespace exactcounts {
namespace multinomial {

// ─── Cached log tables ───────────────────────────────────────────

// Probabilities are computed in the form of Loader (2000), as in R's
// dbinom: with m_i = n p_i,
//   log P(X = x) = h(n) - sum_i h(x_i) - sum_i bd0(x_i, m_i),
// h(s) = log(s!) - s log s + s = log(2 pi s)/2 + stirlerr(s) (h(0) = 0),
// bd0(x, m) = x log(x/m) + m - x. All terms are small, so the result has
// an absolute error of a few ulp; the difference of log-factorials of size
// n log n had an error of about ulp(log n!) (2.5e-12 at n = 3200). The form
// also normalizes p: it gives Mult(n, p / sum p) exactly.
static inline double stirlerr(int s) {
  static const double table[16] = {
      0.0, 0.08106146679532726, 0.0413406959554093, 0.02767792568499834,
      0.020790672103765093, 0.016644691189821193, 0.013876128823070748,
      0.01189670994589177, 0.010411265261972096, 0.009255462182712733,
      0.00833056343336287, 0.007573675487951841, 0.00694284010720953,
      0.006408994188004207, 0.0059513701127588475, 0.005554733551962801};
  if (s <= 15)
    return table[s];
  const double S0 = 1.0 / 12, S1 = 1.0 / 360, S2 = 1.0 / 1260,
               S3 = 1.0 / 1680, S4 = 1.0 / 1188;
  const double x = s, xx = x * x;
  if (s > 500)
    return (S0 - S1 / xx) / x;
  if (s > 80)
    return (S0 - (S1 - S2 / xx) / xx) / x;
  if (s > 35)
    return (S0 - (S1 - (S2 - S3 / xx) / xx) / xx) / x;
  return (S0 - (S1 - (S2 - (S3 - S4 / xx) / xx) / xx) / xx) / x;
}

// x log(x/m) + m - x, without cancellation when x is close to m.
static inline double bd0(double x, double m) {
  if (x == 0.0)
    return m;
  const double d = x - m;
  if (std::abs(d) < 0.1 * (x + m)) {
    double v = d / (x + m);
    double s = d * v;
    double ej = 2.0 * x * v;
    v *= v;
    for (int j = 1; j < 1000; ++j) {
      ej *= v;
      const double s1 = s + ej / (2 * j + 1);
      if (s1 == s)
        return s1;
      s = s1;
    }
    return s;
  }
  return x * std::log(x / m) + m - x;
}

// Below this p-value, 1 - P(S) loses relative precision (its absolute
// error is a few 1e-16): the tail P(T >= t) is then summed directly.
constexpr double kTailSwitch = 1e-3;
constexpr int kRowsTailMaxK = 4;  // tail by rows for k <= 4, by listing above

// P(Bin(M, w) < e) and P(Bin(M, w) > e), summed from the boundary
// outward by ratios of consecutive terms (one exp), until the rest is below
// 1e-17 of the sum: full relative precision for small tails. hs: h(s).
static inline double binom_lpmf(int M, int y, double w, const double *hs) {
  return hs[M] - hs[y] - hs[M - y] - bd0(y, M * w) - bd0(M - y, M * (1.0 - w));
}
static double binom_lower(int M, double w, int e, const double *hs) {
  if (e <= 0)
    return 0.0;
  if (e > M)
    return 1.0;
  int y = e - 1;
  double t = std::exp(binom_lpmf(M, y, w, hs)), acc = t;
  const double down = (1.0 - w) / w;
  for (; y > 0; --y) {
    const double r = static_cast<double>(y) / (M - y + 1) * down;
    t *= r;
    acc += t;
    if (r < 1.0 && t * r < (1.0 - r) * acc * 1e-17)
      break;
  }
  return acc;
}
static double binom_upper(int M, double w, int e, const double *hs) {
  if (e >= M)
    return 0.0;
  if (e < 0)
    return 1.0;
  int y = e + 1;
  double t = std::exp(binom_lpmf(M, y, w, hs)), acc = t;
  const double up = w / (1.0 - w);
  for (; y < M; ++y) {
    const double r = static_cast<double>(M - y) / (y + 1) * up;
    t *= r;
    acc += t;
    if (r < 1.0 && t * r < (1.0 - r) * acc * 1e-17)
      break;
  }
  return acc;
}

// Binomial law for TailTracker (tail_update.hpp): Y_m ~ Bin(m, w).
struct BinomLaw {
  double w = 0.5;
  // q1 = 1 - w (exact), odds = w / q1 and the inverses
  detail_tails::DD q1{0.5, 0.0}, q1i{2.0, 0.0}, odds{1.0, 0.0}, oddsi{1.0, 0.0};
  const double *hs = nullptr;
  void init(double w_, const double *hs_) {
    using namespace detail_tails;
    w = w_;
    q1 = two_sum(1.0, -w_);
    q1i = div(DD{1.0, 0.0}, q1);
    odds = div(DD{w_, 0.0}, q1);
    oddsi = div(q1, w_);
    hs = hs_;
  }
  int lo(int) const { return 0; }
  int hi(int m) const { return m; }
  static double ratio_eps() { return 0.0; }
  detail_tails::Ratio h(int, int) const { return {{w, 0.0}, 1.0}; }
  detail_tails::Ratio ry(int m, int y) const { return {detail_tails::mul(odds, double(m - y)), y + 1.0}; }
  detail_tails::Ratio ryi(int m, int y) const { return {detail_tails::mul(oddsi, y + 1.0), double(m - y)}; }
  detail_tails::Ratio rm(int m, int y) const { return {detail_tails::mul(q1, m + 1.0), m + 1.0 - y}; }
  detail_tails::Ratio rmi(int m, int y) const { return {detail_tails::mul(q1i, m + 1.0 - y), m + 1.0}; }
  double lpmf(int m, int y) const { return binom_lpmf(m, y, w, hs); }
};

struct LogTables {
  int n = -1;
  std::vector<double> log_fact;
  std::vector<double> log_int;
  std::vector<double> h;  // h(s) = log(2 pi s)/2 + stirlerr(s), h(0) = 0

  void ensure(int nn) {
    if (nn == n)
      return;
    n = nn;
    log_fact.resize(nn + 1);
    log_fact[0] = 0.0;
    // lgamma for each entry: a running sum of logs adds a rounding error
    // per step (about 1e-11 relative on the probabilities at n = 3000).
    for (int i = 1; i <= nn; ++i)
      log_fact[i] = std::lgamma(i + 1.0);
    log_int.resize(nn + 1);
    log_int[0] = 0.0;
    for (int i = 1; i <= nn; ++i)
      log_int[i] = std::log(static_cast<double>(i));
    h.resize(nn + 1);
    h[0] = 0.0;
    for (int i = 1; i <= nn; ++i)
      h[i] = 0.5 * std::log(6.283185307179586 * i) + stirlerr(i);
  }
};

static LogTables &cached_tables() {
  static LogTables tables;
  return tables;
}

// ─── Time limits ────────────────────────────────────────────────────

struct ExactStop {};  // the exact search reached its deadline
struct ChainStop {};  // a run of the chain reached its deadline or memory limit

struct Deadline {
  bool active = false;
  std::chrono::steady_clock::time_point end;
  void set(double seconds) {
    active = seconds > 0.0;
    if (active)
      end = std::chrono::steady_clock::now() +
            std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                std::chrono::duration<double>(seconds));
  }
  bool passed() const {
    return active && std::chrono::steady_clock::now() > end;
  }
  double left() const {
    if (!active)
      return std::numeric_limits<double>::infinity();
    return std::chrono::duration<double>(end -
                                         std::chrono::steady_clock::now())
        .count();
  }
};

// ─── Statistics ─────────────────────────────────────────────────────
//
// A separable statistic T(x) = offset + sum_i g_i(x_i), with each g_i
// discrete convex: the probability statistic -log P(X = x), Pearson X^2,
// the log-likelihood ratio G and the Cressie-Read family.

struct PValueResult {
  double pvalue = 0.0;
  bool below_theta = false;  // stopped early: the p-value is only below theta
  int64_t outcomes = 0;      // outcomes of {T < t} (rows) or nodes (branch and bound)
  int64_t evaluations = 0;   // evaluations of the statistic and of its bounds
  // Set by pvalue(): exact = false for certified bounds (chain, theta),
  // then p_lower <= p <= p_upper and pvalue = p_upper.
  bool exact = true;
  double p_lower = 0.0, p_upper = 0.0;
  std::string method;   // method used: rows, mitm, bb, chain, chernoff
  int grid = 0;         // chain: bins of the last run
};

inline PValueResult make_pvalue(double pv, bool below, int64_t outcomes,
                                int64_t evaluations) {
  PValueResult r;
  r.pvalue = pv;
  r.below_theta = below;
  r.outcomes = outcomes;
  r.evaluations = evaluations;
  return r;
}

// Fill terms[i * (n + 1) + t] = g_i(t) and return the offset (used by the
// branch and bound). The forms match the R package ExactMultinom.
static double stat_tables(const std::string &stat, const double *p, int d,
                          int n, double lam, std::vector<double> &terms) {
  auto &tables = cached_tables();
  tables.ensure(n);
  const auto &lf = tables.log_fact;
  const auto &li = tables.log_int;
  const int len = n + 1;
  terms.resize(static_cast<size_t>(d) * len);
  const bool cr = stat == "cressie_read";
  if (stat == "prob") {
    for (int i = 0; i < d; ++i) {
      double lp = std::log(p[i]);
      for (int t = 0; t <= n; ++t)
        terms[i * len + t] = lf[t] - t * lp;
    }
    return -lf[n];
  }
  if (stat == "chisq" || (cr && lam == 1.0)) {
    for (int i = 0; i < d; ++i) {
      double m = n * p[i];
      for (int t = 0; t <= n; ++t)
        terms[i * len + t] = static_cast<double>(t) * t / m;
    }
    return -static_cast<double>(n);
  }
  if (stat == "llr" || (cr && lam == 0.0)) {
    for (int i = 0; i < d; ++i) {
      double lm = std::log(n * p[i]);
      terms[i * len] = 0.0;
      for (int t = 1; t <= n; ++t)
        terms[i * len + t] = 2.0 * t * (li[t] - lm);
    }
    return 0.0;
  }
  if (cr) {
    if (lam <= -1.0)
      throw std::runtime_error("cressie_read needs lam > -1");
    double c = 2.0 / (lam * (lam + 1.0));
    for (int i = 0; i < d; ++i) {
      double m = n * p[i];
      double mpow = std::pow(m, -lam);
      for (int t = 0; t <= n; ++t)
        terms[i * len + t] = c * std::pow(static_cast<double>(t), lam + 1.0) *
                             mpow;
    }
    return -c * n;
  }
  throw std::runtime_error(
      "stat must be one of prob, chisq, llr, cressie_read");
}

// The terms g_i(t) of stat_tables(), one at a time (same formulas, same
// values), for the rows method, which reads them only in a window of width
// O(sqrt n).
struct StatTerms {
  enum Kind { PROB, CHISQ, LLR, CR } kind = CHISQ;
  std::vector<double> coef;  // log p_i, n p_i, log(n p_i) or (n p_i)^-lam
  double cr_c = 0.0, cr_e = 0.0, offset = 0.0;
  const double *lf = nullptr, *li = nullptr;

  void init(const std::string &stat, const double *p, int d, int n,
            double lam) {
    auto &tables = cached_tables();
    tables.ensure(n);
    lf = tables.log_fact.data();
    li = tables.log_int.data();
    coef.resize(d);
    const bool cr = stat == "cressie_read";
    if (stat == "prob") {
      kind = PROB;
      for (int i = 0; i < d; ++i)
        coef[i] = std::log(p[i]);
      offset = -lf[n];
    } else if (stat == "chisq" || (cr && lam == 1.0)) {
      kind = CHISQ;
      for (int i = 0; i < d; ++i)
        coef[i] = n * p[i];
      offset = -static_cast<double>(n);
    } else if (stat == "llr" || (cr && lam == 0.0)) {
      kind = LLR;
      for (int i = 0; i < d; ++i)
        coef[i] = std::log(n * p[i]);
      offset = 0.0;
    } else if (cr) {
      if (lam <= -1.0)
        throw std::runtime_error("cressie_read needs lam > -1");
      kind = CR;
      cr_c = 2.0 / (lam * (lam + 1.0));
      cr_e = lam + 1.0;
      for (int i = 0; i < d; ++i)
        coef[i] = std::pow(n * p[i], -lam);
      offset = -cr_c * n;
    } else {
      throw std::runtime_error(
          "stat must be one of prob, chisq, llr, cressie_read");
    }
  }

  double operator()(int i, int t) const {
    switch (kind) {
    case PROB:
      return lf[t] - t * coef[i];
    case CHISQ:
      return static_cast<double>(t) * t / coef[i];
    case LLR:
      return t > 0 ? 2.0 * t * (li[t] - coef[i]) : 0.0;
    default:
      return cr_c * std::pow(static_cast<double>(t), cr_e) * coef[i];
    }
  }
};

static std::vector<double> stabilize_probs(const std::vector<double> &p_raw);

// ─── Rows of the sublevel set ───────────────────────────────────────
//
// Order the categories by decreasing p. Let F_c(m) be the minimum of
// g_0(x_0) + ... + g_c(x_c) over x_0 + ... + x_c = m: the infimal
// convolution of convex sequences, so it is convex. For fixed
// x_{d-1}, ..., x_{c+1} with M units left, phi(x_c) = g_c(x_c) +
// F_{c-1}(M - x_c) is convex, so the values of x_c that can still reach
// T < t form an interval around the minimizer of phi. Nested loops over these
// intervals visit exactly the rows (x_2, ..., x_{d-1}) of {T < t}; the part
// of a row in the set is an interval of x_1, whose probability is a binomial
// range.

// ─── Binomial ranges ────────────────────────────────────────────────
//
// P(lo <= Y <= hi) for Y ~ Binom(M, q), for many M. A range follows from the
// range of the previous row (M +- 1, ends moved a little) in O(1 + moves)
// terms (step()); otherwise it is summed by ratio updates outward from its
// largest term, and the sum stops when the rest is below 1e-17 of it (the
// pmf is log-concave). When the terms summed for one M reach the size of its
// table (the e^-60 window of the mode), a table of cumulative sums is built,
// and later ranges of that M cost two reads.

struct BinomRanges {
  double q = 0.5, lq = 0.0, l1q = 0.0, up = 1.0, down = 1.0;
  const double *lf = nullptr, *hs = nullptr;
  struct Table {
    int a;
    std::vector<double> L, R;  // cumulative sums from the left and right
  };
  // slot[M - slot_lo]: index of the table of M if >= 0; else -1 - w, where
  // w is the number of terms summed for M without a table. The table of M
  // is built when w reaches its size: at most twice the cost of the better
  // choice made in advance. The window of M grows on demand.
  std::vector<int> slot;
  int slot_lo = 0;
  std::vector<Table> tabs;
  std::vector<double> tmp_up, tmp_dn;
  // Last range computed for a first use: cR = P(clo <= Y <= chi), Y ~
  // Bin(cM, q). The next row has M = cM +- 1 and ends that moved a little,
  // so its range follows in O(1 + moves) (see step()).
  bool cur_ok = false;
  int cM = 0, clo = 0, chi = 0;
  double cR = 0.0, pl = 0.0, ph = 0.0;

  void init(double q_, const double *lf_, const double *hs_, int n) {
    q = q_;
    lf = lf_;
    hs = hs_;
    lq = std::log(q);
    l1q = std::log1p(-q);
    up = q / (1.0 - q);
    down = (1.0 - q) / q;
    (void)n;
    slot.clear();
    slot_lo = 0;
    tabs.clear();
    cur_ok = false;
  }
  int &slot_of(int M) {
    const size_t k = static_cast<size_t>(static_cast<unsigned>(M - slot_lo));
    if (FM_LIKELY(k < slot.size()))
      return slot[k];
    const int sz = static_cast<int>(slot.size());
    int lo, hi;
    if (sz == 0) {
      lo = M - 64;
      hi = M + 64;
    } else {
      const int ext = std::max(64, sz);
      lo = slot_lo;
      hi = slot_lo + sz - 1;
      if (M < lo)
        lo = std::min(M, lo - ext);
      else
        hi = std::max(M, hi + ext);
    }
    lo = std::max(lo, 0);
    std::vector<int> ns(hi - lo + 1, -1);
    for (int i = 0; i < sz; ++i)
      ns[slot_lo + i - lo] = slot[i];
    slot.swap(ns);
    slot_lo = lo;
    return slot[M - lo];
  }
  double pmf(int M, int y) const {
    return (y < 0 || y > M) ? 0.0 : std::exp(lpmf(M, y));
  }
  // pmf(M2, e2) from v = pmf(M, e) with |M2 - M| + |e2 - e| = 1, by the
  // ratio of the two terms (no exp, no log-factorials: the ratios lose
  // nothing), or by exp when v is 0 or about to underflow.
  double next_pmf(int M, int e, double v, int M2, int e2) const {
    if (e2 < 0 || e2 > M2)
      return 0.0;
    if (e < 0 || e > M || !(v > 1e-250))
      return pmf(M2, e2);
    if (M2 == M + 1)
      return v * (M + 1) * (1.0 - q) / (M + 1 - e);
    if (M2 == M - 1)
      return v * (M - e) / (M * (1.0 - q));
    if (e2 == e + 1)
      return v * (M - e) / (e + 1) * up;
    return v * e / (M - e + 1) * down;
  }
  // P(lo <= Y <= hi) for Bin(M, q) from the last range, with
  // P(Bin(m+1) <= e) = P(Bin(m) <= e) - q P(Bin(m) = e), then one term per
  // unit that an end moves. Returns false if the update would cost more
  // than a new sum. The pmf at the two ends (pl at clo - 1, ph at chi)
  // follows by ratios.
  bool step(int M, int lo, int hi, double &R) {
    if (!cur_ok || (M != cM + 1 && M != cM - 1))
      return false;
    const int moves = std::abs(lo - clo) + std::abs(hi - chi);
    if (moves > hi - lo + 8)
      return false;
    terms = moves + 2;
    R = cR;
    double nl = next_pmf(cM, clo - 1, pl, M, clo - 1);
    double nh = next_pmf(cM, chi, ph, M, chi);
    if (M == cM + 1)
      R += q * (pl - ph);
    else
      R += q * (nh - nl);
    int e = chi;
    for (; e < hi; ++e) {
      nh = next_pmf(M, e, nh, M, e + 1);
      R += nh;
    }
    for (; e > hi; --e) {
      R -= nh;
      nh = next_pmf(M, e, nh, M, e - 1);
    }
    e = clo - 1;  // nl = pmf(M, e)
    for (; e > lo - 1; --e) {
      R += nl;
      nl = next_pmf(M, e, nl, M, e - 1);
    }
    for (; e < lo - 1; ++e) {
      nl = next_pmf(M, e, nl, M, e + 1);
      R -= nl;
    }
    pl = nl;
    ph = nh;
    return true;
  }
  // Loader's form (see LogTables)
  double lpmf(int M, int y) const {
    return hs[M] - hs[y] - hs[M - y] - bd0(y, M * q) - bd0(M - y, M * (1.0 - q));
  }
  int mode(int M) const {
    int m = static_cast<int>((M + 1) * q);
    return m > M ? M : m;
  }

  int build(int M) {
    // terms from the mode by ratios (one exp), down to e^-60 of the mode
    const int m0 = mode(M);
    const double v0 = std::exp(lpmf(M, m0)), floor = v0 * 8.75651076269652e-27;
    std::vector<double> &upv = tmp_up, &dnv = tmp_dn;
    upv.clear();
    dnv.clear();
    double v = v0;
    for (int y = m0; y < M; ++y) {
      v *= static_cast<double>(M - y) / (y + 1) * up;
      if (!(v > floor))
        break;
      upv.push_back(v);
    }
    v = v0;
    for (int y = m0; y > 0; --y) {
      v *= static_cast<double>(y) / (M - y + 1) * down;
      if (!(v > floor))
        break;
      dnv.push_back(v);
    }
    const int a = m0 - static_cast<int>(dnv.size());
    const int w = static_cast<int>(dnv.size() + 1 + upv.size());
    Table t;
    t.a = a;
    t.L.resize(w);
    t.R.resize(w);
    for (size_t j = 0; j < dnv.size(); ++j)
      t.L[dnv.size() - 1 - j] = dnv[j];
    t.L[dnv.size()] = v0;
    for (size_t j = 0; j < upv.size(); ++j)
      t.L[dnv.size() + 1 + j] = upv[j];
    double acc = 0.0;
    for (int j = w - 1; j >= 0; --j)
      t.R[j] = (acc += t.L[j]);
    acc = 0.0;
    for (int j = 0; j < w; ++j)
      t.L[j] = (acc += t.L[j]);
    tabs.push_back(std::move(t));
    return static_cast<int>(tabs.size()) - 1;
  }

  // Uses the cumulative sum from the nearer end of the window to limit
  // cancellation.
  static double from_table(const Table &t, int lo, int hi) {
    const int a = t.a;
    const int b = a + static_cast<int>(t.L.size()) - 1;
    const int l = lo > a ? lo : a, h = hi < b ? hi : b;
    if (l > h)
      return 0.0;
    if (l - a <= b - h)
      return t.L[h - a] - (l > a ? t.L[l - 1 - a] : 0.0);
    return t.R[l - a] - (h < b ? t.R[h + 1 - a] : 0.0);
  }

  int terms = 0;  // terms summed by the last call of by_ratio or step
  double by_ratio(int M, int lo, int hi) {
    int s = mode(M);
    s = s < lo ? lo : (s > hi ? hi : s);
    const double t0 = std::exp(lpmf(M, s));
    double acc = t0, t = t0;
    const int s0 = s;
    int y = s;
    for (; y < hi; ++y) {
      const double r = static_cast<double>(M - y) / (y + 1) * up;
      t *= r;
      acc += t;
      if (r < 1.0 && t * r < (1.0 - r) * acc * 1e-17)
        break;
    }
    terms = y - s0 + 1;
    t = t0;
    for (y = s0; y > lo; --y) {
      const double r = static_cast<double>(y) / (M - y + 1) * down;
      t *= r;
      acc += t;
      if (r < 1.0 && t * r < (1.0 - r) * acc * 1e-17)
        break;
    }
    terms += s0 - y;
    return acc;
  }
  // Counts w terms for M; true when the table of M should now be built.
  bool count(int &sl, int M, int w) {
    sl -= w;
    const double sd = std::sqrt(M * q * (1.0 - q));
    return -1 - sl >= 22.0 * sd + 2.0;
  }

  // Resets the counts of terms at a new pass. Tables already built are kept.
  void forget_seen() {
    for (int &v : slot)
      if (v < 0)
        v = -1;
    cur_ok = false;
  }

  double range(int M, int lo, int hi) {
    if (lo < 0)
      lo = 0;
    if (hi > M)
      hi = M;
    if (lo > hi)
      return 0.0;
    int &sl = slot_of(M);
    if (sl < 0) {
      double R;
      if (!step(M, lo, hi, R)) {
        R = by_ratio(M, lo, hi);
        pl = pmf(M, lo - 1);
        ph = pmf(M, hi);
      }
      cur_ok = true;
      cM = M;
      clo = lo;
      chi = hi;
      cR = R;
      if (!count(sl, M, terms))
        return R < 0.0 ? 0.0 : (R > 1.0 ? 1.0 : R);
      sl = build(M);
    }
    return from_table(tabs[sl], lo, hi);
  }
};

// ─── Edge searches ──────────────────────────────────────────────────
//
// Largest y in [y0, M] with psi(y) < lim, given psi(y0) < lim and psi
// non-decreasing on [y0, M]. Gallops from the hint, then bisects.
template <typename Psi>
static int gallop_up(int y0, int M, int hint, Psi psi, double lim,
                     int64_t &evaluated) {
  int s = hint < y0 ? y0 : (hint > M ? M : hint);
  int good, bad;
  bool s_good = (s == y0);
  if (!s_good) {
    ++evaluated;
    s_good = psi(s) < lim;
  }
  if (s_good) {
    good = s;
    for (int step = 1;; step *= 2) {
      int t = good + step;
      if (t > M) {
        bad = M + 1;
        break;
      }
      ++evaluated;
      if (psi(t) < lim)
        good = t;
      else {
        bad = t;
        break;
      }
    }
  } else {
    bad = s;
    for (int step = 1;; step *= 2) {
      int t = bad - step;
      if (t <= y0) {
        good = y0;
        break;
      }
      ++evaluated;
      if (psi(t) < lim) {
        good = t;
        break;
      }
      bad = t;
    }
  }
  while (bad - good > 1) {
    int mid = good + (bad - good) / 2;
    ++evaluated;
    if (psi(mid) < lim)
      good = mid;
    else
      bad = mid;
  }
  return good;
}

// Smallest y in [lo, y0] with psi(y) < lim (psi non-increasing on [lo, y0]).
template <typename Psi>
static int gallop_down(int y0, int hint, Psi psi, double lim,
                       int64_t &evaluated, int lo = 0) {
  int s = hint < lo ? lo : (hint > y0 ? y0 : hint);
  int good, bad;
  bool s_good = (s == y0);
  if (!s_good) {
    ++evaluated;
    s_good = psi(s) < lim;
  }
  if (s_good) {
    good = s;
    for (int step = 1;; step *= 2) {
      int t = good - step;
      if (t < lo) {
        bad = lo - 1;
        break;
      }
      ++evaluated;
      if (psi(t) < lim)
        good = t;
      else {
        bad = t;
        break;
      }
    }
  } else {
    bad = s;
    for (int step = 1;; step *= 2) {
      int t = bad + step;
      if (t >= y0) {
        good = y0;
        break;
      }
      ++evaluated;
      if (psi(t) < lim) {
        good = t;
        break;
      }
      bad = t;
    }
  }
  while (good - bad > 1) {
    int mid = bad + (good - bad) / 2;
    ++evaluated;
    if (psi(mid) < lim)
      good = mid;
    else
      bad = mid;
  }
  return good;
}

// Best allocation of a sum over a group of categories, moved one unit at a
// time. Fox (1966): from a best allocation of sum m, adding the unit of
// smallest increment gives one of sum m + 1, and removing the unit of
// largest decrement gives one of sum m - 1.
struct GroupAlloc {
  const StatTerms *T = nullptr;
  int n = 0;
  std::vector<int> cat, a;
  std::vector<double> v, up, dn;  // g(a), g(a+1) - g(a), g(a) - g(a-1)
  double sum = 0.0;               // sum of v

  void set(int j, int x) {
    const int c = cat[j];
    a[j] = x;
    const double nv = (*T)(c, x);
    sum += nv - v[j];
    v[j] = nv;
    up[j] = x < n ? (*T)(c, x + 1) - nv : 1e300;
    dn[j] = x > 0 ? nv - (*T)(c, x - 1) : -1e300;
  }
  void init(const StatTerms *T_, int n_, int first, int last, const int *x) {
    T = T_;
    n = n_;
    const int k = last - first + 1;
    cat.resize(k);
    a.assign(k, 0);
    v.assign(k, 0.0);
    up.resize(k);
    dn.resize(k);
    sum = 0.0;
    for (int j = 0; j < k; ++j) {
      cat[j] = first + j;
      v[j] = (*T)(cat[j], 0);
      sum += v[j];
      set(j, x[first + j]);
    }
  }
  int best_up() const {
    int b = 0;
    for (int j = 1; j < static_cast<int>(a.size()); ++j)
      if (up[j] < up[b])
        b = j;
    return b;
  }
  int best_dn() const {
    int b = 0;
    for (int j = 1; j < static_cast<int>(a.size()); ++j)
      if (dn[j] > dn[b])
        b = j;
    return b;
  }
  void add() {
    const int j = best_up();
    set(j, a[j] + 1);
  }
  void remove() {
    const int j = best_dn();
    set(j, a[j] - 1);
  }
};

struct SublevelScan {
  int d, n;
  double offset, limit_exact, margin, theta;
  // The recursion reads g_c(t) and F_c(m) only at the counts and partial
  // sums of points of S. Before each pass, prepare() finds these ranges
  // (the windows) by walking from the minimizer x* of T, and fills the
  // tables there only: O(k^2) work per entry, O(k^2 sqrt n) in all,
  // instead of O(k n). The loops stay in the windows: outside them, no
  // point of S exists, so no read needs a check.
  StatTerms terms;  // g_c(t), categories sorted
  // GT[c * len + t] = g_c(t) for t in [glo[c], ghi[c]] and
  // FT[c * len + m] = F_c(m) = min sum_{i<=c} g_i(x_i) with sum x_i = m for
  // m in [flo[c], fhi[c]]. The arrays are not initialized: only the
  // windows are written.
  int len = 0;
  size_t cap = 0;  // size of GT and FT
  size_t rt_cap = 0;  // size of RT
  std::unique_ptr<double[]> GT, FT;
  // LGT[c * len + t] = lg(c, t), in the windows of GT; RT[m] = log-prob term
  // of the cell x_0 + x_1 = m, for m in the window of F_1.
  std::unique_ptr<double[]> LGT, RT;
  std::vector<int> glo, ghi, flo, fhi;
  std::vector<int> gflo, gfhi;  // part of GT already filled
  std::vector<int> xstar;       // a minimizer of T (sorted categories)
  double tstar = 0.0;           // sum_c g_c(xstar_c) = T(x*) - offset
  GroupAlloc wa, wb;            // buffers of the walks of prepare()
  std::vector<double> lp; // log q_c
  std::vector<double> mq; // n q_c (means of the counts)
  const double *hs = nullptr;  // h(s) of LogTables
  double m01 = 0.0;            // n (q_0 + q_1)
  std::vector<double> pr; // q_c: the masses are under Mult(n, q), q = p
                          // by default (q != p: power of the test)
  std::vector<double> p;  // sorted probabilities
  std::vector<double> P;  // P[c] = p[0] + ... + p[c]
  double mass = 0.0, mass_comp = 0.0;  // Neumaier sum: mass + mass_comp
  // Tail pass: P(T >= t) summed directly, for small p-values. Each row adds
  // its probability times the binomial tails outside its interval; each
  // loop adds the probability of its node times the binomial tails of x_c
  // outside the values that it visits (the conditional law of x_c given the
  // counts after c is Bin(M, q_c / (q_0 + ... + q_c))).
  bool tail_mode = false;
  double tail = 0.0, tail_comp = 0.0;
  std::vector<double> PRc;  // q_0 + ... + q_c
  // Tails of the tail pass: summed again for each row and loop (direct), or
  // changed from the last row or loop of the same level (update, see
  // tail_update.hpp). trk_lo[c], trk_hi[c]: level c (c = 1: the rows).
  bool tail_update = false;
  std::vector<detail_tails::TailTracker<BinomLaw>> trk_lo, trk_hi;
  int64_t tail_work = 0;
  // P(Bin(M, w) < lo_end) + P(Bin(M, w) > hi_end), w = q_c / (q_0 + ... + q_c)
  double tails_out(int c, int M, double w, int lo_end, int hi_end) {
    if (!tail_update)
      return binom_lower(M, w, lo_end, hs) + binom_upper(M, w, hi_end, hs);
    return trk_lo[c].get(M, lo_end - 1, tail_work) +
           trk_hi[c].get(M, hi_end + 1, tail_work);
  }
  void add_tail(double v) {
    const double tt = tail + v;
    tail_comp += std::abs(tail) >= std::abs(v) ? (tail - tt) + v : (v - tt) + tail;
    tail = tt;
  }
  // probability of the node: counts after c fixed, M units for 0..c
  double node_mass(int c, int M, double partLP) const {
    return std::exp(partLP - bd0(M, n * PRc[c]) - hs[M]);
  }
  int64_t popped = 0, evaluated = 0;
  bool stop = false;
  const Deadline *deadline = nullptr;  // throws ExactStop when passed
  int64_t tick = 0;
  // Listing (high_mass): when out_x is set, rows_pair appends each outcome
  // of the set (original category order) and its probability.
  std::vector<int> cur;            // counts of the sorted categories
  const int *order_of = nullptr;   // original index of sorted category c
  std::vector<int> *out_x = nullptr;
  std::vector<double> *out_p = nullptr;
  int64_t max_out = 0;

  FM_ALWAYS_INLINE double g(int c, int t) const { return GT[c * len + t]; }
  FM_ALWAYS_INLINE double f(int c, int m) const { return FT[c * len + m]; }
  // t log p_c - log t!
  // log-probability term of x_c = t (Loader's form, see LogTables): the
  // sum of h(n) and these terms over the cells is log P(X = x).
  FM_ALWAYS_INLINE double lg(int c, int t) const { return LGT[c * len + t]; }
  double lg_eval(int c, int t) const { return -bd0(t, mq[c]) - hs[t]; }

  // x* from floor(n p_c): add the missing units, then move one unit while
  // the largest decrement is more than the smallest increment (a best
  // allocation when no move helps).
  void find_minimizer() {
    std::vector<int> x(d);
    int tot = 0;
    for (int c = 0; c < d; ++c) {
      x[c] = std::min(n, static_cast<int>(n * p[c]));
      tot += x[c];
    }
    GroupAlloc A;
    A.init(&terms, n, 0, d - 1, x.data());
    for (; tot > n; --tot)
      A.remove();
    for (; tot < n; ++tot)
      A.add();
    for (int64_t it = 0; it <= static_cast<int64_t>(n) * d; ++it) {
      const int ju = A.best_up(), jd = A.best_dn();
      if (ju == jd || !(A.dn[jd] > A.up[ju]))
        break;
      A.set(ju, A.a[ju] + 1);
      A.set(jd, A.a[jd] - 1);
    }
    xstar = A.a;
    tstar = 0.0;
    for (int c = 0; c < d; ++c)
      tstar += terms(c, xstar[c]);
  }

  // Windows for the set {sum_c g_c < lim}: for each c, the partial sums
  // m = x_0 + ... + x_c of its points form the interval where
  // F_c(m) + R_c(n - m) < lim (R_c: the same minimum over the categories
  // after c), a convex function of m that is smallest at x*. Walk from x*
  // in both directions, with one best allocation per side.
  void prepare(double lim) {
    bool empty = !(tstar < lim);
    for (int c = 0; c + 1 < d && !empty; ++c) {
      double *F = &FT[c * len];
      int ms = 0;
      for (int i = 0; i <= c; ++i)
        ms += xstar[i];
      GroupAlloc &A = wa, &B = wb;
      A.init(&terms, n, 0, c, xstar.data());
      B.init(&terms, n, c + 1, d - 1, xstar.data());
      F[ms] = A.sum;
      int hi = ms;
      while (hi < n) {
        A.add();
        B.remove();
        if (!(A.sum + B.sum < lim))
          break;
        F[++hi] = A.sum;
      }
      A.init(&terms, n, 0, c, xstar.data());
      B.init(&terms, n, c + 1, d - 1, xstar.data());
      int lo = ms;
      while (lo > 0) {
        A.remove();
        B.add();
        if (!(A.sum + B.sum < lim))
          break;
        F[--lo] = A.sum;
      }
      flo[c] = lo;
      fhi[c] = hi;
    }
    if (empty) {
      std::fill(glo.begin(), glo.end(), 1);
      std::fill(ghi.begin(), ghi.end(), 0);
      std::fill(flo.begin(), flo.end(), 1);
      std::fill(fhi.begin(), fhi.end(), 0);
      return;
    }
    // x_c = (x_0 + ... + x_c) - (x_0 + ... + x_{c-1})
    for (int c = 0; c < d; ++c) {
      int lo, hi;
      if (c == 0) {
        lo = flo[0];
        hi = fhi[0];
      } else if (c == d - 1) {
        lo = n - fhi[d - 2];
        hi = n - flo[d - 2];
      } else {
        lo = std::max(0, flo[c] - fhi[c - 1]);
        hi = std::min(n, fhi[c] - flo[c - 1]);
      }
      glo[c] = lo;
      ghi[c] = hi;
      double *G = &GT[c * len];
      double *LG = &LGT[c * len];
      if (gflo[c] > gfhi[c]) {
        for (int t = lo; t <= hi; ++t) {
          G[t] = terms(c, t);
          LG[t] = lg_eval(c, t);
        }
        gflo[c] = lo;
        gfhi[c] = hi;
      } else {  // both ranges contain xstar[c]: the union is an interval
        for (int t = lo; t < gflo[c]; ++t) {
          G[t] = terms(c, t);
          LG[t] = lg_eval(c, t);
        }
        for (int t = gfhi[c] + 1; t <= hi; ++t) {
          G[t] = terms(c, t);
          LG[t] = lg_eval(c, t);
        }
        gflo[c] = std::min(gflo[c], lo);
        gfhi[c] = std::max(gfhi[c], hi);
      }
    }
    // rows: M = x_0 + x_1 is in the window of F_1 (or M = n for d = 2)
    const int rlo = d > 2 ? flo[1] : n, rhi = d > 2 ? fhi[1] : n;
    for (int m = rlo; m <= rhi; ++m)
      RT[m] = -bd0(m, m01) - hs[m];
  }

  // The mass of an interval of the innermost pair is a binomial range,
  // Binom(M, q) with q = p1/(p0+p1).
  const double *lf = nullptr;
  double log_p01 = 0.0;
  BinomRanges binom;
  int hint_lo = -1, hint_hi = -1;

  // Minimizer of a convex phi on [lo, hi]: walk downhill from the guess
  // (on a line, a local minimum of a convex function is global). The guess
  // M * p_c / P_c is usually within one step of the minimizer.
  template <typename Phi>
  static int argmin(int lo, int hi, int guess, Phi phi) {
    int x = guess < lo ? lo : (guess > hi ? hi : guess);
    double v = phi(x);
    while (x < hi) {
      double w = phi(x + 1);
      if (!(w < v))
        break;
      ++x;
      v = w;
    }
    while (x > lo) {
      double w = phi(x - 1);
      if (!(w < v))
        break;
      --x;
      v = w;
    }
    return x;
  }
  int guess(int c, int M) const {
    return static_cast<int>(M * (p[c] / P[c]) + 0.5);
  }

  // Counts y = x_1 of the row in the windows: x_1 in [glo[1], ghi[1]] and
  // x_0 = M - y in [glo[0], ghi[0]].
  int row_lo(int M) const { return std::max(glo[1], M - ghi[0]); }
  int row_hi(int M) const { return std::min(ghi[1], M - glo[0]); }

  // log-probability term of the merged cell x_0 + x_1 = M
  double RTe(int M) const { return -bd0(M, m01) - hs[M]; }

  void rows_pair(int M, double partT, double partLP) {
    if (deadline && (++tick & 1023) == 0 && deadline->passed())
      throw ExactStop();
    auto psi = [&](int y) { return g(1, y) + g(0, M - y); };
    const double lim = limit_exact - partT;
    const int ya = row_lo(M), yb = row_hi(M);
    if (ya > yb) {
      if (tail_mode)
        add_tail(std::exp(partLP + RTe(M)));
      return;
    }
    const int y0 = argmin(ya, yb, guess(1, M), psi);
    ++evaluated;
    if (!(psi(y0) < lim)) {
      if (tail_mode)
        add_tail(std::exp(partLP + RTe(M)));
      return;
    }
    const int hi = gallop_up(y0, yb, hint_hi, psi, lim, evaluated);
    const int lo = gallop_down(y0, hint_lo, psi, lim, evaluated, ya);
    hint_lo = lo;
    hint_hi = hi;
    if (tail_mode) {
      add_tail(std::exp(partLP + RTe(M)) * tails_out(1, M, binom.q, lo, hi));
      popped += hi - lo + 1;
      return;
    }
    popped += hi - lo + 1;
    if (out_x) {
      if (static_cast<int64_t>(out_p->size()) + (hi - lo + 1) > max_out)
        throw std::runtime_error("high_mass: more outcomes than max_outcomes");
      for (int y = lo; y <= hi; ++y) {
        cur[1] = y;
        cur[0] = M - y;
        for (int c = 0; c < d; ++c)
          out_x->push_back(0);
        int *row = out_x->data() + out_x->size() - d;
        for (int c = 0; c < d; ++c)
          row[order_of[c]] = cur[c];
        out_p->push_back(std::exp(partLP + lg(1, y) + lg(0, M - y)));
      }
    }
    const double term =
        std::exp(partLP + RT[M]) * binom.range(M, lo, hi);
    const double tt = mass + term;
    mass_comp += std::abs(mass) >= std::abs(term) ? (mass - tt) + term
                                                  : (term - tt) + mass;
    mass = tt;
    if (theta > 0.0 && mass > 1.0 - theta)
      stop = true;
  }

  void rec(int c, int M, double partT, double partLP) {
    if (c == 1) {
      rows_pair(M, partT, partLP);
      return;
    }
    auto phi = [&](int x) { return g(c, x) + f(c - 1, M - x); };
    const double lim = limit_exact + margin - partT;
    // x = x_c in its window, and M - x in the window of F_{c-1}
    const int xa = std::max(glo[c], M - fhi[c - 1]);
    const int xb = std::min(ghi[c], M - flo[c - 1]);
    if (xa > xb) {
      if (tail_mode)
        add_tail(node_mass(c, M, partLP));
      return;
    }
    const int x0 = argmin(xa, xb, guess(c, M), phi);
    int up_end = x0 - 1, dn_end = x0;  // values visited: [dn_end, up_end]
    for (int x = x0; x <= xb && !stop; ++x) {
      if (!(phi(x) < lim))
        break;
      if (out_x)
        cur[c] = x;
      rec(c - 1, M - x, partT + g(c, x), partLP + lg(c, x));
      up_end = x;
    }
    if (up_end >= x0) {
      for (int x = x0 - 1; x >= xa && !stop; --x) {
        if (!(phi(x) < lim))
          break;
        if (out_x)
          cur[c] = x;
        rec(c - 1, M - x, partT + g(c, x), partLP + lg(c, x));
        dn_end = x;
      }
    }
    if (tail_mode) {
      const double nm = node_mass(c, M, partLP);
      if (up_end < x0) {
        add_tail(nm);
      } else {
        add_tail(nm * tails_out(c, M, pr[c] / PRc[c], dn_end, up_end));
      }
    }
  }
};

// Setup of the scan (everything except the threshold). order[c] is the
// original index of sorted category c. The windows of g_c and F_c start
// empty: setup costs O(k log k).
static void scan_setup(SublevelScan &s, std::vector<int> &order,
                       const std::vector<double> &p_in, int n,
                       const std::string &stat, double lam, double theta,
                       const std::vector<double> *q_in = nullptr) {
  const int d = static_cast<int>(p_in.size());

  order.resize(d);
  for (int i = 0; i < d; ++i)
    order[i] = i;
  std::stable_sort(order.begin(), order.end(),
                   [&](int a, int b) { return p_in[a] > p_in[b]; });

  auto &tables = cached_tables();
  tables.ensure(n);

  // s may be reused from an earlier call: reset the state of a pass.
  s.mass = s.mass_comp = 0.0;
  s.popped = s.evaluated = 0;
  s.stop = false;
  s.hint_lo = s.hint_hi = -1;
  s.d = d;
  s.n = n;
  s.theta = theta;
  s.lf = tables.log_fact.data();
  s.p.resize(d);
  s.P.resize(d);
  s.lp.resize(d);
  s.pr.resize(d);
  for (int c = 0; c < d; ++c) {
    const int src = order[c];
    s.p[c] = p_in[src];
    s.P[c] = (c > 0 ? s.P[c - 1] : 0.0) + p_in[src];
    s.pr[c] = q_in ? (*q_in)[src] : p_in[src];
    s.lp[c] = std::log(s.pr[c]);
  }
  s.terms.init(stat, s.p.data(), d, n, lam);
  s.offset = s.terms.offset;
  // Not initialized (no O(k n) pass); see SublevelScan.
  s.len = n + 1;
  const size_t need = static_cast<size_t>(d) * s.len;
  if (s.cap < need) {
    s.GT.reset(new double[need]);
    s.FT.reset(new double[need]);
    s.LGT.reset(new double[need]);
    s.cap = need;
  }
  // RT has n + 1 entries: its size does not follow from cap (a call with a
  // smaller k and a larger n has a smaller k (n + 1) but needs a larger RT).
  if (s.rt_cap < static_cast<size_t>(s.len)) {
    s.RT.reset(new double[s.len]);
    s.rt_cap = s.len;
  }
  s.glo.assign(d, 1);
  s.ghi.assign(d, 0);
  s.flo.assign(d, 1);
  s.fhi.assign(d, 0);
  s.gflo.assign(d, 1);
  s.gfhi.assign(d, 0);
  s.find_minimizer();

  const double p01 = s.pr[0] + s.pr[1];
  s.log_p01 = std::log(p01);
  s.hs = tables.h.data();
  s.tail_mode = false;
  s.tail = s.tail_comp = 0.0;
  s.PRc.resize(d);
  for (int c = 0; c < d; ++c)
    s.PRc[c] = (c > 0 ? s.PRc[c - 1] : 0.0) + s.pr[c];
  s.mq.resize(d);
  for (int c = 0; c < d; ++c)
    s.mq[c] = n * s.pr[c];
  s.m01 = n * p01;
  s.binom.init(s.pr[1] / p01, s.lf, s.hs, n);
}

static void scan_set_threshold(SublevelScan &s, double thresh) {
  s.limit_exact = thresh - s.offset;
  s.margin = 1e-9 * (1.0 + std::abs(thresh) + std::abs(s.offset));
  s.prepare(s.limit_exact + s.margin);
}

// Method of the tails of the tail pass (see SublevelScan::tails_out).
// Auto: update. Measured (experiments/bench/tails_dev, k = 3 and 4, n = 1e2
// to 1e7, p from 1e-4 to 1e-20): update is never slower (the same time at
// n = 100, 47 to 64 times faster at k = 3, n = 1e7). With update, the tail
// pass costs O(1) amortized per row; with the direct sums, O(sqrt(n)).
static bool rows_tail_update() {
  return tail_method_option != TailMethod::Direct;
}

// Second pass at the same threshold, in tail mode: returns P(T >= t).
static double rows_tail_pass(SublevelScan &s, int n) {
  s.tail_mode = true;
  s.tail = s.tail_comp = 0.0;
  s.hint_lo = s.hint_hi = -1;
  s.tail_update = rows_tail_update();
  if (s.tail_update) {
    s.trk_lo.resize(s.d);
    s.trk_hi.resize(s.d);
    for (int c = 1; c < s.d; ++c) {
      for (auto *t : {&s.trk_lo[c], &s.trk_hi[c]}) {
        t->law.init(s.pr[c] / s.PRc[c], s.hs);
        t->reset();
      }
      s.trk_hi[c].upper = true;
    }
  }
  s.rec(s.d - 1, n, 0.0, cached_tables().h[n]);
  s.tail_mode = false;
  return s.tail + s.tail_comp;
}

static PValueResult pvalue_rows_impl(const std::vector<double> &p_in,
                                       const std::vector<int> &x_obs,
                                       const std::string &stat, double lam,
                                       double theta, double rtol,
                                       const Deadline *dl = nullptr) {
  const int d = static_cast<int>(p_in.size());
  int n = 0;
  for (int v : x_obs)
    n += v;
  // One scan per thread, reused: its buffers keep their size between calls
  // (allocations were a third of the time of a small p-value).
  static thread_local SublevelScan s;
  static thread_local std::vector<int> order, sorted_of;
  scan_setup(s, order, p_in, n, stat, lam, theta);
  struct Reset {  // the scan is reused: remove the deadline at the end
    SublevelScan &s;
    ~Reset() { s.deadline = nullptr; }
  } reset{s};
  s.deadline = dl;
  sorted_of.resize(d);
  for (int c = 0; c < d; ++c)
    sorted_of[order[c]] = c;
  double t_obs = s.offset;  // summed in the original order
  for (int i = 0; i < d; ++i)
    t_obs += s.terms(sorted_of[i], x_obs[i]);
  scan_set_threshold(s, t_obs - rtol * std::max(std::abs(t_obs), 1.0));
  s.rec(d - 1, n, 0.0, cached_tables().h[n]);
  double pv = 1.0 - (s.mass + s.mass_comp);
  if (pv < kTailSwitch && !s.stop && d <= kRowsTailMaxK)
    pv = rows_tail_pass(s, n);
  return make_pvalue(pv > 0.0 ? pv : 0.0, s.stop, s.popped, s.evaluated);
}

// Mass of the sublevel set {T < t}, under Mult(n, q) (q = p by default; with
// q != p, 1 - mass is the power at q of the test that rejects when T >= t).
struct SublevelResult {
  double mass;
  double tail = -1.0;  // P(T >= t) summed directly when 1 - mass is small
  int64_t size, evaluated;
};

static SublevelResult sublevel_impl(const std::vector<double> &p_raw, int n,
                                      double t, const std::string &stat,
                                      double lam,
                                      const std::vector<double> &q_raw = {},
                                      bool want_tail = false) {
  const int d = static_cast<int>(p_raw.size());
  if (d < 2 || n <= 0)
    throw std::runtime_error("need at least 2 categories and n > 0");
  for (double pi : p_raw)
    if (!(pi > 0.0))
      throw std::runtime_error("all entries of p must be positive");
  auto p = stabilize_probs(p_raw);
  std::vector<double> q;
  if (!q_raw.empty()) {
    if (static_cast<int>(q_raw.size()) != d)
      throw std::runtime_error("q must have the same length as p");
    for (double qi : q_raw)
      if (!(qi > 0.0))
        throw std::runtime_error("all entries of q must be positive");
    q = stabilize_probs(q_raw);
  }
  SublevelScan s;
  std::vector<int> order;
  scan_setup(s, order, p, n, stat, lam, 0.0, q.empty() ? nullptr : &q);
  scan_set_threshold(s, t);
  s.rec(d - 1, n, 0.0, cached_tables().h[n]);
  SublevelResult r{s.mass + s.mass_comp, -1.0, s.popped, s.evaluated};
  if (want_tail && 1.0 - r.mass < kTailSwitch)
    r.tail = rows_tail_pass(s, n);
  return r;
}

// ─── Critical value ─────────────────────────────────────────────────
//
// The smallest level t with P(T >= t) <= alpha, by passes of the rows method
// on one set of tables (the windows of g_c and F_c and the binomial tables
// are kept from one pass to the next). First guess: T - T_min is about G/2
// for the probability statistic and about G for the others, with
// G ~ chi2(k-1), whose tail at G = 2s is about s^(a-1) e^-s / Gamma(a),
// a = (k-1)/2. Then secant steps on log P(T >= t) until a bracket is found,
// and bisection of the bracket to machine precision.

struct LevelResult {
  double t, mass;
  int64_t size;
  int passes;
};

// With accept > 0, the search also stops at the first level whose tail is
// in [accept, eps] (used by high_mass, which needs no exact level).
// mass_at(t, size) returns P(T < t) and sets size to the number of outcomes
// of the set (or another measure of work).
template <class MassFn>
static LevelResult level_search(MassFn mass_at_fn, int d, double t_min,
                                double eps, double scale, int max_iter,
                                double accept = 0.0) {
  int passes = 0;
  int64_t size = 0;
  auto mass_at = [&](double t) {
    ++passes;
    return mass_at_fn(t, size);
  };

  const double log_target = std::log(eps * std::sqrt(0.5));
  const double a = 0.5 * (d - 1);
  double z = -log_target;
  for (int i = 0; i < 20; ++i)
    z = std::max(0.1, -log_target + (a - 1.0) * std::log(z) - std::lgamma(a));
  double t = t_min + scale * z;

  // No infinities or NaNs as markers: some builds use -ffast-math.
  bool have_hi = false, have_prev = false;
  double lo = t_min, hi = 0.0, m_hi = 1.0;
  int64_t size_hi = 0;
  double t_prev = 0.0, g_prev = 0.0;
  for (int it = 0; it < max_iter; ++it) {
    const double m = mass_at(t);
    const double tail = 1.0 - m;
    if (tail <= eps) {
      have_hi = true;
      hi = t;
      m_hi = m;
      size_hi = size;
    } else {
      lo = t;
    }
    if (have_hi && hi - lo <= 1e-12 * (1.0 + std::abs(hi)))
      break;
    if (accept > 0.0 && tail <= eps && tail >= accept)
      break;
    const bool positive = tail > 1e-300;
    const double g = positive ? std::log(tail) : 0.0;
    double next;
    if (have_hi) {
      next = 0.5 * (lo + hi);
    } else if (!positive) {
      next = 0.5 * (lo + t);  // the tail rounds to 0: far past the level
    } else {
      double slope = -1.0 / scale;
      if (have_prev && t != t_prev) {
        const double sl = (g - g_prev) / (t - t_prev);
        if (sl < 0.0)
          slope = std::min(-0.25 / scale, std::max(-4.0 / scale, sl));
      }
      next = t + (log_target - g) / slope;
      if (!(next > lo))
        next = lo + scale;
    }
    have_prev = positive;
    t_prev = t;
    g_prev = g;
    t = next;
  }
  if (!have_hi)
    throw std::runtime_error("critical value: no level found");
  return {hi, m_hi, size_hi, passes};
}

static LevelResult critical_level(SublevelScan &s, double eps, double scale,
                                  int max_iter, double accept = 0.0) {
  const double lf_n = cached_tables().h[s.n];
  auto mass_at = [&](double t, int64_t &size) {
    s.mass = s.mass_comp = 0.0;
    s.popped = 0;
    s.stop = false;
    s.hint_lo = s.hint_hi = -1;
    s.binom.forget_seen();
    scan_set_threshold(s, t);
    s.rec(s.d - 1, s.n, 0.0, lf_n);
    size = s.popped;
    return s.mass + s.mass_comp;
  };
  return level_search(mass_at, s.d, s.offset + s.tstar, eps, scale, max_iter,
                      accept);
}

// ─── Branch and bound of Bejerano, Friedman and Tishby (2004) ──────
//
// The "Convex" procedure of Section 4.5 of that paper, for the
// Cressie-Read family (lambda > -1, which includes X^2 and G). It sums the
// tail {T >= d} directly. Categories are assigned in increasing order of p,
// the order that the paper finds fastest. At a node of depth i, with r
// units left for categories i, ..., d-1, the statistic of the completions
// with n_i = x is bounded
//   below by the real relaxation of categories i+1, ..., d-1 (units
//         proportional to p), which equals the term of one category with
//         probability Q_{i+1} = p_{i+1} + ... + p_{d-1};
//   above by the vertex that gives all r - x units to category i+1, the
//         least probable category left.
// Both bounds are convex in x. Binary searches around their minimizers
// split the children into: add (lower bound >= d, so the whole subtree is
// in the tail), discard (upper bound < d) and descend (the rest). The added
// children are summed one at a time, or as the parent mass minus the other
// children when more than half of the children are added. Sums over
// consecutive children use the ratio of successive masses.

struct BejeranoBB {
  int d = 0, len = 0;
  double lim = 0.0;       // d_n - offset
  std::vector<double> G;  // G[i * len + x] = g_i(x), p increasing
  std::vector<double> H;  // H[i * len + x] = term of probability Q_{i+1}
  std::vector<double> lp_, lQ, rho, fmin_frac, fmax_frac;
  const double *lf = nullptr;
  double tail = 0.0;
  int64_t calls = 0, evals = 0, adds = 0;

  double g(int i, int x) const { return G[i * len + x]; }
  double h(int i, int x) const { return H[i * len + x]; }

  // {x in [0, r] : f(x) < lim_i} = [a, b] for a convex f whose minimizer is
  // floor(xr) or floor(xr) + 1. Returns false if the set is empty. The ends
  // are found by binary search, as in the paper.
  template <typename F>
  bool interval(int r, double xr, double lim_i, F f, int &a, int &b) {
    int x0 = static_cast<int>(xr);
    if (x0 < 0)
      x0 = 0;
    if (x0 > r)
      x0 = r;
    double v0 = f(x0);
    ++evals;
    if (x0 < r) {
      double v1 = f(x0 + 1);
      ++evals;
      if (v1 < v0) {
        ++x0;
        v0 = v1;
      }
    }
    if (!(v0 < lim_i))
      return false;
    {
      ++evals;
      if (f(0) < lim_i) {
        a = 0;
      } else {
        int bad = 0, good = x0;
        while (good - bad > 1) {
          int mid = bad + (good - bad) / 2;
          ++evals;
          if (f(mid) < lim_i)
            good = mid;
          else
            bad = mid;
        }
        a = good;
      }
      ++evals;
      if (f(r) < lim_i) {
        b = r;
      } else {
        int good = x0, bad = r;
        while (bad - good > 1) {
          int mid = good + (bad - good) / 2;
          ++evals;
          if (f(mid) < lim_i)
            good = mid;
          else
            bad = mid;
        }
        b = good;
      }
    }
    return true;
  }

  // Sum over x in [a, b] of the mass of child x of a node at depth i, one
  // child at a time:
  // exp(lpre + x log p_i - log x! + (r - x) log Q_{i+1} - log (r - x)!).
  double child_sum(int i, int r, double lpre, int a, int b) {
    adds += b - a + 1;
    int s = static_cast<int>(r * fmin_frac[i] + 0.5);
    s = s < a ? a : (s > b ? b : s);
    const double t0 = std::exp(lpre + s * lp_[i] - lf[s] +
                               (r - s) * lQ[i + 1] - lf[r - s]);
    double acc = t0, t = t0;
    for (int x = s; x < b; ++x) {
      t *= static_cast<double>(r - x) / (x + 1) * rho[i];
      acc += t;
    }
    t = t0;
    for (int x = s; x > a; --x) {
      t *= static_cast<double>(x) / (r - x + 1) / rho[i];
      acc += t;
    }
    return acc;
  }

  void node(int i, int r, double pT, double lpre) {
    ++calls;
    const double lim_i = lim - pT;
    const double mass = std::exp(lpre + r * lQ[i] - lf[r]);
    auto fmin = [&](int x) { return g(i, x) + h(i, r - x); };
    int a1, b1;
    ++adds;
    if (!interval(r, r * fmin_frac[i], lim_i, fmin, a1, b1)) {
      tail += mass;  // every child is in the tail
      return;
    }
    // the children outside [a1, b1] are in the tail
    if (2 * (r - (b1 - a1)) > r + 1) {  // complement rule
      tail += mass - child_sum(i, r, lpre, a1, b1);
    } else {
      if (a1 > 0)
        tail += child_sum(i, r, lpre, 0, a1 - 1);
      if (b1 < r)
        tail += child_sum(i, r, lpre, b1 + 1, r);
    }
    if (i == d - 2)
      return;
    // the children in [a2, b2] have no completion in the tail
    auto fmax = [&](int x) { return g(i, x) + g(i + 1, r - x); };
    int a2, b2;
    if (!interval(r, r * fmax_frac[i], lim_i, fmax, a2, b2)) {
      a2 = b1 + 1;
      b2 = b1;
    }
    for (int x = a1; x <= b1; ++x) {
      if (x == a2) {
        x = b2;
        continue;
      }
      node(i + 1, r - x, pT + g(i, x), lpre + x * lp_[i] - lf[x]);
    }
  }
};

static PValueResult pvalue_bb_impl(const std::vector<double> &p_in,
                                     const std::vector<int> &x_obs,
                                     const std::string &stat, double lam,
                                     double rtol) {
  if (stat == "prob")
    throw std::runtime_error(
        "method 'bb' supports chisq, llr and cressie_read only");
  const int d = static_cast<int>(p_in.size());
  int n = 0;
  for (int v : x_obs)
    n += v;
  std::vector<int> order(d);
  for (int i = 0; i < d; ++i)
    order[i] = i;
  std::stable_sort(order.begin(), order.end(),
                   [&](int a, int b) { return p_in[a] < p_in[b]; });
  std::vector<double> ps(d), Q(d + 1, 0.0);
  for (int i = 0; i < d; ++i)
    ps[i] = p_in[order[i]];
  for (int i = d - 1; i >= 0; --i)
    Q[i] = Q[i + 1] + ps[i];
  if (d == 1 || n == 0)
    return make_pvalue(1.0, false, 0, 0);

  BejeranoBB s;
  s.d = d;
  s.len = n + 1;
  // Same formula for the category terms and the lumped terms, so that the
  // two bounds coincide at the last level.
  std::vector<double> Qs(Q.begin() + 1, Q.begin() + d);  // Q_1 .. Q_{d-1}
  const double offset = stat_tables(stat, ps.data(), d, n, lam, s.G);
  stat_tables(stat, Qs.data(), d - 1, n, lam, s.H);
  auto &tables = cached_tables();
  tables.ensure(n);
  s.lf = tables.log_fact.data();
  s.lp_.resize(d);
  s.lQ.resize(d + 1);
  s.rho.resize(d);
  s.fmin_frac.resize(d);
  s.fmax_frac.resize(d);
  for (int i = 0; i < d; ++i) {
    s.lp_[i] = std::log(ps[i]);
    s.lQ[i] = std::log(Q[i]);
    if (i + 1 < d) {
      s.rho[i] = ps[i] / Q[i + 1];
      s.fmin_frac[i] = ps[i] / Q[i];
      s.fmax_frac[i] = ps[i] / (ps[i] + ps[i + 1]);
    }
  }
  double t_obs = offset;
  for (int i = 0; i < d; ++i)
    t_obs += s.g(i, x_obs[order[i]]);
  const double thresh = t_obs - rtol * std::max(std::abs(t_obs), 1.0);
  s.lim = thresh - offset;
  s.node(0, n, 0.0, s.lf[n]);
  double pv = s.tail;
  pv = pv < 0.0 ? 0.0 : (pv > 1.0 ? 1.0 : pv);
  return make_pvalue(pv, false, s.calls, s.evals + s.adds);
}

static std::vector<double> stabilize_probs(const std::vector<double> &p_raw) {
  constexpr double MIN_P = 1e-300;
  int d = static_cast<int>(p_raw.size());
  std::vector<double> p(d);
  double p_sum = 0.0;
  for (int i = 0; i < d; ++i) {
    p[i] = std::max(p_raw[i], MIN_P);
    p_sum += p[i];
  }
  for (int i = 0; i < d; ++i)
    p[i] /= p_sum;
  return p;
}

// ─── Meet in the middle ─────────────────────────────────────────────
//
// Categories sorted by decreasing p, split into A = [0, a) and B = [a, d),
// a = ceil(d/2). With M_A = sum of the counts of A and M_B = n - M_A,
//   P(T < t) = sum_{M_A} P(M_A) sum_{x_B} P(x_B | M_B) P(T_A < t - k - T_B(x_B) | M_A)
// where T_A, T_B are the sums of the terms g_i of each group and
// M_A ~ Bin(n, Q_A). For each M_A, we list the points of A and of B that can
// be in the set (T_A + F_B(M_B) < lim and T_B + F_A(M_A) < lim, with F the
// smallest sum of the terms of a group), sort both lists by their part of
// T, and merge them with prefix sums of the probabilities of A. Cost
// O(n^(ceil(d/2)/2) log n) at a fixed level, against O(n^((d-2)/2)) for the
// rows: better from d = 6.

constexpr int kMitmMinK = 6;  // "auto" uses meet in the middle from this k

struct MitmSum {
  int d = 0, n = 0, a = 0, len = 0;
  const Deadline *deadline = nullptr;  // throws ExactStop when passed
  mutable int64_t tick = 0;
  void check_time() const {
    if (deadline && (++tick & 4095) == 0 && deadline->passed())
      throw ExactStop();
  }
  StatTerms terms;
  double offset = 0.0, t_min = 0.0, lQA = 0.0, lQB = 0.0;
  std::vector<double> GT;    // g_c(s), sorted categories
  std::vector<double> F;     // F[c * len + r]: smallest sum of the terms of
                             // the categories from the start of c's group to c
  std::vector<double> lq;    // log of q_c / Q_group (probabilities of X)
  std::vector<double> share; // p_c / (sum of p over the group up to c)
  const double *lf = nullptr, *hs = nullptr;
  std::vector<double> mu;  // q_c / Q_group: the conditional probabilities
  // ew(c, s, R) = exp(-bd0(s, R mu_c) - h(s)), cached: valid if stamp ==
  // R. The probability of a point of a group with total R is exp(h(R))
  // times the product of these factors (Loader's form, see LogTables): a
  // product of a few factors of moderate size, with no exp per point.
  mutable std::vector<double> ewv;
  mutable std::vector<int> stamp;
  double ew(int c, int s, int R) const {
    const size_t i = static_cast<size_t>(c) * len + s;
    if (stamp[i] != R) {
      stamp[i] = R;
      ewv[i] = std::exp(-bd0(s, R * mu[c]) - hs[s]);
    }
    return ewv[i];
  }
  double QAn = 0.0;        // Q_A / (Q_A + Q_B)
  std::vector<std::pair<double, double>> PB;  // points of B: (T_B, prob)

  double g(int c, int s) const { return GT[static_cast<size_t>(c) * len + s]; }
  double f(int c, int r) const { return F[static_cast<size_t>(c) * len + r]; }

  void setup(const std::vector<double> &p_in, const std::vector<double> *q_in,
             int n_, const std::string &stat, double lam) {
    d = static_cast<int>(p_in.size());
    n = n_;
    len = n + 1;
    a = (d + 1) / 2;
    std::vector<int> order(d);
    for (int i = 0; i < d; ++i)
      order[i] = i;
    std::stable_sort(order.begin(), order.end(),
                     [&](int x, int y) { return p_in[x] > p_in[y]; });
    std::vector<double> p(d), q(d);
    for (int c = 0; c < d; ++c) {
      p[c] = p_in[order[c]];
      q[c] = q_in ? (*q_in)[order[c]] : p[c];
    }
    auto &tables = cached_tables();
    tables.ensure(n);
    lf = tables.log_fact.data();
    hs = tables.h.data();
    terms.init(stat, p.data(), d, n, lam);
    offset = terms.offset;
    GT.resize(static_cast<size_t>(d) * len);
    for (int c = 0; c < d; ++c)
      for (int s = 0; s <= n; ++s)
        GT[static_cast<size_t>(c) * len + s] = terms(c, s);
    // F by groups, one unit at a time (the smallest next increment)
    F.resize(static_cast<size_t>(d) * len);
    for (int c = 0; c < d; ++c) {
      const int start = c < a ? 0 : a;
      std::vector<int> z(c - start + 1, 0);
      double cur = 0.0;
      for (int i = start; i <= c; ++i)
        cur += g(i, 0);
      F[static_cast<size_t>(c) * len] = cur;
      for (int r = 1; r <= n; ++r) {
        int best = start;
        double binc = 0.0;
        for (int i = start; i <= c; ++i) {
          const int zi = z[i - start];
          const double inc = g(i, zi + 1) - g(i, zi);
          if (i == start || inc < binc) {
            binc = inc;
            best = i;
          }
        }
        ++z[best - start];
        cur += binc;
        F[static_cast<size_t>(c) * len + r] = cur;
      }
    }
    double QA = 0.0, QB = 0.0;
    for (int c = 0; c < a; ++c)
      QA += q[c];
    for (int c = a; c < d; ++c)
      QB += q[c];
    lQA = std::log(QA / (QA + QB));
    lQB = std::log(QB / (QA + QB));
    QAn = QA / (QA + QB);
    ewv.resize(static_cast<size_t>(d) * len);
    stamp.assign(static_cast<size_t>(d) * len, -1);
    lq.resize(d);
    mu.resize(d);
    share.resize(d);
    for (int c = 0; c < d; ++c) {
      const int start = c < a ? 0 : a;
      mu[c] = q[c] / (c < a ? QA : QB);
      lq[c] = std::log(mu[c]);
      double ps = 0.0;
      for (int i = start; i <= c; ++i)
        ps += p[i];
      share[c] = p[c] / ps;
    }
    double best = 0.0;
    for (int MA = 0; MA <= n; ++MA) {
      const double v = f(a - 1, MA) + f(d - 1, n - MA);
      if (MA == 0 || v < best)
        best = v;
    }
    t_min = offset + best;
    tail_ready = false;
  }

  // ── Tail mode: P(T >= thresh) summed directly (for small p-values) ──
  // Inside a group G with total R, -log P(x_G | R) = sum_c gp(c, x_c) -
  // log R!, gp(c, s) = log s! - s log mu_c: separable convex. We list the
  // points of each group with P(x_G | R) >= e^-L (pruned with FP, the
  // smallest sums of gp), and the values of M_A with P(M_A) >= e^-L.
  // The points not listed have a total probability below (number of
  // outcomes) e^-L.
  bool tail_ready = false;
  std::vector<double> GP, FP;
  double gp(int c, int s) const { return GP[static_cast<size_t>(c) * len + s]; }
  double fp(int c, int r) const { return FP[static_cast<size_t>(c) * len + r]; }
  void prepare_tail() {
    if (tail_ready)
      return;
    GP.resize(static_cast<size_t>(d) * len);
    FP.resize(static_cast<size_t>(d) * len);
    for (int c = 0; c < d; ++c)
      for (int s = 0; s <= n; ++s)
        GP[static_cast<size_t>(c) * len + s] = lf[s] - s * lq[c];
    for (int c = 0; c < d; ++c) {
      const int start = c < a ? 0 : a;
      std::vector<int> z(c - start + 1, 0);
      double cur = 0.0;
      FP[static_cast<size_t>(c) * len] = cur;
      for (int r = 1; r <= n; ++r) {
        int best = start;
        double binc = 0.0;
        for (int i = start; i <= c; ++i) {
          const int zi = z[i - start];
          const double inc = gp(i, zi + 1) - gp(i, zi);
          if (i == start || inc < binc) {
            binc = inc;
            best = i;
          }
        }
        ++z[best - start];
        cur += binc;
        FP[static_cast<size_t>(c) * len + r] = cur;
      }
    }
    tail_ready = true;
  }
  // Points of a group (as list(), but pruned by probability): out(T part,
  // conditional probability) for the points with sum of gp <= limG.
  template <class Out>
  void list_prob(int start, int c, int R, int M, double partT, double partG,
                 double partW, double limG, Out &out) const {
    if (c == start) {
      check_time();
      if (partG + gp(c, M) <= limG)
        out(partT + g(c, M), partW * ew(c, M, R));
      return;
    }
    auto phi = [&](int s) { return gp(c, s) + fp(c - 1, M - s); };
    int s0 = static_cast<int>(M * share[c] + 0.5);
    s0 = std::min(M, std::max(0, s0));
    while (s0 + 1 <= M && phi(s0 + 1) < phi(s0))
      ++s0;
    while (s0 - 1 >= 0 && phi(s0 - 1) < phi(s0))
      --s0;
    for (int s = s0; s <= M && partG + phi(s) <= limG; ++s)
      list_prob(start, c - 1, R, M - s, partT + g(c, s), partG + gp(c, s),
                partW * ew(c, s, R), limG, out);
    for (int s = s0 - 1; s >= 0 && partG + phi(s) <= limG; --s)
      list_prob(start, c - 1, R, M - s, partT + g(c, s), partG + gp(c, s),
                partW * ew(c, s, R), limG, out);
  }
  // P(T >= thresh), summed directly; drop = bound on the probability of the
  // outcomes not listed.
  double tail(double thresh, double L, int64_t &size, double &drop) {
    prepare_tail();
    const double lim = thresh - offset;
    double total = 0.0, comp = 0.0;
    size = 0;
    std::vector<std::pair<double, double>> SBt;
    std::vector<double> suf;
    auto pushB = [&](double T, double w) { SBt.push_back({T, w}); };
    auto by_first = [](const std::pair<double, double> &x,
                       const std::pair<double, double> &y) {
      return x.first < y.first;
    };
    for (int MA = 0; MA <= n; ++MA) {
      const int MB = n - MA;
      const double lpr = hs[n] - hs[MA] - hs[MB] - bd0(MA, n * QAn) -
                         bd0(MB, n * (1.0 - QAn));
      if (lpr < -L)
        continue;
      SBt.clear();
      list_prob(a, d - 1, MB, MB, 0.0, 0.0, std::exp(hs[MB]), lf[MB] + L,
                pushB);
      if (SBt.empty())
        continue;
      std::sort(SBt.begin(), SBt.end(), by_first);
      suf.assign(SBt.size() + 1, 0.0);
      for (size_t i = SBt.size(); i-- > 0;)
        suf[i] = suf[i + 1] + SBt[i].second;
      double sA = 0.0;
      int64_t nA = 0;
      auto visitA = [&](double T, double w) {
        ++nA;
        const double v = lim - T;  // B points with T_B >= v are in the tail
        size_t lo = 0, hi = SBt.size();
        while (lo < hi) {
          const size_t mid = (lo + hi) / 2;
          if (SBt[mid].first < v)
            lo = mid + 1;
          else
            hi = mid;
        }
        sA += w * suf[lo];
      };
      list_prob(0, a - 1, MA, MA, 0.0, 0.0, std::exp(hs[MA]), lf[MA] + L,
                visitA);
      size += nA + static_cast<int64_t>(SBt.size());
      const double term = std::exp(lpr) * sA;
      const double tt = total + term;
      comp += std::abs(total) >= std::abs(term) ? (total - tt) + term
                                                : (term - tt) + total;
      total = tt;
    }
    // outcomes not listed: at most C(n + d - 1, d - 1) of them, each with
    // probability below e^-L (and the values of M_A below e^-L)
    const double log_count = std::lgamma(n + d + 0.0) - std::lgamma(d + 0.0) -
                             std::lgamma(n + 1.0);
    drop = std::exp(log_count - L) + (n + 1) * std::exp(-L);
    return total + comp;
  }

  // P(T >= thresh) to full relative precision: L is increased until the
  // bound on the omitted probability is below 1e-17 of the result.
  double tail_exact(double thresh, double p_guess, int64_t &size) {
    const double log_count = std::lgamma(n + d + 0.0) - std::lgamma(d + 0.0) -
                             std::lgamma(n + 1.0) + std::log(n + 1.0);
    double p = p_guess > 1e-300 ? p_guess : 1e-300;
    double res = 0.0;
    for (int it = 0; it < 6; ++it) {
      const double L = -std::log(p) + 40.0 + log_count;
      double drop = 0.0;
      res = tail(thresh, L, size, drop);
      if (res > 0.0 && drop <= 1e-17 * res)
        return res;
      if (res > 0.0)
        p = res;
      else
        p = p * 1e-30;  // the tail is smaller than guessed
      if (p < 1e-300)
        return res;
    }
    return res;
  }

  // Points of the group that ends at category c (start = first category of
  // the group, R = total of the group), with sum M for the categories up to
  // c and sum of terms < lim. partW: product of the factors ew of the
  // categories after c, starting at exp(h(R)).
  template <class Out>
  void list(int start, int c, int R, int M, double partT, double partW,
            double lim, Out &out) const {
    if (c == start) {
      check_time();
      const double T = partT + g(c, M);
      if (T < lim)
        out(T, partW * ew(c, M, R));
      return;
    }
    auto phi = [&](int s) { return g(c, s) + f(c - 1, M - s); };
    int s0 = static_cast<int>(M * share[c] + 0.5);
    s0 = std::min(M, std::max(0, s0));
    while (s0 + 1 <= M && phi(s0 + 1) < phi(s0))
      ++s0;
    while (s0 - 1 >= 0 && phi(s0 - 1) < phi(s0))
      --s0;
    for (int s = s0; s <= M && partT + phi(s) < lim; ++s)
      list(start, c - 1, R, M - s, partT + g(c, s),
           partW * ew(c, s, R), lim, out);
    for (int s = s0 - 1; s >= 0 && partT + phi(s) < lim; --s)
      list(start, c - 1, R, M - s, partT + g(c, s),
           partW * ew(c, s, R), lim, out);
  }

  // Index of the points of B for one M_A: sorted by T_B (counting sort into
  // about |B| buckets of equal width, then a sort inside each bucket, which
  // is cheap unless values are tied), with prefix sums of the probabilities.
  // A query "sum of the probabilities with T_B < v" reads the bucket of v
  // and searches inside it: O(1) expected, O(log) with ties.
  std::vector<std::pair<double, double>> SB;  // (T_B, probability), sorted
  std::vector<int> cnt;                       // bucket j: SB[cnt[j], cnt[j+1])
  std::vector<double> cumB;
  double blo = 0.0, bhi = 0.0, binv = 0.0;
  int nb = 0;

  int bucket(double v) const {
    const double j = (v - blo) * binv;
    return j <= 0.0 ? 0 : (j >= nb ? nb - 1 : static_cast<int>(j));
  }
  void index_B(double lo, double hi) {
    nb = static_cast<int>(PB.size());
    blo = lo;
    bhi = hi;
    binv = hi > lo ? nb / (hi - lo) : 0.0;
    cnt.assign(nb + 1, 0);
    for (const auto &b : PB)
      ++cnt[bucket(b.first) + 1];
    for (int j = 0; j < nb; ++j)
      cnt[j + 1] += cnt[j];
    SB.resize(PB.size());
    pos.assign(cnt.begin(), cnt.end() - 1);
    for (const auto &b : PB)
      SB[pos[bucket(b.first)]++] = b;
    auto by_first = [](const std::pair<double, double> &x,
                       const std::pair<double, double> &y) {
      return x.first < y.first;
    };
    for (int j = 0; j < nb; ++j)
      if (cnt[j + 1] - cnt[j] > 1)
        std::sort(SB.begin() + cnt[j], SB.begin() + cnt[j + 1], by_first);
    cumB.resize(SB.size() + 1);
    cumB[0] = 0.0;
    for (size_t i = 0; i < SB.size(); ++i)
      cumB[i + 1] = cumB[i] + SB[i].second;
  }
  double query_B(double v) const {
    if (!(v > blo))
      return 0.0;
    if (v >= bhi)
      return cumB[SB.size()];
    const int j = bucket(v);
    int lo = cnt[j], hi = cnt[j + 1];  // first index in [lo, hi) with T >= v
    while (lo < hi) {
      const int mid = (lo + hi) / 2;
      if (SB[mid].first < v)
        lo = mid + 1;
      else
        hi = mid;
    }
    return cumB[lo];
  }
  std::vector<int> pos;

  // P(T < thresh); size = number of points listed. Group B (the smaller
  // one) is listed and indexed; the points of A are visited one at a time
  // and never stored.
  // With theta > 0, stops as soon as the mass is above 1 - theta (then
  // stopped = true and only p < theta is known).
  bool stopped = false;
  double mass(double thresh, int64_t &size, double theta = 0.0) {
    const double lim = thresh - offset;
    double total = 0.0, comp = 0.0;  // Neumaier sum
    size = 0;
    stopped = false;
    auto pushB = [&](double T, double l) { PB.push_back({T, l}); };
    for (int MA = 0; MA <= n; ++MA) {
      const int MB = n - MA;
      const double fa = f(a - 1, MA), fb = f(d - 1, MB);
      if (!(fa + fb < lim))
        continue;
      PB.clear();
      list(a, d - 1, MB, MB, 0.0, std::exp(hs[MB]), lim - fa, pushB);
      if (PB.empty())
        continue;
      index_B(fb, lim - fa);
      double sA = 0.0;
      int64_t nA = 0;
      auto visitA = [&](double T, double w) {
        ++nA;
        sA += w * query_B(lim - T);
      };
      list(0, a - 1, MA, MA, 0.0, std::exp(hs[MA]), lim - fb, visitA);
      size += nA + static_cast<int64_t>(PB.size());
      const double term =
          std::exp(hs[n] - hs[MA] - hs[MB] - bd0(MA, n * QAn) -
                   bd0(MB, n * (1.0 - QAn))) * sA;
      const double tt = total + term;
      comp += std::abs(total) >= std::abs(term) ? (total - tt) + term
                                                : (term - tt) + total;
      total = tt;
      if (theta > 0.0 && total + comp > 1.0 - theta) {
        stopped = true;
        break;
      }
    }
    return total + comp;
  }
};

static bool use_mitm(const std::string &method, int d) {
  if (method == "mitm")
    return true;
  if (method == "auto")
    return d >= kMitmMinK;
  if (method == "rows")
    return false;
  throw std::runtime_error("method must be 'auto', 'rows', 'mitm' or 'bb'");
}

// ─── Certified upper bound for small p-values ───────────────────────
//
// X ~ Mult(n, p) is Y conditioned on sum Y = n, with Y_i ~ Poisson(n p_i)
// independent. On the event sum Y = n, exp(u (sum Y - n)) = 1 for every
// real u, so for T = kappa + sum g_i(x_i), s >= 0 and any u (Chernoff):
//   P(T >= t) <= exp(-s (t - kappa) - u n)
//                prod_i E[exp(s g_i(Y_i) + u Y_i) 1{Y_i <= n}] / P(Pois(n) = n).
// For each s, the best u makes the tilted mean of sum Y equal to n
// (Newton steps; the log of the bound is convex in (s, u)); s is found by a
// logarithmic grid and golden section. Cost O(k n) per evaluation. Returns
// the log of the bound (at most 0).
inline double log_tail_bound(const std::vector<double> &p, int n, double t,
                             const std::string &stat, double lam) {
  const int d = static_cast<int>(p.size());
  StatTerms terms;
  terms.init(stat, p.data(), d, n, lam);
  const double *lf = cached_tables().log_fact.data();
  const size_t L = static_cast<size_t>(n) + 1;
  std::vector<double> lpo(d * L), gv(d * L);
  for (int i = 0; i < d; ++i) {
    const double m = n * p[i], lm = std::log(m);
    for (int y = 0; y <= n; ++y) {
      lpo[i * L + y] = y * lm - m - lf[y];
      gv[i * L + y] = terms(i, y);
    }
  }
  const double lpn = n * std::log(static_cast<double>(n)) - n - lf[n];
  const double tk = t - terms.offset;
  // log of the bound at (s, u), and the tilted mean and variance of sum Y
  auto eval = [&](double sv, double u, double &mean, double &var) {
    double tot = -sv * tk - u * n - lpn;
    mean = var = 0.0;
    for (int i = 0; i < d; ++i) {
      const double *a = &lpo[i * L];
      const double *g = &gv[i * L];
      double mx = -1e300;
      for (int y = 0; y <= n; ++y)
        mx = std::max(mx, a[y] + sv * g[y] + u * y);
      double z = 0.0, m1 = 0.0, m2 = 0.0;
      for (int y = 0; y <= n; ++y) {
        const double w = std::exp(a[y] + sv * g[y] + u * y - mx);
        z += w;
        m1 += w * y;
        m2 += w * y * static_cast<double>(y);
      }
      m1 /= z;
      m2 /= z;
      mean += m1;
      var += m2 - m1 * m1;
      tot += mx + std::log(z);
    }
    return tot;
  };
  auto best_u = [&](double sv) {  // minimize over u
    double u = 0.0, mean, var, v = eval(sv, u, mean, var);
    for (int it = 0; it < 60; ++it) {
      if (!(var > 0.0))
        break;
      double step = (mean - n) / var;
      double nu = u - step, nm, nv;
      double w = eval(sv, nu, nm, nv);
      while (!(w <= v) && std::abs(step) > 1e-12) {  // damped Newton
        step *= 0.5;
        nu = u - step;
        w = eval(sv, nu, nm, nv);
      }
      if (!(w <= v))
        break;
      const bool done = std::abs(v - w) < 1e-12 * (1.0 + std::abs(v));
      u = nu;
      v = w;
      mean = nm;
      var = nv;
      if (done)
        break;
    }
    return v;
  };
  double best_s = 0.0, best = best_u(0.0), prev = best;
  for (double sv = 1e-4; sv < 1e4; sv *= 1.5) {
    const double v = best_u(sv);
    if (v < best) {
      best = v;
      best_s = sv;
    }
    if (v > prev && best_s > 0.0)
      break;
    prev = v;
  }
  if (best_s > 0.0) {
    double lo = best_s / 1.5, hi = best_s * 1.5;
    const double gr = 0.6180339887498949;
    double a = hi - gr * (hi - lo), b = lo + gr * (hi - lo);
    double fa = best_u(a), fb = best_u(b);
    for (int it = 0; it < 30; ++it) {
      if (fa < fb) {
        hi = b; b = a; fb = fa; a = hi - gr * (hi - lo); fa = best_u(a);
      } else {
        lo = a; a = b; fa = fb; b = lo + gr * (hi - lo); fb = best_u(b);
      }
    }
    best = std::min(best, std::min(fa, fb));
  }
  return std::min(best, 0.0);
}

// ─── Certified bounds by a chain over the cells ────────────────────
//
// For large n the exact methods are slow (k = 9: about n^3.5). The chain
// gives certified bounds p_lower <= p <= p_upper at a cost of about
// k n G operations, G = number of bins.
//
// The chain. Take the cells in a fixed order (here: increasing p) and let
// S_c = X_0 + ... + X_c. Given S_{c-1} = s, X_c ~ Bin(n - s, r_c) with
// r_c = p_c / (p_c + ... + p_{k-1}), and X_{k-1} = n - S_{k-2}.
//
// The terms. T = offset + sum_c g_c(x_c). With one constant beta for all
// cells (sum_c x_c = n, so beta x_c adds the constant beta n) and a
// constant mu_c below the minimum of g_c(x) + beta x, the terms
//   e_c(x) = g_c(x) + beta x - mu_c
// are >= 0 and small near x = n p_c (beta = -2 for X^2 and G, -2 / lam for
// Cressie-Read, -log n for the probability statistic). Then T >= t if and
// only if T' = sum_c e_c(x_c) >= t' = t - offset + beta n - sum_c mu_c.
//
// The state after cell c is (S_c, b), with b = sum_{i <= c} q_i(x_i),
// q_i(x) = floor(e_i(x) / h), h = t'_+ / G (t'_+ = t' plus a margin). So
// b h <= sum_{i <= c} e_i(x_i) < (b + c + 1) h (plus the rounding bound).
// This is the grid chain of the Cramer-von Mises bounds (ordered.hpp,
// grid_bounds) with one change: the term depends on the increment
// x_c = S_c - S_{c-1}, so each pair (source, destination) has its own shift.
// The last cell is not rounded: its term is computed at the end.
//
// The mass splits into three parts:
//   surely in the tail: b h + (lower bound of the rest) >= t'_+, during the
//     chain, with L_c(r) = a lower bound of the smallest sum of the terms of
//     the cells after c with r units (the terms are convex, so the smallest
//     sum is the sum of the r smallest increments: a merge of sorted lists),
//     or at the end, b h + e_{k-1} >= t'_+;
//   surely below: (b + k - 1) h + e_{k-1} (plus the rounding bounds) < t'_-;
//   uncertain: the rest, plus the mass removed by the cuts (the band of S_c
//     of z standard deviations, with certified binomial tails; transition
//     weights below 1e-40; cells below 1e-30; states below 1e-22).
// Then p_lower = (surely in the tail) and p_upper = p_lower + uncertain.
// The width is about the density of T' at t' times k h, so it decreases as
// 1 / G; the cost increases as G. chain_bounds() runs larger grids while
// time is left and the width is above tol * p_upper.
//
// Rounding: each term is computed with the formulas of StatTerms, which
// the exact methods use, and is taken in [e - err, e + err] with
// err = 1e-13 (size of its parts), far above the rounding error: so the
// sum of the intervals of the terms of an outcome contains its statistic
// as the exact methods compute it. The threshold t' has a margin of
// 1e-15 (k + 4) (size of the parts of t): about 9 times the rounding bound
// of one sum (1.1e-16 of its size) for each of the k + 4 sums that make t'
// and the partial sums of the chain (which stay below t'_+). The
// floors use a margin of 1e-6 bins. The two bounds are widened by a
// relative 1e-10 for the rounding of the sums of probabilities.

class GofChain {
 public:
  static constexpr double kRel = 1e-13;    // rounding bound of a term
  static constexpr double kCellCut = 1e-30;  // cells below: uncertain
  static constexpr double kStateCut = 1e-22; // states below: uncertain

  int k = 0, n = 0;
  double tprime = 0.0, margin = 0.0;
  size_t max_cells = 25000000;  // memory limit of a run: cells of the new
                                // states (3 arrays of this size, 600 MB)

  GofChain(const std::vector<double> &p, const std::vector<int> &x,
           const std::string &stat, double lam, double rtol,
           double z = 12.0) {
    k = static_cast<int>(p.size());
    for (int v : x)
      n += v;
    terms.init(stat, p.data(), k, n, lam);
    switch (terms.kind) {
    case StatTerms::PROB:
      beta = -std::log(static_cast<double>(n));
      break;
    case StatTerms::CR:
      beta = -terms.cr_c * terms.cr_e;
      break;
    default:
      beta = -2.0;
    }
    // chain order: increasing p (the largest cell is the last one)
    ord.resize(k);
    for (int i = 0; i < k; ++i)
      ord[i] = i;
    std::stable_sort(ord.begin(), ord.end(),
                     [&](int a, int b) { return p[a] < p[b]; });
    r.resize(k);
    for (int c = 0; c < k; ++c) {
      double rem = 0.0;
      for (int i = c; i < k; ++i)
        rem += p[ord[i]];
      r[c] = c == k - 1 ? 1.0 : std::min(1.0, p[ord[c]] / rem);
    }
    // mu_c: below the minimum of g + beta x, which is at floor(n p) or
    // ceil(n p) (the real minimizer is n p, or in [n p - 1, n p] for the
    // probability statistic)
    mu.resize(k);
    double mu_abs = 0.0;
    for (int c = 0; c < k; ++c) {
      const int x0 = static_cast<int>(std::floor(n * p[ord[c]]));
      double best = std::numeric_limits<double>::infinity();
      for (int v = std::max(0, x0 - 2); v <= std::min(n, x0 + 2); ++v) {
        double f, mag;
        raw(ord[c], v, f, mag);
        best = std::min(best, f - kRel * mag);
      }
      mu[c] = best - kRel * std::abs(best);
      mu_abs += std::abs(mu[c]);
    }
    // threshold of the exact methods: T(x) - rtol max(|T(x)|, 1), summed in
    // the original order
    double tobs = terms.offset, mag_obs = 0.0;
    for (int i = 0; i < k; ++i) {
      double f, mag;
      raw(i, x[i], f, mag);
      tobs += terms(i, x[i]);
      mag_obs += mag;
    }
    const double t = tobs - rtol * std::max(std::abs(tobs), 1.0);
    double summu = 0.0;
    for (int c = 0; c < k; ++c)
      summu += mu[c];
    tprime = (t - terms.offset) + beta * n - summu;
    // rounding bound of t' and of the sums of the chain (see the comment above)
    margin = 1e-15 * (k + 4) *
             (1.0 + std::abs(t) + std::abs(terms.offset) +
              std::abs(beta) * n + mu_abs + 2.0 * mag_obs);
    // bands of S_c, c < k - 1
    blo.resize(k);
    bhi.resize(k);
    double P = 0.0;
    for (int c = 0; c + 1 < k; ++c) {
      P += p[ord[c]];
      const double Pc = std::min(P, 1.0);
      const double sd = std::sqrt(n * Pc * (1.0 - Pc));
      blo[c] = static_cast<int>(std::max(0.0, std::floor(n * Pc - z * sd - 1.0)));
      bhi[c] = static_cast<int>(std::min<double>(n, std::ceil(n * Pc + z * sd + 1.0)));
    }
    rest_bounds();
  }

  // Bounds (p_lower, p_upper) with G bins. Throws ChainStop at the deadline
  // or above the memory limit.
  std::pair<double, double> run(int G, int64_t &work, const Deadline &dl) {
    const double thi = tprime + margin, tlo = tprime - margin;
    if (!(thi > 0.0))
      return {1.0, 1.0};
    const double h = thi / G;
    auto units = [&](double v) {  // floor(v / h), at most G, at least 0
      const double u = v / h;
      if (!(u < G + 1.0))
        return G;
      return std::max(0, static_cast<int>(std::floor(u - 1e-6)));
    };
    double ext = 0.0, lost = 0.0, unc = 0.0, E = 0.0;
    std::vector<State> cur{{0, 0, 0, 0, 1.0}}, nxt;
    std::vector<double> V{1.0}, SUF{1.0}, nV;
    std::vector<int> gm, qarr;
    std::vector<std::vector<Pair>> pairs;
    Row R;
    for (int c = 0; c + 1 < k; ++c) {
      const int lo = blo[c], hi = bhi[c], W = hi - lo + 1;
      // gm[j - lo] = G - 1 - L_c(n - j) in bins (< 0: surely in the tail)
      gm.resize(W);
      for (int j = lo; j <= hi; ++j)
        gm[j - lo] = G - 1 - units(L[c][j - lo]);
      int smin = n, smax = 0;
      for (const State &st : cur) {
        smin = std::min(smin, st.s);
        smax = std::max(smax, st.s);
      }
      const int xa0 = std::max(0, lo - smax), xb0 = std::max(xa0, hi - smin);
      qarr.resize(xb0 - xa0 + 1);
      double emax = 0.0;
      for (int x = xa0; x <= xb0 && x <= n; ++x) {
        double el, eh;
        term(c, x, el, eh);
        qarr[x - xa0] = units(el);
        emax = std::max(emax, eh - el);
      }
      E += emax;
      pairs.resize(W);
      for (auto &v : pairs)
        v.clear();
      for (size_t i = 0; i < cur.size(); ++i) {
        const State &st = cur[i];
        lost += st.mass * row(c, st.s, R);
        for (int x = R.lo; x <= R.hi; ++x) {
          const double w = R.f[x - R.lo], wm = w * st.mass;
          if (wm < kCellCut) {
            lost += wm;
            continue;
          }
          const int j = st.s + x, q = qarr[x - xa0];
          if (st.glo + q > gm[j - lo]) {
            ext += wm;
            continue;
          }
          pairs[j - lo].push_back({static_cast<int>(i), q, w});
        }
      }
      nxt.clear();
      nV.clear();
      for (int j = lo; j <= hi; ++j) {
        const auto &pl = pairs[j - lo];
        if (pl.empty())
          continue;
        if (dl.passed())
          throw ChainStop();
        const int Gm = gm[j - lo];
        int dlo = INT_MAX, dhi = -1;
        for (const Pair &e : pl) {
          dlo = std::min(dlo, cur[e.i].glo + e.q);
          dhi = std::max(dhi, cur[e.i].ghi + e.q);
        }
        dhi = std::min(dhi, Gm);
        const size_t base = nV.size(), len = dhi - dlo + 1;
        if (base + len > max_cells)
          throw ChainStop();
        nV.resize(base + len, 0.0);
        double *out = nV.data() + base;
        for (const Pair &e : pl) {
          const State &st = cur[e.i];
          const int gend = std::min(st.ghi, Gm - e.q);
          const double *src = V.data() + st.off;
          double *dst = out + (st.glo + e.q - dlo);
          const int cnt = gend - st.glo + 1;
          axpy(dst, src, e.w, cnt);
          work += cnt;
          if (gend < st.ghi)
            ext += e.w * SUF[st.off + (gend + 1 - st.glo)];
        }
        int first = 0, last = static_cast<int>(len) - 1;
        while (first <= last && out[first] < kCellCut)
          lost += out[first++];
        while (last >= first && out[last] < kCellCut)
          lost += out[last--];
        double ms = 0.0;
        for (int g = first; g <= last; ++g)
          ms += out[g];
        if (first > last || ms < kStateCut) {
          lost += ms;
          nV.resize(base);
          continue;
        }
        nxt.push_back({j, dlo + first, dlo + last, base + first, ms});
      }
      // suffix sums of the new rows
      SUF.resize(nV.size());
      for (const State &st : nxt) {
        double acc = 0.0;
        for (int g = st.ghi; g >= st.glo; --g) {
          acc += nV[st.off + (g - st.glo)];
          SUF[st.off + (g - st.glo)] = acc;
        }
      }
      std::swap(cur, nxt);
      std::swap(V, nV);
      if (cur.empty())
        break;
    }
    // last cell: x = n - s, term computed here (not rounded)
    const double nr = (k - 1) * (1.0 + 2e-6);
    for (const State &st : cur) {
      double el, eh;
      term(k - 1, n - st.s, el, eh);
      const double bh = std::ceil((thi - el) / h + 1e-6);
      const double bl = std::floor((tlo - eh - E) / h - nr - 1e-6) + 1.0;
      const int Bhi = static_cast<int>(std::min<double>(st.ghi + 1, std::max<double>(st.glo, bh)));
      const int Blo = static_cast<int>(std::min<double>(Bhi, std::max<double>(st.glo, bl)));
      if (Bhi <= st.ghi)
        ext += SUF[st.off + (Bhi - st.glo)];
      for (int g = Blo; g < Bhi; ++g)
        unc += V[st.off + (g - st.glo)];
    }
    const double plo = std::min(1.0, ext * (1.0 - 1e-10));
    const double phi = std::min(1.0, (ext + unc + lost) * (1.0 + 1e-10));
    return {plo, phi};
  }

  // The same chain with lists of intervals in place of the bins
  // (detail_ordered::interval_bounds): each state keeps the values of the
  // partial sum, at most B per state, with no rounding of the terms. The run
  // stops (stopped = true) when a state has more than B values, at the
  // deadline, above max_work operations (if > 0) or above the memory limit.
  // Else no two values were merged: the uncertain part is only the mass of
  // the sums closer to the threshold than the rounding bounds, and the mass
  // removed by the cuts; exact = true when it is below 1e-12 of the lower
  // bound. A state has few values when the problem is small, or when the
  // terms of all cells are on one lattice (X^2 with a uniform p).
  detail_ordered::ListOut run_lists(int B, int64_t &work, const Deadline &dl,
                                    int64_t max_work) {
    namespace d = detail_ordered;
    d::ListOut res;
    const double thi = tprime + margin, tlo = tprime - margin;
    if (!(thi > 0.0)) {
      res.lo = res.hi = 1.0;
      res.exact = true;
      return res;
    }
    // el[c][x - x0[c]], eh: the term of cell c for the steps inside the bands
    std::vector<int> x0(k);
    std::vector<std::vector<double>> el(k), eh(k);
    double etot = 0.0;
    for (int c = 0; c < k; ++c) {
      int xa, xb;
      if (c == 0) {
        xa = blo[0];
        xb = bhi[0];
      } else if (c == k - 1) {
        xa = n - bhi[k - 2];
        xb = n - blo[k - 2];
      } else {
        xa = std::max(0, blo[c] - bhi[c - 1]);
        xb = bhi[c] - blo[c - 1];
      }
      if (k == 1)
        xa = xb = n;
      x0[c] = xa;
      el[c].resize(xb - xa + 1);
      eh[c].resize(xb - xa + 1);
      double emax = 0.0;
      for (int x = xa; x <= xb; ++x) {
        term(c, x, el[c][x - xa], eh[c][x - xa]);
        emax = std::max(emax, eh[c][x - xa] - el[c][x - xa]);
      }
      etot += emax;
    }
    d::ListOpts o;
    o.B = B;
    o.thi = thi;
    o.tlo = tlo;
    // values closer than the rounding bounds of the terms are one value; an
    // interval wider than twice this is a merge
    o.tol = 1.001 * etot + 1e-15 * thi;
    o.wtol = 2.0 * o.tol;
    o.drop = kStateCut;
    o.widths = true;
    o.stop = 2;
    o.max_work = max_work;
    o.max_items = max_cells / 2;
    struct Stop {};
    try {
      res = d::interval_bounds(
          k, o,
          [&](int c, int s, d::Row &R) {
            if (c == k - 1) {  // last cell: x = n - s
              R.lo = R.hi = n;
              R.f.assign(1, 1.0);
              return 0.0;
            }
            const double out = row(c, s, R);
            R.lo += s;  // destinations S_c = s + x
            R.hi += s;
            return out;
          },
          [&](int c, int s, int j, double &dlo, double &dhi) {
            const int x = j - s - x0[c];
            dlo = el[c][x];
            dhi = eh[c][x];
          },
          [&](int c, int j) { return L[c][j - blo[c]]; },
          [&] {
            if (dl.passed())
              throw Stop();
          },
          work);
    } catch (const Stop &) {
      res.stopped = true;
    }
    return res;
  }

 private:
  struct State {
    int s, glo, ghi;
    size_t off;
    double mass;
  };
  struct Pair {
    int i, q;
    double w;
  };
  using Row = detail_ordered::Row;

  StatTerms terms;
  double beta = 0.0;
  std::vector<int> ord, blo, bhi;
  std::vector<double> r, mu;
  std::vector<std::vector<double>> L;  // L[c][j - blo[c]]: lower bound of
                                       // the terms after c, given S_c = j

  // Row of X_c given S_{c-1} = s, inside the band of S_c (R.lo .. R.hi: values
  // of X_c; empty when the band is out of reach). Returns the part of the mass
  // that the row leaves out: out of the band, or cut (kPmfCut).
  double row(int c, int s, Row &R) const {
    const int m = n - s;
    const int xa = std::max(0, blo[c] - s), xb = std::min(m, bhi[c] - s);
    const double out = detail_ordered::binom_outside(m, r[c], xa, xb);
    if (xa > xb) {
      R.lo = 0;
      R.hi = -1;
      R.f.clear();
      return std::min(1.0, out);
    }
    detail_ordered::binom_row(R, m, r[c], xa, xb, detail_ordered::kPmfCut);
    return out + detail_ordered::kPmfCut * (m + 1.0);
  }

  static void axpy(double *__restrict dst, const double *__restrict src,
                   double w, int cnt) {
    for (int g = 0; g < cnt; ++g)
      dst[g] += w * src[g];
  }

  // f = g_i(x) + beta x, and the size of its parts (rounding bound)
  void raw(int i, int x, double &f, double &mag) const {
    const double g = terms(i, x), bx = beta * x;
    f = g + bx;
    switch (terms.kind) {
    case StatTerms::PROB:
      mag = terms.lf[x] + x * std::abs(terms.coef[i]) + std::abs(bx);
      break;
    case StatTerms::LLR:
      mag = 2.0 * x * (terms.li[x] + std::abs(terms.coef[i])) + std::abs(bx);
      break;
    default:
      mag = std::abs(g) + std::abs(bx);
    }
  }
  // e_c(x) is in [lo, hi] (c: position in the chain)
  void term(int c, int x, double &lo, double &hi) const {
    double f, mag;
    raw(ord[c], x, f, mag);
    const double e = f - mu[c], err = kRel * (mag + std::abs(mu[c]));
    lo = e - err;
    hi = e + err;
  }

  // L[c]: lower bounds of min sum_{i > c} e_i(x_i) over sum_{i > c} x_i = r,
  // r = n - j. The terms are convex: the minimum is sum_i e_i(0) plus the
  // sum of the r smallest increments of all the cells after c. Lower
  // bounds of the increments, made nondecreasing by a running maximum (still
  // lower bounds of a nondecreasing sequence), are merged cell by cell.
  void rest_bounds() {
    L.assign(k, {});
    if (k < 2)
      return;
    int R = 0;  // largest r used
    for (int c = 0; c + 1 < k; ++c)
      R = std::max(R, n - blo[c]);
    std::vector<double> D, D2, inc(R), el(R + 1), eh(R + 1);
    double base = 0.0, base_abs = 0.0;
    for (int c = k - 2; c >= 0; --c) {
      const int i = c + 1;
      for (int x = 0; x <= R; ++x)
        term(i, x, el[x], eh[x]);
      double run = -std::numeric_limits<double>::infinity();
      for (int x = 0; x < R; ++x) {
        run = std::max(run, el[x + 1] - eh[x]);
        inc[x] = run;
      }
      base += el[0];
      base_abs += std::abs(el[0]);
      D2.resize(D.size() + R);
      std::merge(D.begin(), D.end(), inc.begin(), inc.end(), D2.begin());
      D2.resize(R);  // the R smallest
      std::swap(D, D2);
      const int lo = blo[c], hi = bhi[c];
      L[c].assign(hi - lo + 1, 0.0);
      double s = 0.0, a = 0.0;
      int rr = 0;
      for (int j = hi; j >= lo; --j) {  // r = n - j increasing
        const int want = n - j;
        for (; rr < want; ++rr) {
          s += D[rr];
          a += std::abs(D[rr]);
        }
        L[c][j - lo] =
            base + s - 2.3e-16 * (want + k + 2.0) * (base_abs + a + std::abs(s));
      }
    }
  }
};

struct ChainResult {
  double lower = 0.0, upper = 1.0;
  int grid = 0;        // bins of the last complete run (0: the lists)
  int64_t work = 0;    // multiply-adds
  bool exact = false;  // from the lists, with no merge and no uncertain mass
};

constexpr int kChainLists = 8192;         // values of a state in the lists
constexpr int64_t kChainListWork = 200000000;  // work of the lists with no time limit

// Certified bounds on P(T >= T(x) - rtol max(|T(x)|, 1)) by the chain, for
// normalized p. grid > 0: one run with this number of bins. grid = 0: the
// lists first (run_lists: exact when they do not stop; at most 40% of
// max_seconds, or kChainListWork operations with no time limit), then runs
// with G = 256, then larger grids until p_upper - p_lower <= tol p_upper.
// The width is about proportional to 1 / G and the cost to G: the next grid
// is the one predicted to reach the tolerance (at least 2 G, at most 16 G),
// and with max_seconds > 0 at most the one predicted to fit in 80% of the
// time left; the runs stop when this is less than 1.5 G. A run
// that reaches max_seconds stops; the result is then the intersection of the
// bounds of the complete runs ([0, 1] if there is none). z: half width of
// the band of S_c, in standard deviations.
inline ChainResult chain_bounds(const std::vector<double> &p,
                                const std::vector<int> &x,
                                const std::string &stat, double lam,
                                double rtol, double max_seconds, double tol,
                                int grid, double z = 12.0) {
  Deadline dl;
  dl.set(max_seconds);
  GofChain ch(p, x, stat, lam, rtol, z);
  ChainResult res;
  if (grid == 0) {
    // lists first: exact when each state has at most kChainLists values of the
    // partial sum; they stop at the first state with more
    Deadline sub;
    if (dl.active)
      sub.set(0.4 * max_seconds);
    const detail_ordered::ListOut r =
        ch.run_lists(kChainLists, res.work, sub, dl.active ? 0 : kChainListWork);
    if (!r.stopped) {
      // complete: no value was merged, so the width is the mass of the sums at
      // the threshold (ties) and of the cuts, and the bins cannot reduce it
      res.exact = r.exact;
      res.lower = r.exact ? r.hi : std::min(1.0, r.lo * (1.0 - 1e-10));
      res.upper = r.exact ? r.hi : std::min(1.0, r.hi * (1.0 + 1e-10));
      return res;
    }
  }
  int G = grid > 0 ? grid : 256;
  for (;;) {
    const auto t1 = std::chrono::steady_clock::now();
    std::pair<double, double> b;
    try {
      b = ch.run(G, res.work, dl);
    } catch (const ChainStop &) {
      break;
    }
    const double dt = std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - t1)
                          .count();
    res.lower = std::max(res.lower, b.first);
    res.upper = std::min(res.upper, b.second);
    res.grid = G;
    if (grid > 0 || res.upper - res.lower <= tol * res.upper ||
        G >= (1 << 24))
      break;
    // next grid: the width is about proportional to 1 / G, the cost to G.
    // Aim at the tolerance (with 30% more), at most 16 G, and at most what
    // fits in 80% of the time left.
    const double need = 1.3 * (res.upper - res.lower) / (tol * res.upper);
    double f = std::min(16.0, std::max(need, 2.0));
    if (dl.active)
      f = std::min(f, 0.8 * dl.left() / std::max(dt, 1e-6));
    if (f < 1.5)
      break;
    G = static_cast<int>(std::min<double>(G * f, 1 << 24));
  }
  return res;
}

// ─── Public API ─────────────────────────────────────────────────────

inline std::vector<double> checked_probs(const std::vector<double> &p_raw,
                                         const char *name) {
  if (p_raw.size() < 2)
    throw std::runtime_error(std::string(name) +
                             " must have at least 2 categories");
  for (double v : p_raw)
    if (!(v > 0.0) || !std::isfinite(v))
      throw std::runtime_error(std::string("all entries of ") + name +
                               " must be positive");
  return stabilize_probs(p_raw);
}

// About log(number of outcomes y with X^2(y) < max(X^2(x), 1)): the lattice
// points of an ellipsoid of dimension k - 1, volume
// V_{k-1} r^(k-1) sqrt(prod_i n p_i / n), r^2 = X^2(x). The other statistics
// have about the same sets {T < T(x)}.
inline double log_sublevel_count(const std::vector<double> &p,
                                 const std::vector<int> &x, int n) {
  const int d = static_cast<int>(p.size());
  double x2 = 0.0, lv = -0.5 * std::log(static_cast<double>(n));
  for (int i = 0; i < d; ++i) {
    const double m = n * p[i];
    x2 += (x[i] - m) * (x[i] - m) / m;
    lv += 0.5 * std::log(m);
  }
  const double h = 0.5 * (d - 1);
  return lv + h * std::log(3.141592653589793) - std::lgamma(h + 1.0) +
         h * std::log(std::max(x2, 1.0));
}

// Predicted time of the meet in the middle (k >= 6), in seconds: it lists
// about 12 N^0.6 points (N = log_sublevel_count; fit for k = 6 to 12, the
// factor is 3.5 to 13), 5e7 points per second. 0 for k < 6 (no prediction).
inline double predicted_exact_seconds(const std::vector<double> &p,
                                      const std::vector<int> &x, int n) {
  if (static_cast<int>(p.size()) < kMitmMinK)
    return 0.0;
  return 12.0 * std::exp(0.6 * log_sublevel_count(p, x, n)) / 5e7;
}

// The exact methods (rows, mitm), p normalized. Throws ExactStop at the
// deadline dl (if not null).
inline PValueResult exact_pvalue(const std::vector<double> &p,
                                 const std::vector<int> &x, int n,
                                 const std::string &stat, double lam,
                                 const std::string &method, double theta,
                                 double rtol, const Deadline *dl) {
  const int d = static_cast<int>(p.size());
  static thread_local MitmSum m;
  struct Reset {  // m is reused: remove the deadline at the end
    MitmSum &m;
    ~Reset() { m.deadline = nullptr; }
  } reset{m};
  m.deadline = dl;
  // threshold T(x) - tau, with T(x) summed in the original order as in
  // pvalue_rows_impl
  auto threshold = [&]() {
    std::vector<int> order(d), sorted_of(d);
    for (int i = 0; i < d; ++i)
      order[i] = i;
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return p[a] > p[b]; });
    for (int c = 0; c < d; ++c)
      sorted_of[order[c]] = c;
    double t_obs = m.offset;
    for (int i = 0; i < d; ++i)
      t_obs += m.g(sorted_of[i], x[i]);
    return t_obs - rtol * std::max(std::abs(t_obs), 1.0);
  };
  PValueResult r;
  const bool mitm = use_mitm(method, d);
  double thresh = 0.0;
  if (!mitm) {
    r = pvalue_rows_impl(p, x, stat, lam, theta, rtol, dl);
  } else {
    m.setup(p, nullptr, n, stat, lam);
    thresh = threshold();
    int64_t size = 0;
    const double pv = 1.0 - m.mass(thresh, size, theta);
    r = make_pvalue(pv > 0.0 ? pv : 0.0, m.stopped, size, size);
  }
  // p = 1 - P(S) has an absolute error of a few 1e-16: for small p, sum
  // the tail directly (full relative precision).
  if (r.pvalue < kTailSwitch && !r.below_theta && (mitm || d > kRowsTailMaxK)) {
    if (!mitm) {
      m.setup(p, nullptr, n, stat, lam);
      thresh = threshold();
    }
    int64_t size = 0;
    r.pvalue = m.tail_exact(thresh, r.pvalue, size);
    r.outcomes += size;
    r.evaluations += size;
  }
  r.method = mitm ? "mitm" : "rows";
  return r;
}

inline PValueResult chain_pvalue(const std::vector<double> &p,
                                 const std::vector<int> &x,
                                 const std::string &stat, double lam,
                                 double rtol, double max_seconds, double tol) {
  const ChainResult c =
      chain_bounds(p, x, stat, lam, rtol, max_seconds, tol, 0);
  PValueResult r = make_pvalue(c.upper, false, 0, c.work);
  r.exact = c.exact;
  r.p_lower = c.lower;
  r.p_upper = c.upper;
  r.method = "chain";
  r.grid = c.grid;
  return r;
}

// P-value P(T(X) >= T(x) - tau) for X ~ Mult(n, p), n = sum(x),
// tau = rtol * max(|T(x)|, 1).
//
// method: "rows", "mitm" (meet in the middle), "bb" (the branch and bound
// of Bejerano et al., for benchmarks): exact. "chain": certified bounds
// p_lower <= p <= p_upper (exact = false, pvalue = p_upper), refined until
// p_upper - p_lower <= tol * p_upper or until max_seconds (if > 0).
// "auto": rows for k < 6, meet in the middle from k = 6; with
// max_seconds > 0, the rule is:
//   1. if the predicted time of the exact method (predicted_exact_seconds,
//      k >= 6) is above max_seconds, the chain has all the time;
//   2. else the exact method has max_seconds / 2; if it does not end (or
//      it needs too much memory), the chain has the time that is left.
// With max_seconds = 0 (the default), "auto" is exact, with no time limit.
//
// With theta > 0, a Chernoff bound is computed first; if it is below theta
// it is returned (below_theta, exact = false); the rows method may also
// stop early and only report p < theta.
inline PValueResult pvalue_impl(const std::vector<double> &p_raw,
                           const std::vector<int> &x,
                           const std::string &stat = "chisq",
                           double lam = 2.0 / 3.0,
                           const std::string &method = "auto",
                           double theta = 0.0, double rtol = 1e-8,
                           double max_seconds = 0.0, double tol = 1e-3) {
  const std::vector<double> p = checked_probs(p_raw, "p");
  if (x.size() != p.size())
    throw std::runtime_error("x and p must have the same length");
  long long n = 0;
  for (int v : x) {
    if (v < 0)
      throw std::runtime_error("counts must be nonnegative");
    n += v;
  }
  if (n <= 0)
    throw std::runtime_error("the counts must sum to a positive n");
  if (n > 100000000LL)
    throw std::runtime_error("n must be at most 1e8");
  if (!(max_seconds >= 0.0) || !(tol > 0.0))
    throw std::runtime_error("need max_seconds >= 0 and tol > 0");
  auto finish = [](PValueResult r) {
    if (r.below_theta) {  // only p < theta is known
      r.exact = false;
      r.p_lower = 0.0;
      r.p_upper = r.pvalue;
    } else if (r.exact) {
      r.p_lower = r.p_upper = r.pvalue;
    }
    return r;
  };
  if (method == "bb") {
    PValueResult r = pvalue_bb_impl(p, x, stat, lam, rtol);
    r.method = "bb";
    return finish(r);
  }
  if (method != "auto" && method != "rows" && method != "mitm" &&
      method != "chain")
    throw std::runtime_error(
        "method must be 'auto', 'rows', 'mitm', 'chain' or 'bb'");
  const int d = static_cast<int>(p.size());
  const int ni = static_cast<int>(n);
  if (theta > 0.0) {  // a certified bound below theta is enough
    StatTerms tt;
    tt.init(stat, p.data(), d, ni, lam);
    double t_obs = tt.offset;
    for (int i = 0; i < d; ++i)
      t_obs += tt(i, x[i]);
    const double lb = log_tail_bound(
        p, ni, t_obs - rtol * std::max(std::abs(t_obs), 1.0), stat, lam);
    if (lb < std::log(theta)) {
      PValueResult r = make_pvalue(std::exp(lb), true, 0, 0);
      r.exact = false;
      r.p_lower = 0.0;
      r.p_upper = r.pvalue;
      r.method = "chernoff";
      return r;
    }
  }
  if (method == "chain")
    return chain_pvalue(p, x, stat, lam, rtol, max_seconds, tol);
  if (method != "auto" || max_seconds <= 0.0)
    return finish(exact_pvalue(p, x, ni, stat, lam, method, theta, rtol,
                               nullptr));
  Deadline all, half;
  all.set(max_seconds);
  if (predicted_exact_seconds(p, x, ni) <= max_seconds) {
    half.set(0.5 * max_seconds);
    try {
      return finish(
          exact_pvalue(p, x, ni, stat, lam, method, theta, rtol, &half));
    } catch (const ExactStop &) {
    } catch (const std::bad_alloc &) {
    } catch (const std::length_error &) {
    }
  }
  return chain_pvalue(p, x, stat, lam, rtol, std::max(all.left(), 1e-3), tol);
}

inline PValueResult pvalue(const std::vector<double> &p_raw,
                           const std::vector<int> &x,
                           const std::string &stat = "chisq",
                           double lam = 2.0 / 3.0,
                           const std::string &method = "auto",
                           double theta = 0.0, double rtol = 1e-8,
                           double max_seconds = 0.0, double tol = 1e-3) {
  try {
    return pvalue_impl(p_raw, x, stat, lam, method, theta, rtol, max_seconds,
                       tol);
  } catch (const std::bad_alloc &) {
  } catch (const std::length_error &) {
  }
  throw std::runtime_error(
      "the computation needs too much memory (too many outcomes for this k, "
      "n and threshold); pass max_seconds > 0 (or method = 'chain') to get "
      "certified bounds, or theta > 0 to get only p < theta");
}

// P(T(X) < t) for X ~ Mult(n, p).
inline double cdf(const std::vector<double> &p_raw, int n, double t,
                  const std::string &stat = "chisq", double lam = 2.0 / 3.0,
                  const std::string &method = "auto") {
  const std::vector<double> p = checked_probs(p_raw, "p");
  if (n <= 0)
    throw std::runtime_error("n must be positive");
  if (!use_mitm(method, static_cast<int>(p.size())))
    return sublevel_impl(p_raw, n, t, stat, lam).mass;
  MitmSum m;
  m.setup(p, nullptr, n, stat, lam);
  int64_t size = 0;
  return m.mass(t, size);
}

// Smallest t with P(T(X) >= t) <= alpha, for X ~ Mult(n, p).
inline double critical_value(const std::vector<double> &p_raw, int n,
                             double alpha, const std::string &stat = "chisq",
                             double lam = 2.0 / 3.0,
                             const std::string &method = "auto") {
  const std::vector<double> p = checked_probs(p_raw, "p");
  if (n <= 0)
    throw std::runtime_error("n must be positive");
  if (!(alpha > 0.0 && alpha < 1.0))
    throw std::runtime_error("alpha must be in (0, 1)");
  const double scale = stat == "prob" ? 1.0 : 2.0;
  const int d = static_cast<int>(p.size());
  if (!use_mitm(method, d)) {
    SublevelScan s;
    std::vector<int> order;
    scan_setup(s, order, p, n, stat, lam, 0.0);
    const double t = critical_level(s, alpha, scale, 200).t;
    return t + 1e-9 * (1.0 + std::abs(t));  // away from the value of T below
  }
  MitmSum m;
  m.setup(p, nullptr, n, stat, lam);
  auto mass_at = [&](double t, int64_t &size) { return m.mass(t, size); };
  const double t = level_search(mass_at, d, m.t_min, alpha, scale, 200).t;
  return t + 1e-9 * (1.0 + std::abs(t));  // away from the value of T below
}

// P_q(T_p(X) >= t) for X ~ Mult(n, q), T computed with p: the power at q of
// the test of the null p that rejects when T >= t.
inline double power(const std::vector<double> &p_raw,
                    const std::vector<double> &q_raw, int n, double t,
                    const std::string &stat = "chisq",
                    double lam = 2.0 / 3.0,
                    const std::string &method = "auto") {
  const std::vector<double> p = checked_probs(p_raw, "p");
  const std::vector<double> q = checked_probs(q_raw, "q");
  if (q.size() != p.size())
    throw std::runtime_error("q must have the same length as p");
  if (n <= 0)
    throw std::runtime_error("n must be positive");
  const int d = static_cast<int>(p.size());
  MitmSum m;
  double pw;
  int64_t size = 0;
  if (!use_mitm(method, d)) {
    const SublevelResult r =
        sublevel_impl(p_raw, n, t, stat, lam, q_raw, d <= kRowsTailMaxK);
    if (r.tail >= 0.0)
      return r.tail;
    pw = r.mass < 1.0 ? 1.0 - r.mass : 0.0;
    if (pw < kTailSwitch)
      m.setup(p, &q, n, stat, lam);
  } else {
    m.setup(p, &q, n, stat, lam);
    const double mass = m.mass(t, size);
    pw = mass < 1.0 ? 1.0 - mass : 0.0;
  }
  if (pw < kTailSwitch)  // small power: sum the tail directly
    pw = m.tail_exact(t, pw, size);
  return pw;
}

// The most probable outcomes: a set {-log P(X = y) < t} with mass in
// [1 - eps, 1 - eps/2], listed by the rows method. For any f with
// 0 <= f <= 1, sum_y f(y) P(y) <= E f(X) <= sum_y f(y) P(y) + 1 - mass.
// x holds the outcomes one after the other (k counts each, original order).
struct HighMassResult {
  std::vector<int> x;
  std::vector<double> prob;
  double mass, level;
  int passes;
};

inline HighMassResult high_mass(const std::vector<double> &p_raw, int n,
                                double eps, int64_t max_outcomes = 10000000) {
  const std::vector<double> p = checked_probs(p_raw, "p");
  if (n <= 0)
    throw std::runtime_error("n must be positive");
  if (!(eps > 0.0 && eps < 1.0))
    throw std::runtime_error("eps must be in (0, 1)");
  // Size estimate, before any pass: the outcomes with X^2 <= r^2, r^2 the
  // (1 - eps) quantile of chi2(k-1), are about V_{k-1} r^(k-1)
  // sqrt(prod_i m_i / n) (lattice points of an ellipsoid).
  const int d = static_cast<int>(p.size());
  {
    const double a = 0.5 * (d - 1);
    double z = std::log(1.0 / eps);
    for (int i = 0; i < 20; ++i)
      z = std::max(0.1, std::log(1.0 / eps) + (a - 1.0) * std::log(z) -
                            std::lgamma(a));
    double lest = a * std::log(2.0 * z) + a * std::log(3.141592653589793) -
                  std::lgamma(a + 1.0) - 0.5 * std::log(double(n));
    for (double pi : p)
      lest += 0.5 * std::log(n * pi);
    if (lest > std::log(10.0 * static_cast<double>(max_outcomes)))
      throw std::runtime_error(
          "high_mass: more outcomes than max_outcomes (estimate " +
          std::to_string(static_cast<long long>(std::exp(std::min(lest, 60.0)))) +
          ")");
  }
  SublevelScan s;
  std::vector<int> order;
  scan_setup(s, order, p, n, "prob", 0.0, 0.0);
  LevelResult lv = critical_level(s, eps, 1.0, 200, 0.5 * eps);
  if (lv.size > max_outcomes)
    throw std::runtime_error("high_mass: more outcomes than max_outcomes");
  HighMassResult r;
  r.x.reserve(static_cast<size_t>(lv.size) * d);
  r.prob.reserve(static_cast<size_t>(lv.size));
  s.mass = s.mass_comp = 0.0;
  s.popped = 0;
  s.stop = false;
  s.hint_lo = s.hint_hi = -1;
  s.binom.forget_seen();
  scan_set_threshold(s, lv.t);
  s.cur.assign(s.d, 0);
  s.order_of = order.data();
  s.out_x = &r.x;
  s.out_p = &r.prob;
  s.max_out = max_outcomes;
  s.rec(s.d - 1, n, 0.0, cached_tables().h[n]);
  s.out_x = nullptr;
  s.out_p = nullptr;
  r.mass = s.mass + s.mass_comp;
  r.level = lv.t;
  r.passes = lv.passes + 1;
  return r;
}

}  // namespace multinomial
}  // namespace exactcounts
