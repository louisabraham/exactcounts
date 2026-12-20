// multinomial.hpp: exact p-values, distribution, critical values and power
// of separable convex test statistics of the multinomial distribution
// (Pearson X^2, log-likelihood ratio G, Cressie-Read, probability), by the
// last-level bypass ("bypass": binomial row sums) and meet in the middle
// ("mitm"), and certified bounds for large n by dynamic programming over the
// cells ("dp": exact lists, then binning). Both exact methods sum the tail
// P(T >= t) directly, in one pass. Part of the header-only library
// exactcounts (Python package `exactcounts`, R package `ExactCounts`).
//
// Method: the paper in paper/ of this repository.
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

#include "control.hpp"
#include "lpmf.hpp"
#include "ordered.hpp"
#include "rxc.hpp"
#include "tail_update.hpp"

namespace exactcounts {
namespace multinomial {

// ─── Log-probabilities ───────────────────────────────────────────

// Probabilities are computed in the form of Loader (2000), as in R's
// dbinom: with m_i = n p_i,
//   log P(X = x) = h(n) - sum_i h(x_i) - sum_i bd0(x_i, m_i),
// h(s) = log(s!) - s log s + s = log(2 pi s)/2 + stirlerr(s) (h(0) = 0),
// bd0(x, m) = x log(x/m) + m - x (lpmf.hpp). All terms are small, so the
// result has an absolute error of a few ulp; the difference of
// log-factorials of size n log n had an error of about ulp(log n!) (2.5e-12
// at n = 3200). The form also normalizes p: it gives Mult(n, p / sum p)
// exactly. Each value of h, log s! and log s costs O(1) and is computed when
// it is needed: there is no table of size n, so a call reads only the values
// in the windows of the counts (O(sqrt n) values for k = 3).
using detail_lpmf::bd0;
using detail_lpmf::hstir;
using detail_lpmf::log_factorial;
using detail_lpmf::stirlerr;

// The binomial law Y_m ~ Bin(m, w), w = a / (a + b), for TailTracker
// (tail_update.hpp). w and v = 1 - w are computed from a and b, so both have
// full relative precision, also when one of them is very small.
struct BinomLaw {
  detail_tails::DD w{0.5, 0.0}, v{0.5, 0.0};
  detail_tails::DD vi{2.0, 0.0}, odds{1.0, 0.0}, oddsi{1.0, 0.0};  // 1 / v, w / v, v / w
  void init(double a, double b) {
    using namespace detail_tails;
    const DD s = two_sum(a, b);
    w = div(DD{a, 0.0}, s);
    v = div(DD{b, 0.0}, s);
    vi = div(s, b);
    odds = div(DD{a, 0.0}, b);
    oddsi = div(DD{b, 0.0}, a);
  }
  int lo(int) const { return 0; }
  int hi(int m) const { return m; }
  static double ratio_eps() { return 0.0; }
  detail_tails::Ratio h(int, int) const { return {w, 1.0}; }
  detail_tails::Ratio ry(int m, int y) const { return {detail_tails::mul(odds, double(m - y)), y + 1.0}; }
  detail_tails::Ratio ryi(int m, int y) const { return {detail_tails::mul(oddsi, y + 1.0), double(m - y)}; }
  detail_tails::Ratio rm(int m, int y) const { return {detail_tails::mul(v, m + 1.0), m + 1.0 - y}; }
  detail_tails::Ratio rmi(int m, int y) const { return {detail_tails::mul(vi, m + 1.0 - y), m + 1.0}; }
  double lpmf(int m, int y) const {
    return hstir(m) - hstir(y) - hstir(m - y) - bd0(y, m * w.hi) - bd0(m - y, m * v.hi);
  }
};

// P(Y_m < e) and P(Y_m > e), summed from the boundary outward by ratios of
// consecutive terms (one exp), until the rest is below 1e-17 of the sum: full
// relative precision for small tails. This is the method TailMethod::Direct,
// a check of TailTracker.
static double binom_lower(const BinomLaw &law, int m, int e) {
  if (e <= 0)
    return 0.0;
  if (e > m)
    return 1.0;
  double t = std::exp(law.lpmf(m, e - 1)), acc = t;
  for (int y = e - 1; y > 0; --y) {
    const double r = static_cast<double>(y) / (m - y + 1) * law.oddsi.hi;
    t *= r;
    acc += t;
    if (r < 1.0 && t * r < (1.0 - r) * acc * 1e-17)
      break;
  }
  return acc;
}
static double binom_upper(const BinomLaw &law, int m, int e) {
  if (e >= m)
    return 0.0;
  if (e < 0)
    return 1.0;
  double t = std::exp(law.lpmf(m, e + 1)), acc = t;
  for (int y = e + 1; y < m; ++y) {
    const double r = static_cast<double>(m - y) / (y + 1) * law.odds.hi;
    t *= r;
    acc += t;
    if (r < 1.0 && t * r < (1.0 - r) * acc * 1e-17)
      break;
  }
  return acc;
}

// ─── Time limits and memory budgets ────────────────────────────────
//
// Deadline, Interrupted, TimeLimit, MemoryLimit: control.hpp.
using Deadline = exactcounts::Deadline;

struct ExactStop {};    // the exact search reached its deadline
struct ExactMemory {};  // the exact search reached its memory budget
struct ChainStop {};    // a run of the chain reached its deadline or memory limit

// ─── Statistics ─────────────────────────────────────────────────────
//
// A separable statistic T(x) = offset + sum_i g_i(x_i), with each g_i
// discrete convex: the probability statistic -log P(X = x), Pearson X^2,
// the log-likelihood ratio G and the Cressie-Read family.

struct PValueResult {
  double pvalue = 0.0;
  bool below_theta = false;  // pvalue is only an upper bound, below theta
  int64_t outcomes = 0;      // outcomes of {T < t} (rows) or points listed (mitm)
  int64_t evaluations = 0;   // evaluations in the searches (rows), points listed (mitm)
  // exact = false for certified bounds (chain, theta): then
  // p_lower <= p <= p_upper and pvalue = p_upper.
  bool exact = true;
  double p_lower = 0.0, p_upper = 0.0;
  std::string method;   // method used: bypass, mitm, dp, chernoff
  std::string note;     // why the result is not exact, or empty
  int grid = 0;         // dp: bins of the last run (0: exact lists)
};

inline PValueResult make_pvalue(double pv, int64_t outcomes,
                                int64_t evaluations) {
  PValueResult r;
  r.pvalue = r.p_lower = r.p_upper = pv;
  r.outcomes = outcomes;
  r.evaluations = evaluations;
  return r;
}

// The terms g_i(t) of the statistic, one at a time. The forms match the R
// package ExactMultinom.
struct StatTerms {
  enum Kind { PROB, CHISQ, LLR, CR } kind = CHISQ;
  std::vector<double> coef;  // log p_i, n p_i, log(n p_i) or (n p_i)^-lam
  double cr_c = 0.0, cr_e = 0.0, offset = 0.0;

  void init(const std::string &stat, const double *p, int d, int n,
            double lam) {
    coef.resize(d);
    const bool cr = stat == "cressie_read";
    if (stat == "prob") {
      kind = PROB;
      for (int i = 0; i < d; ++i)
        coef[i] = std::log(p[i]);
      offset = -log_factorial(n);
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
      if (!(lam > -1.0))
        throw std::invalid_argument("cressie_read needs lambda > -1");
      kind = CR;
      cr_c = 2.0 / (lam * (lam + 1.0));
      cr_e = lam + 1.0;
      for (int i = 0; i < d; ++i)
        coef[i] = std::pow(n * p[i], -lam);
      offset = -cr_c * n;
    } else {
      throw std::invalid_argument(
          "stat must be one of 'chisq', 'llr', 'cressie_read', 'prob'");
    }
  }

  double operator()(int i, int t) const {
    switch (kind) {
    case PROB:
      return log_factorial(t) - t * coef[i];
    case CHISQ:
      return static_cast<double>(t) * t / coef[i];
    case LLR:
      return t > 0 ? 2.0 * t * (std::log(static_cast<double>(t)) - coef[i]) : 0.0;
    default:
      return cr_c * std::pow(static_cast<double>(t), cr_e) * coef[i];
    }
  }
};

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

// ─── The exact methods ──────────────────────────────────────────────
//
// S = {T < t}. Both exact methods (rows and meet in the middle) sum the
// p-value P(T >= t) directly, in one pass, as a sum of positive terms. So
// a small p-value has the same relative precision as a large one.
//
// Order the categories by decreasing p. Take a group of categories, in this
// order. Let F_c(m) be the minimum of the sum of the terms g_i(x_i) of the
// categories of the group up to c, with the sum m of their counts: F_c is
// convex. A recursion fixes the counts of the group from the last category
// to the first one. When the counts after c are fixed, M units are left for
// the categories up to c, and
//   phi(x) = g_c(x) + F_{c-1}(M - x)
// is the smallest sum that the count x_c = x can still give. phi is convex,
// so the values of x_c that can still reach T < t are an interval [a, b].
// The loop on x_c visits the values in [a, b]. The other values have all
// their outcomes in the tail: they add
//   P(counts after c) * P(x_c outside [a, b]),
// where x_c is binomial (M units, w = q_c / (sum of q over the group up to
// c)). Each outcome of the tail is counted one time: at the first loop where
// its count is outside the interval.

// One loop of the recursion: the loop on x_c for one category c. It keeps the
// results of its last call, because the next call has almost the same M and
// the same interval.
struct Level {
  int hm = -1, ha = -1, hb = -1;  // last minimizer and ends (-1: no call yet)
  bool rising = false;            // direction of the last visit
  // P(Y_M < a) and P(Y_M > b), Y_M ~ Bin(M, w). Each tail is changed from the
  // last one (tail_update.hpp).
  detail_tails::TailTracker<BinomLaw> below, above;
  int64_t work = 0;

  // w = q_c / (q_c + q_before), q_before: sum of q over the group before c
  void init(double q_c, double q_before) {
    below.law.init(q_c, q_before);
    above.law.init(q_c, q_before);
    above.upper = true;
    restart();
  }
  // Forget the last call, at the start of a pass.
  void restart() {
    hm = ha = hb = -1;
    rising = false;
    below.reset();
    above.reset();
  }
  // [a, b] = the values x in [lo, hi] with f(x) < lim, for a convex f.
  // Returns false if there are none. The search for the minimizer of f and
  // the searches for the two ends are those of the r x c tables (rxc.hpp):
  // they start from the last result, with steps 1, 2, 4, ..., then bisection.
  // guess: start of the first search.
  template <class Fn>
  bool interval(const Fn &f, int lo, int hi, int guess, double lim, int &a,
                int &b) {
    if (lo > hi)
      return false;
    const int m = detail_rxc::argmin(f, lo, hi, hm >= 0 ? hm : guess);
    hm = m;
    if (!(f(m) < lim))
      return false;
    ha = detail_rxc::down_end(f, lo, m, lim, ha >= 0 ? ha : m);
    hb = detail_rxc::up_end(f, m, hi, lim, hb >= 0 ? hb : m);
    a = ha + 1;
    b = hb - 1;
    return true;
  }
  // P(Y_M < a) + P(Y_M > b)
  double outside(int M, int a, int b) {
    if (tail_method_option == TailMethod::Direct)
      return binom_lower(below.law, M, a) + binom_upper(above.law, M, b);
    return below.get(M, a - 1, work) + above.get(M, b + 1, work);
  }
  // Calls fn(x) for x in [a, b], up and down in turn. So the last call of
  // this loop and the first call of the next loop are close, and the tails
  // of the inner loops move by a few terms only.
  template <class Fn>
  void visit(int a, int b, Fn fn) {
    rising = !rising;
    if (rising)
      for (int x = a; x <= b; ++x)
        fn(x);
    else
      for (int x = b; x >= a; --x)
        fn(x);
  }
};

// ─── Rows ───────────────────────────────────────────────────────────
//
// All the categories are in one group. The recursion stops at x_1: when
// x_2, ..., x_{d-1} are fixed, the outcomes form a row (x_0 = M - x_1), and
// the row adds P(row) * P(x_1 outside [a, b]). The work is the number of
// rows that meet {T < t}: O(n^((d-2)/2)) at a fixed level.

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
  double offset, limit_exact, margin;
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
  // LGT[c * len + t] = lg_eval(c, t), in the windows of GT, for c >= 2;
  // RT[m] = merged_term(1, m), for m in the window of F_1.
  std::unique_ptr<double[]> LGT, RT;
  std::vector<int> glo, ghi, flo, fhi;
  std::vector<int> gflo, gfhi;  // part of GT already filled
  std::vector<int> xstar;       // a minimizer of T (sorted categories)
  double tstar = 0.0;           // sum_c g_c(xstar_c) = T(x*) - offset
  bool empty = false;           // S has no point
  GroupAlloc wa, wb;            // buffers of the walks of prepare()
  std::vector<double> mq; // n q_c (means of the counts)
  std::vector<double> pr; // q_c: the probabilities are those of Mult(n, q),
                          // q = p by default (q != p: power of the test)
  std::vector<double> PRc;  // q_0 + ... + q_c
  std::vector<double> p;  // sorted probabilities
  std::vector<double> P;  // P[c] = p[0] + ... + p[c]
  std::vector<Level> lev;  // lev[c]: the loop on x_c (c = 1: the rows)
  detail_rxc::Neu tail;    // P(T >= t)
  int64_t outcomes = 0, evaluated = 0;
  const Deadline *deadline = nullptr;  // throws ExactStop when passed
  int64_t tick = 0;
  void check_time() {
    if ((++tick & 1023) == 0) {
      check_interrupt();
      if (deadline && deadline->passed())
        throw ExactStop();
    }
  }
  // Listing (high_mass): when out_x is set, row() appends each outcome
  // of the set (original category order) and its probability.
  std::vector<int> cur;            // counts of the sorted categories
  const int *order_of = nullptr;   // original index of sorted category c
  std::vector<int> *out_x = nullptr;
  std::vector<double> *out_p = nullptr;
  int64_t max_out = 0;

  double g(int c, int t) const { return GT[c * len + t]; }
  double f(int c, int m) const { return FT[c * len + m]; }
  // log-probability term of x_c = t (Loader's form, see LogTables): the
  // sum of h(n) and these terms over the cells is log P(X = x).
  double lg_eval(int c, int t) const { return -bd0(t, mq[c]) - hstir(t); }
  double lg(int c, int t) const { return LGT[c * len + t]; }
  // the same term for the merged cell x_0 + ... + x_c = M
  double merged_term(int c, int M) const { return -bd0(M, n * PRc[c]) - hstir(M); }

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
    empty = !(tstar < lim);
    if (empty)
      return;
    for (int c = 0; c + 1 < d; ++c) {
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
      auto fill = [&](int from, int to) {
        for (int t = from; t <= to; ++t)
          GT[c * len + t] = terms(c, t);
        for (int t = from; c > 1 && t <= to; ++t)
          LGT[c * len + t] = lg_eval(c, t);
      };
      if (gflo[c] > gfhi[c]) {
        fill(lo, hi);
        gflo[c] = lo;
        gfhi[c] = hi;
      } else {  // both ranges contain xstar[c]: the union is an interval
        fill(lo, gflo[c] - 1);
        fill(gfhi[c] + 1, hi);
        gflo[c] = std::min(gflo[c], lo);
        gfhi[c] = std::max(gfhi[c], hi);
      }
    }
    // rows: M = x_0 + x_1 is in the window of F_1 (or M = n for d = 2)
    const int rlo = d > 2 ? flo[1] : n, rhi = d > 2 ? fhi[1] : n;
    for (int m = rlo; m <= rhi; ++m)
      RT[m] = merged_term(1, m);
  }

  // Start of the first search of the minimizer of phi.
  int guess(int c, int M) const {
    return static_cast<int>(M * (p[c] / P[c]) + 0.5);
  }

  // The row with x_0 + x_1 = M: partT and partLP are the sums of the terms
  // and of the log-probability terms of x_2, ..., x_{d-1}.
  void row(int M, double partT, double partLP) {
    check_time();
    auto psi = [&](int y) {
      ++evaluated;
      return g(1, y) + g(0, M - y);
    };
    const double w = std::exp(partLP + RT[M]);
    int a, b;  // y = x_1 and M - y = x_0 are in their windows
    if (!lev[1].interval(psi, std::max(glo[1], M - ghi[0]),
                         std::min(ghi[1], M - glo[0]), guess(1, M),
                         limit_exact - partT, a, b)) {
      tail.add(w);
      return;
    }
    tail.add(w * lev[1].outside(M, a, b));
    outcomes += b - a + 1;
    if (out_x)
      list_row(M, a, b, partLP);
  }
  void list_row(int M, int a, int b, double partLP) {
    if (static_cast<int64_t>(out_p->size()) + (b - a + 1) > max_out)
      throw MemoryLimit("more outcomes than max_outcomes; increase max_outcomes or eps");
    for (int y = a; y <= b; ++y) {
      cur[1] = y;
      cur[0] = M - y;
      out_x->resize(out_x->size() + d);
      int *x = out_x->data() + out_x->size() - d;
      for (int c = 0; c < d; ++c)
        x[order_of[c]] = cur[c];
      out_p->push_back(std::exp(partLP + lg_eval(1, y) + lg_eval(0, M - y)));
    }
  }

  // The loop on x_c, with M units left for x_0, ..., x_c. The loops have the
  // limit t + margin, the rows have t: rounding errors of the tables F_c
  // cannot remove a point of S.
  void rec(int c, int M, double partT, double partLP) {
    if (c == 1) {
      row(M, partT, partLP);
      return;
    }
    auto phi = [&](int x) {
      ++evaluated;
      return g(c, x) + f(c - 1, M - x);
    };
    const double w = std::exp(partLP + merged_term(c, M));
    int a, b;  // x = x_c is in its window, and M - x in the window of F_{c-1}
    if (!lev[c].interval(phi, std::max(glo[c], M - fhi[c - 1]),
                         std::min(ghi[c], M - flo[c - 1]), guess(c, M),
                         limit_exact + margin - partT, a, b)) {
      tail.add(w);
      return;
    }
    tail.add(w * lev[c].outside(M, a, b));
    lev[c].visit(a, b, [&](int x) {
      if (out_x)
        cur[c] = x;
      rec(c - 1, M - x, partT + g(c, x), partLP + lg(c, x));
    });
  }

  // P(T >= thresh)
  double tail_at(double thresh) {
    limit_exact = thresh - offset;
    margin = 1e-9 * (1.0 + std::abs(thresh) + std::abs(offset));
    prepare(limit_exact + margin);
    tail = detail_rxc::Neu();
    outcomes = evaluated = 0;
    for (Level &l : lev)
      l.restart();
    if (empty)
      return 1.0;
    rec(d - 1, n, 0.0, hstir(n));
    return std::min(1.0, tail.val());
  }
};

// Setup of the scan (everything except the threshold). order[c] is the
// original index of sorted category c. The windows of g_c and F_c start
// empty: setup costs O(k log k).
static void scan_setup(SublevelScan &s, std::vector<int> &order,
                       const std::vector<double> &p_in, int n,
                       const std::string &stat, double lam,
                       const std::vector<double> *q_in = nullptr) {
  const int d = static_cast<int>(p_in.size());

  order.resize(d);
  for (int i = 0; i < d; ++i)
    order[i] = i;
  std::stable_sort(order.begin(), order.end(),
                   [&](int a, int b) { return p_in[a] > p_in[b]; });

  s.d = d;
  s.n = n;
  s.p.resize(d);
  s.P.resize(d);
  s.pr.resize(d);
  s.PRc.resize(d);
  s.mq.resize(d);
  s.lev.resize(d);
  for (int c = 0; c < d; ++c) {
    const int src = order[c];
    s.p[c] = p_in[src];
    s.P[c] = (c > 0 ? s.P[c - 1] : 0.0) + p_in[src];
    s.pr[c] = q_in ? (*q_in)[src] : p_in[src];
    s.PRc[c] = (c > 0 ? s.PRc[c - 1] : 0.0) + s.pr[c];
    s.mq[c] = n * s.pr[c];
    if (c > 0)
      s.lev[c].init(s.pr[c], s.PRc[c - 1]);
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
}

// ─── Critical value ─────────────────────────────────────────────────
//
// The smallest level t with P(T >= t) <= alpha, by passes of an exact method
// on one set of tables. First guess: T - T_min is about G/2
// for the probability statistic and about G for the others, with
// G ~ chi2(k-1), whose tail at G = 2s is about s^(a-1) e^-s / Gamma(a),
// a = (k-1)/2. Then secant steps on log P(T >= t) until a bracket is found,
// and bisection of the bracket to machine precision.

struct LevelResult {
  double t, tail;
  int64_t size;
  int passes;
};

// With accept > 0, the search also stops at the first level whose tail is
// in [accept, eps] (used by high_mass, which needs no exact level).
// tail_at(t, size) returns P(T >= t) and sets size to the number of outcomes
// of {T < t} (or another measure of work).
template <class TailFn>
static LevelResult level_search(TailFn tail_at, int d, double t_min,
                                double eps, double scale, int max_iter,
                                double accept = 0.0) {
  int passes = 0;
  int64_t size = 0;
  const double log_target = std::log(eps * std::sqrt(0.5));
  const double a = 0.5 * (d - 1);
  double z = -log_target;
  for (int i = 0; i < 20; ++i)
    z = std::max(0.1, -log_target + (a - 1.0) * std::log(z) - std::lgamma(a));
  double t = t_min + scale * z;

  // No infinities or NaNs as markers: some builds use -ffast-math.
  bool have_hi = false, have_prev = false;
  double lo = t_min, hi = 0.0, tail_hi = 0.0;
  int64_t size_hi = 0;
  double t_prev = 0.0, g_prev = 0.0;
  for (int it = 0; it < max_iter; ++it) {
    ++passes;
    const double tail = tail_at(t, size);
    if (tail <= eps) {
      have_hi = true;
      hi = t;
      tail_hi = tail;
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
      // The tail did not fall: a flat part of the law of T (for example
      // above a category with a very small probability, where T jumps to
      // very large values). At least double the last step.
      if (have_prev && !(g < g_prev))
        next = std::max(next, t + 2.0 * (t - t_prev));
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
  return {hi, tail_hi, size_hi, passes};
}

static LevelResult critical_level(SublevelScan &s, double eps, double scale,
                                  int max_iter, double accept = 0.0) {
  auto tail_at = [&](double t, int64_t &size) {
    const double tail = s.tail_at(t);
    size = s.outcomes;
    return tail;
  };
  return level_search(tail_at, s.d, s.offset + s.tstar, eps, scale, max_iter,
                      accept);
}

// ─── Meet in the middle ─────────────────────────────────────────────
//
// Categories sorted by decreasing p, split into A = [0, a) and B = [a, d),
// a = ceil(d/2). S_A is the sum of the counts of A. Given S_A = r, the two
// groups are independent. T_A and T_B are the sums of the terms g_i of each
// group, and F_A(r) and F_B(n - r) are their smallest values.
//
// For each r, we list the points of A with T_A + F_B < lim and the points of
// B with T_B + F_A < lim (lim = t - offset). An outcome with a point that is
// not listed is in the tail. Let q_A be the probability, given r, of the
// points of A that are not listed, and q_B the same for B. Then
//   P(T >= t) = sum_r P(S_A = r) [ q_A + sum_{x_A listed} P(x_A | r)
//       ( q_B + sum_{x_B listed, T_B >= lim - T_A} P(x_B | r) ) ].
// The values of r with F_A + F_B >= lim have all their outcomes in the tail:
// they are the values outside an interval, because F_A(r) + F_B(n - r) is
// convex in r. q_A and q_B are sums of binomial tails (see "The exact
// methods"), and the last sum is a cumulative sum from the end of the list of
// B, sorted by T_B. So all the terms are positive. Cost
// O(n^(ceil(d/2)/2) log n) at a fixed level, against O(n^((d-2)/2)) for the
// rows: a smaller exponent from d = 6, the same one for d = 4 and 5.

// "auto" uses meet in the middle from this k. Measured (one thread, n = 20 to
// 3000, p from 0.5 to 1e-6): for k = 5, meet in the middle takes 0.35 to 0.8
// times the time of the rows; for k = 4, 1.0 to 1.2 times.
constexpr int kMitmMinK = 5;

// Memory budget of meet in the middle: the points of B listed for one value
// of S_A (48 bytes each with the index: 800 MB). Above it, the search throws
// ExactMemory.
constexpr size_t kMitmMaxPoints = size_t(1) << 24;

struct MitmSum {
  int d = 0, n = 0, a = 0, len = 0;
  const Deadline *deadline = nullptr;  // throws ExactStop when passed
  size_t max_points = kMitmMaxPoints;  // throws ExactMemory above
  int64_t tick = 0;
  void check_time() {
    if ((++tick & 4095) == 0) {
      check_interrupt();
      if (deadline && deadline->passed())
        throw ExactStop();
    }
  }
  StatTerms terms;
  double offset = 0.0, t_min = 0.0;
  std::vector<double> GT;    // g_c(s), sorted categories
  std::vector<double> F;     // F[c * len + r]: smallest sum of the terms of
                             // the categories from the start of c's group to c
  std::vector<double> share; // p_c / (sum of p over the group up to c)
  // Conditional probabilities given the total of the group: mu[c] =
  // q_c / Q_group, and mu[d + c] is the sum of mu over the group up to c (the
  // merged cell of these categories).
  std::vector<double> mu;
  // ew(c, s, R) = exp(-bd0(s, R mu_c) - h(s)), cached: valid if stamp ==
  // R. The probability of a point of a group with total R is exp(h(R))
  // times the product of these factors (Loader's form, see LogTables): a
  // product of a few factors of moderate size, with no exp per point.
  std::vector<double> ewv;
  std::vector<int> stamp;
  double ew(int c, int s, int R) {
    const size_t i = static_cast<size_t>(c) * len + s;
    if (stamp[i] != R) {
      stamp[i] = R;
      ewv[i] = std::exp(-bd0(s, R * mu[c]) - hstir(s));
    }
    return ewv[i];
  }
  double QAn = 0.0, QBn = 0.0;  // Q_A / (Q_A + Q_B) and Q_B / (Q_A + Q_B)
  std::vector<Level> lev;  // lev[c]: the loop on x_c
  Level top;               // the loop on S_A
  std::vector<std::pair<double, double>> PB;  // points of B: (T_B, prob)

  double g(int c, int s) const { return GT[static_cast<size_t>(c) * len + s]; }
  double f(int c, int r) const { return F[static_cast<size_t>(c) * len + r]; }
  // smallest sum of all the terms, given S_A = r
  double f_both(int r) const { return f(a - 1, r) + f(d - 1, n - r); }

  void setup(const std::vector<double> &p_in, const std::vector<double> *q_in,
             int n_, const std::string &stat, double lam) {
    d = static_cast<int>(p_in.size());
    n = n_;
    len = n + 1;
    a = (d + 1) / 2;
    // the tables GT, F, ewv and stamp: 40 bytes per category and count
    if (40.0 * d * len > 2e9)
      throw ExactMemory();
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
    QAn = QA / (QA + QB);
    QBn = QB / (QA + QB);
    top.init(QA, QB);
    ewv.resize(static_cast<size_t>(2 * d) * len);
    stamp.assign(static_cast<size_t>(2 * d) * len, -1);
    mu.resize(2 * d);
    share.resize(d);
    lev.resize(d);
    for (int c = 0; c < d; ++c) {
      const int start = c < a ? 0 : a;
      double ps = 0.0, qs = 0.0;  // sums over the group before c
      for (int i = start; i < c; ++i) {
        ps += p[i];
        qs += q[i];
      }
      const double Q = c < a ? QA : QB;
      mu[c] = q[c] / Q;
      mu[d + c] = (qs + q[c]) / Q;
      share[c] = p[c] / (ps + p[c]);
      if (c > start)
        lev[c].init(q[c], qs);
    }
    auto fb = [&](int r) { return f_both(r); };
    t_min = offset + fb(detail_rxc::argmin(fb, 0, n, static_cast<int>(n * QAn)));
  }

  // Points of the group that ends at category c (start = first category of
  // the group, R = total of the group), with sum M for the categories up to
  // c and sum of terms < lim: calls out(sum of the terms, probability given
  // R). Adds to `skipped` the probability, given R, of the points that are
  // not listed. partW: product of the factors ew of the categories after c,
  // starting at exp(h(R)).
  template <class Out>
  void list(int start, int c, int R, int M, double partT, double partW,
            double lim, double &skipped, Out &out) {
    if (c == start) {
      check_time();
      const double T = partT + g(c, M), w = partW * ew(c, M, R);
      if (T < lim)
        out(T, w);
      else
        skipped += w;
      return;
    }
    auto phi = [&](int s) { return g(c, s) + f(c - 1, M - s); };
    const double w = partW * ew(d + c, M, R);
    int lo, hi;
    if (!lev[c].interval(phi, 0, M, static_cast<int>(M * share[c] + 0.5),
                         lim - partT, lo, hi)) {
      skipped += w;
      return;
    }
    skipped += w * lev[c].outside(M, lo, hi);
    lev[c].visit(lo, hi, [&](int s) {
      list(start, c - 1, R, M - s, partT + g(c, s), partW * ew(c, s, R), lim,
           skipped, out);
    });
  }

  // Index of the points of B for one r: sorted by T_B (counting sort into
  // about |B| buckets of equal width, then a sort inside each bucket, which
  // is cheap unless values are tied), with the cumulative sums of the
  // probabilities from the end. A query "sum of the probabilities with
  // T_B >= v" reads the bucket of v and searches inside it: O(1) expected,
  // O(log) with ties.
  std::vector<std::pair<double, double>> SB;  // (T_B, probability), sorted
  std::vector<int> cnt;                       // bucket j: SB[cnt[j], cnt[j+1])
  std::vector<double> sufB;                   // sufB[i] = sum of SB[i..]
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
    sufB.resize(SB.size() + 1);
    sufB[SB.size()] = 0.0;
    for (size_t i = SB.size(); i-- > 0;)
      sufB[i] = sufB[i + 1] + SB[i].second;
  }
  // sum of the probabilities of the listed points of B with T_B >= v
  double query_B(double v) const {
    if (!(v > blo))
      return sufB[0];
    if (v >= bhi || nb == 0)
      return 0.0;
    const int j = bucket(v);
    int lo = cnt[j], hi = cnt[j + 1];  // first index in [lo, hi) with T >= v
    while (lo < hi) {
      const int mid = (lo + hi) / 2;
      if (SB[mid].first < v)
        lo = mid + 1;
      else
        hi = mid;
    }
    return sufB[lo];
  }
  std::vector<int> pos;

  // P(T >= thresh); size = number of points listed. Group B (the smaller
  // one) is listed and indexed; the points of A are visited one at a time
  // and never stored.
  double tail_at(double thresh, int64_t &size) {
    const double lim = thresh - offset;
    size = 0;
    top.restart();
    for (Level &l : lev)
      l.restart();
    int ra, rb;
    if (!top.interval([&](int r) { return f_both(r); }, 0, n,
                      static_cast<int>(n * QAn), lim, ra, rb))
      return 1.0;
    detail_rxc::Neu total;
    total.add(top.outside(n, ra, rb));
    for (int MA = ra; MA <= rb; ++MA) {
      const int MB = n - MA;
      const double fa = f(a - 1, MA), fb = f(d - 1, MB);
      double qA = 0.0, qB = 0.0, sA = 0.0;
      PB.clear();
      auto pushB = [&](double T, double w) {
        if (PB.size() >= max_points)
          throw ExactMemory();
        PB.push_back({T, w});
      };
      list(a, d - 1, MB, MB, 0.0, std::exp(hstir(MB)), lim - fa, qB, pushB);
      index_B(fb, lim - fa);
      size += static_cast<int64_t>(PB.size());
      auto visitA = [&](double T, double w) {
        ++size;
        sA += w * (qB + query_B(lim - T));
      };
      list(0, a - 1, MA, MA, 0.0, std::exp(hstir(MA)), lim - fb, qA, visitA);
      total.add(std::exp(hstir(n) - hstir(MA) - hstir(MB) - bd0(MA, n * QAn) -
                         bd0(MB, n * QBn)) *
                (qA + sA));
    }
    return std::min(1.0, total.val());
  }
};

// The exact method: "bypass" (the old name "rows" also works), "mitm", or
// "auto" (bypass for k < 5, meet in the middle from k = 5).
static bool use_mitm(const std::string &method, int d) {
  if (method == "mitm")
    return true;
  if (method == "auto")
    return d >= kMitmMinK;
  if (method == "bypass" || method == "rows")
    return false;
  throw std::invalid_argument("method must be 'auto', 'bypass' or 'mitm'");
}

// P(T(X) >= t) for X ~ Mult(n, q), T computed with p (p and q normalized;
// q = nullptr: q = p), by an exact method. The buffers are kept from one call
// to the next: they were a third of the time of a small p-value.
// Throws ExactStop at the deadline dl (if not null).
struct TailResult {
  double tail;
  int64_t outcomes, evaluations;  // see PValueResult
};
static TailResult exact_tail(const std::vector<double> &p,
                             const std::vector<double> *q, int n, double t,
                             const std::string &stat, double lam, bool mitm,
                             const Deadline *dl = nullptr) {
  if (mitm) {
    static thread_local MitmSum m;
    m.deadline = dl;
    m.setup(p, q, n, stat, lam);
    int64_t size = 0;
    const double tail = m.tail_at(t, size);
    return {tail, size, size};
  }
  static thread_local SublevelScan s;
  static thread_local std::vector<int> order;
  s.deadline = dl;
  scan_setup(s, order, p, n, stat, lam, q);
  const double tail = s.tail_at(t);
  return {tail, s.outcomes, s.evaluated};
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
// the log of the bound (at most 0). The tables need 16 k (n + 1) bytes: above
// 2 GB, no bound is computed (returns 0).
inline double log_tail_bound(const std::vector<double> &p, int n, double t,
                             const std::string &stat, double lam) {
  const int d = static_cast<int>(p.size());
  StatTerms terms;
  terms.init(stat, p.data(), d, n, lam);
  const size_t L = static_cast<size_t>(n) + 1;
  if (16.0 * d * L > 2e9)
    return 0.0;
  std::vector<double> lpo(d * L), gv(d * L);
  for (int i = 0; i < d; ++i) {
    const double m = n * p[i], lm = std::log(m);
    for (int y = 0; y <= n; ++y) {
      lpo[i * L + y] = y * lm - m - log_factorial(y);
      gv[i * L + y] = terms(i, y);
    }
  }
  const double lpn = n * std::log(static_cast<double>(n)) - n - log_factorial(n);
  const double tk = t - terms.offset;
  // log of the bound at (s, u), and the tilted mean and variance of sum Y
  auto eval = [&](double sv, double u, double &mean, double &var) {
    check_interrupt();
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
      // At most 50 in size: when the tilted law is almost one point (var
      // near 0, for example Cressie-Read with lam < 0 and a large s), the
      // Newton step can be infinite, and the halvings below never end.
      double step = std::max(-50.0, std::min(50.0, (mean - n) / var));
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
// computed bound of the rounding of the probabilities (see run()).

class GofChain {
 public:
  static constexpr double kRel = 1e-13;    // rounding bound of a term
  static constexpr double kCellCut = 1e-30;  // cells below: uncertain
  static constexpr double kStateCut = 1e-22; // states below: uncertain

  // Memory limit of the dynamic programming, about 1.5 GB in all: the lower
  // bounds of the rest (rest_bytes(n), at most 60%: n <= 3.7e7), the cells
  // of the new states of a run (3 arrays of max_cells doubles, at most 600
  // MB), the FFT array of run_fft (fft_cells complex values, 512 MB) and the
  // lists of run_lists (max_cells / 2 values, and max_cells values of the
  // transition rows).
  static constexpr double kMaxBytes = 1.5e9;
  int k = 0, n = 0;
  double tprime = 0.0, margin = 0.0;
  size_t max_cells = 25000000;  // memory limit of a run: cells of the new
                                // states (3 arrays of this size, 600 MB)
  size_t fft_cells = size_t(1) << 25;  // run_fft: complex cells of the FFT array (512 MB)
  double last_lost = 0.0;       // run, run_fft: the mass cut by the last run
  // Largest fraction of max_cells used by the last run (run or run_fft). The
  // cells grow about as G, so chain_bounds uses it to choose a next grid that fits.
  double mem_use = 0.0;
  // Work of run_fft, in multiply-adds of run (0.22 ns on an Apple M4 Max):
  // one butterfly of the FFT is about 3.8 of them, one multiply-add of the dense
  // direct sums of run_fft about 0.8. The work counts choose the method of a
  // step (run_fft) and of the runs (chain_bounds), so the choice does not
  // depend on the time measured.
  static constexpr double kButterflyCost = 3.8;
  static constexpr double kDenseCost = 0.8;

  GofChain(const std::vector<double> &p, const std::vector<int> &x,
           const std::string &stat, double lam, double rtol,
           double z = 12.0) {
    k = static_cast<int>(p.size());
    for (int v : x)
      n += v;
    if (rest_bytes(n) > 0.6 * kMaxBytes)
      throw MemoryLimit("method 'dp' needs n <= 3.7e7 (memory limit of about 1.5 GB); "
                        "for larger n, the chi-square approximation is accurate");
    max_cells = std::min(max_cells, static_cast<size_t>((kMaxBytes - rest_bytes(n)) / 24.0));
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
    pc.resize(k);
    for (int c = 0; c < k; ++c) {
      double rem = 0.0;
      for (int i = c; i < k; ++i)
        rem += p[ord[i]];
      r[c] = c == k - 1 ? 1.0 : std::min(1.0, p[ord[c]] / rem);
      pc[c] = p[ord[c]];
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
  //
  // Each step has two passes over the sources. The first one finds the
  // range of bins of each destination (and the mass that is cut or surely in
  // the tail); the second one adds the sources to the destinations. So the
  // memory of a step is the cells of the new states (at most max_cells), and
  // not the pairs (source, destination), whose number grows as n.
  //
  // Rounding of the probabilities: a new cell is a sum of at most `fanin`
  // products (weight x cell), all >= 0, so its relative error is at most
  // that of its inputs plus row_rel(n) (the weight) plus gam(fanin + 1)
  // (Higham 2002, eq. 3.4). The sums ext, unc and lost are compensated. The
  // bounds are widened by the sum of these relative errors over the steps.
  std::pair<double, double> run(int G, int64_t &work, const Deadline &dl) {
    namespace d = detail_ordered;
    const double thi = tprime + margin, tlo = tprime - margin;
    mem_use = 0.0;
    if (!(thi > 0.0))
      return {1.0, 1.0};
    const double h = thi / G;
    auto units = [&](double v) {  // floor(v / h), at most G, at least 0
      const double u = v / h;
      if (!(u < G + 1.0))
        return G;
      return std::max(0, static_cast<int>(std::floor(u - 1e-6)));
    };
    detail_rxc::Neu ext, lost, unc;
    double E = 0.0, rel = 0.0;
    std::vector<State> cur{{0, 0, 0, 0, 1.0}}, nxt;
    std::vector<double> V{1.0}, SUF{1.0}, nV;
    std::vector<int> gm, qarr, dlo, dhi, cnt;
    std::vector<size_t> doff;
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
      // pass 1: the bins of each destination [dlo, dhi], its number of sources
      dlo.assign(W, INT_MAX);
      dhi.assign(W, -1);
      cnt.assign(W, 0);
      int widest = 0;
      for (size_t i = 0; i < cur.size(); ++i) {
        if (dl.passed())
          throw ChainStop();
        const State &st = cur[i];
        lost.add(st.mass * row(c, st.s, R));
        widest = std::max(widest, R.hi - R.lo + 1);
        for (int x = R.lo; x <= R.hi; ++x) {
          const double wm = R.f[x - R.lo] * st.mass;
          if (wm < kCellCut) {
            lost.add(wm);
            continue;
          }
          const int t = st.s + x - lo, q = qarr[x - xa0];
          if (st.glo + q > gm[t]) {
            ext.add(wm);
            continue;
          }
          dlo[t] = std::min(dlo[t], st.glo + q);
          dhi[t] = std::max(dhi[t], st.ghi + q);
          ++cnt[t];
        }
      }
      doff.assign(W, 0);
      size_t total = 0;
      int fanin = 1;
      for (int t = 0; t < W; ++t) {
        if (cnt[t] == 0)
          continue;
        dhi[t] = std::min(dhi[t], gm[t]);
        doff[t] = total;
        total += static_cast<size_t>(dhi[t] - dlo[t] + 1);
        fanin = std::max(fanin, cnt[t]);
      }
      mem_use = std::max(mem_use, static_cast<double>(total) / static_cast<double>(max_cells));
      if (total > max_cells)
        throw ChainStop();
      rel += d::row_rel(widest) + d::gam_n(fanin + 1.0);
      nV.assign(total, 0.0);
      // pass 2: the sums, source by source
      for (size_t i = 0; i < cur.size(); ++i) {
        if (dl.passed())
          throw ChainStop();
        const State &st = cur[i];
        row(c, st.s, R);
        for (int x = R.lo; x <= R.hi; ++x) {
          const double w = R.f[x - R.lo];
          if (w * st.mass < kCellCut)
            continue;
          const int t = st.s + x - lo, q = qarr[x - xa0];
          if (st.glo + q > gm[t])
            continue;
          const int gend = std::min(st.ghi, gm[t] - q);
          const int cn = gend - st.glo + 1;
          axpy(nV.data() + doff[t] + (st.glo + q - dlo[t]), V.data() + st.off, w, cn);
          work += cn;
          if (gend < st.ghi)
            ext.add(w * SUF[st.off + (gend + 1 - st.glo)]);
        }
      }
      // the new states: the cells below kCellCut at both ends are cut, and the
      // rows are moved to the start of nV, one after the other
      nxt.clear();
      size_t o = 0;
      for (int t = 0; t < W; ++t) {
        if (cnt[t] == 0)
          continue;
        const double *out = nV.data() + doff[t];
        int first = 0, last = dhi[t] - dlo[t];
        while (first <= last && out[first] < kCellCut)
          lost.add(out[first++]);
        while (last >= first && out[last] < kCellCut)
          lost.add(out[last--]);
        double ms = 0.0;
        for (int g = first; g <= last; ++g)
          ms += out[g];
        if (first > last || ms < kStateCut) {
          lost.add(ms);
          continue;
        }
        const size_t len = static_cast<size_t>(last - first + 1);
        std::memmove(nV.data() + o, out + first, len * sizeof(double));
        nxt.push_back({lo + t, dlo[t] + first, dlo[t] + last, o, ms});
        o += len;
      }
      nV.resize(o);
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
        ext.add(SUF[st.off + (Bhi - st.glo)]);
      for (int g = Blo; g < Bhi; ++g)
        unc.add(V[st.off + (g - st.glo)]);
    }
    rel += d::gam_n(G + 2.0);  // the suffix sums
    last_lost = lost.val();
    const double e = ext.val(), all = e + unc.val() + lost.val();
    return {std::min(1.0, e * (1.0 - rel)), std::min(1.0, all * (1.0 + rel))};
  }

  // ─── The same bins, with one FFT per step ───
  //
  // Poisson form. With Y_c ~ Pois(m_c) independent, m_c = n p_c,
  //   P(X = x) = prod_c P(Y_c = x_c) / P(Pois(n) = n).
  // So the state A_c(s, b) = P(Y_0 + ... + Y_c = s, rounded partial sum = b)
  // (Poisson law, no conditioning) follows from one two-dimensional
  // convolution per step:
  //   A_c(j, b) = sum_x A_{c-1}(j - x, b - q_c(x)) P(Y_c = x).
  // The kernel has one cell per x, at (x, q_c(x)). A state (s, b) has the
  // probability A_c(s, b) w_c(s) for the multinomial law, with
  //   w_c(s) = P(Pois(M_c) = n - s) / P(Pois(n) = n),  M_c = m_{c+1} + ... + m_{k-1}.
  // The weights P(Y_c = x) are near 1 / sqrt(m_c) at the mode: the arrays
  // keep all their digits where the mass is (the weights pi^x / x! would not).
  //
  // One step (c >= 1). The kernel keeps the x with q_c(x) <= G - 1 (an
  // interval [xl_q, xr_q] around the mode, because e_c is convex); the other
  // x are surely in the tail. The destinations j are those of the band of
  // S_c with G - 1 - L_c(n - j) >= 0 in bins ([jl, jr]); the other ones of
  // the band are surely in the tail, and those out of the band are cut. For
  // each state s these parts have binomial probabilities (X_c given
  // S_{c-1} = s is Bin(n - s, r_c)): they go to the lower bound (tail) or to
  // the upper bound only (cut). The rest is the convolution, computed by FFT
  // (or by direct sums when this is cheaper, for example from the first
  // state). Then a cell (j, b) with b > G - 1 - L_c(n - j) is surely in the
  // tail. The last cell is not rounded, as in run().
  //
  // FFT. Cyclic in both directions, with periods N_s and N_g (powers of 2).
  // In b, N_g >= (largest b of the states) + (largest q_c) + 1: no
  // aliasing. In s, the destinations are cut into strips of B_s = N_s - X + 1
  // values (X = number of values of x), and each strip takes the sources
  // that reach it: no aliasing in the strip (overlap-save). Two strips share
  // one complex FFT (real and imaginary parts), because the kernel is real.
  // The kernel spectrum is computed row by row: in s, its rows are sums of
  // P(Y_c = x) times FFT weights, and then one FFT in b.
  //
  // Rounding error of the FFT. The error of an FFT is bounded in norm 2
  // (fft.hpp): with a = the input of the strips, k = the kernel and kappa =
  // the sums of the kernel over x for each b, the computed convolution z'
  // has ||z' - z||_2 <= ||a||_2 K_inf (2 e + sqrt 2 gam(2)) + ||kappa||_2 e'
  // min(sqrt(N_g) ||a||_2, ||a||_1) (to first order), with e the error of the
  // two passes, e' that of the kernel rows, K_inf >= sum_x P(Y_c = x) + the
  // error of the kernel spectrum. A negative value is replaced by 0: this
  // does not increase the error. The error of a cell is multiplied by
  // w_c(j) at the end, and the steps after it do not increase it: the sum
  // over j and b of |error(j, b)| w_c(j) of a step is at most that of the
  // step before plus the new error, because sum_x P(Y_c = x) w_c(s + x) =
  // w_{c-1}(s). So the bounds move by at most the sum over the steps and the
  // strips of ||z' - z||_2 sqrt(sum over the cells used of w_c(j)^2), and
  // this sum (err) is subtracted from p_lower and added to p_upper. It is
  // an absolute error, near 1e-12 to 1e-10 (measured: Benford's law, n = 1e3
  // to 1e6, G = 2048): the FFT is not used for small p-values (chain_bounds).
  //
  // mode: 0 = for each step, the cheaper of the FFT and the direct sums
  // (estimated); 1 = the FFT from the second step; 2 = direct sums (a check).
  // ferr: the FFT error added to the bounds. fft_cells: memory limit (cells of
  // the FFT array, complex).
  std::pair<double, double> run_fft(int G, int64_t &work, const Deadline &dl, int mode = 0,
                                    double *ferr = nullptr) {
    namespace f = detail_fft;
    namespace d = detail_ordered;
    const double thi = tprime + margin, tlo = tprime - margin;
    mem_use = 0.0;
    if (ferr)
      *ferr = 0.0;
    if (!(thi > 0.0))
      return {1.0, 1.0};
    const double h = thi / G;
    auto units = [&](double v) {  // floor(v / h), at most G, at least 0
      const double u = v / h;
      if (!(u < G + 1.0))
        return G;
      return std::max(0, static_cast<int>(std::floor(u - 1e-6)));
    };
    // m_c and M_c in the chain order
    std::vector<double> mc(k), Mr(k, 0.0);
    for (int c = 0; c < k; ++c)
      mc[c] = n * pc[c];
    for (int c = k - 2; c >= 0; --c) {
      double s = 0.0;
      for (int i = c + 1; i < k; ++i)
        s += pc[i];
      Mr[c] = n * s;
    }
    const double pnn = d::dpois_raw(n, n);
    auto wgt = [&](int c, int s) {  // w_c(s)
      return s > n ? 0.0 : d::dpois_raw(n - s, Mr[c]) / pnn;
    };
    detail_rxc::Neu ext, lost, unc;
    double E = 0.0, err = 0.0, rel = 0.0;
    // state: rows s0 .. s0 + S - 1, b in [0, gw), Poisson law
    int s0 = 0, S = 1, gw = 1;
    std::vector<double> A{1.0}, An, wj, qrow;
    std::vector<int> gm, qx;
    std::vector<double> px;
    std::vector<f::cplx> D, buf, kbuf, buf2;
    for (int c = 0; c + 1 < k; ++c) {
      if (dl.passed())
        throw ChainStop();
      const int lo = blo[c], hi = bhi[c];
      // destinations: gm[j - lo] = G - 1 - L_c(n - j) in bins; [jl, jr] = hull of gm >= 0
      gm.resize(hi - lo + 1);
      int jl = hi + 1, jr = hi;
      for (int j = lo; j <= hi; ++j) {
        gm[j - lo] = G - 1 - units(L[c][j - lo]);
        if (gm[j - lo] >= 0) {
          jl = std::min(jl, j);
          jr = j;
        }
      }
      if (jl > jr)
        jl = hi + 1;  // empty: the whole band is in the tail
      // kernel: [xl_q, xr_q] contains [floor(m) - 1, ceil(m) + 1] (the
      // minimizer of the convex e_c and one more value), then grows while q <= G - 1
      const double m = mc[c];
      auto qof = [&](int x) {
        double el, eh;
        term(c, x, el, eh);
        return units(el);
      };
      int xl_q = std::max(0, static_cast<int>(std::floor(m)) - 1);
      int xr_q = std::min(n, static_cast<int>(std::ceil(m)) + 1);
      while (xl_q > 0 && qof(xl_q - 1) <= G - 1)
        --xl_q;
      while (xr_q < n && qof(xr_q + 1) <= G - 1)
        ++xr_q;
      // states with their multinomial probability; the parts of each state
      // that are surely in the tail or cut
      for (int i = 0; i < S; ++i) {
        const int s = s0 + i;
        const double w = c == 0 ? 1.0 : wgt(c - 1, s);
        const double Ms = w * d::sum_range(A.data() + static_cast<size_t>(i) * gw, gw);
        if (!(Ms > 0.0))
          continue;
        const int mm = n - s;
        const double rc = r[c];
        const double pa = d::binom_outside(mm, rc, xl_q, xr_q);
        const double pb = d::binom_between(mm, rc, std::max(xl_q, lo - s), std::min(xr_q, jl - 1 - s)) +
                          d::binom_between(mm, rc, std::max(xl_q, jr + 1 - s), std::min(xr_q, hi - s));
        const double pcut = d::binom_between(mm, rc, xl_q, std::min(xr_q, lo - 1 - s)) +
                            d::binom_between(mm, rc, std::max(xl_q, hi + 1 - s), xr_q);
        ext.add(Ms * (pa + pb));
        lost.add(Ms * pcut);
      }
      // the window of destinations and the x that reach it
      const int smin = s0, smax = s0 + S - 1;
      const int ja = std::max(jl, smin + xl_q), jb = std::min(jr, smax + xr_q);
      if (ja > jb) {
        S = 0;
        break;
      }
      const int xl = std::max(xl_q, ja - smax), xr = std::min(xr_q, jb - smin);
      const int X = xr - xl + 1;
      qx.resize(X);
      px.resize(X);
      int qmax = 0;
      double emax = 0.0;
      for (int x = xl; x <= xr; ++x) {
        double el, eh;
        term(c, x, el, eh);
        qx[x - xl] = units(el);
        qmax = std::max(qmax, qx[x - xl]);
        emax = std::max(emax, eh - el);
        px[x - xl] = d::dpois_raw(x, m);
      }
      E += emax;
      rel += d::row_rel(X) + d::gam_n(X + 1.0);  // the weights and the sums of a cell
      const int Wd = jb - ja + 1, Gout = gw + qmax;
      // new state: rows ja .. jb, b in [0, gn)
      int gn = 1;
      for (int j = ja; j <= jb; ++j)
        gn = std::max(gn, std::min(gm[j - lo], Gout - 1) + 1);
      wj.resize(Wd);
      for (int j = ja; j <= jb; ++j)
        wj[j - ja] = wgt(c, j);
      mem_use = std::max(mem_use, static_cast<double>(Wd) * gn / static_cast<double>(max_cells));
      if (static_cast<double>(Wd) * gn > static_cast<double>(max_cells))
        throw ChainStop();
      An.assign(static_cast<size_t>(Wd) * gn, 0.0);
      // a computed row of the convolution (values v[0 .. Gout)): tail and kept cells
      auto take = [&](int j, const double *v, double scale) {
        const int g1 = gm[j - lo];
        const double w = wj[j - ja];
        double *out = An.data() + static_cast<size_t>(j - ja) * gn;
        const int keep = std::min(g1, Gout - 1);
        for (int g = 0; g <= keep; ++g) {
          const double t = v[g] * scale;
          out[g] = t > 0.0 ? t : 0.0;
        }
        double tail = 0.0;
        for (int g = std::max(keep + 1, 0); g < Gout; ++g)
          tail += v[g];
        ext.add(w * tail * scale);
      };
      // sizes and costs of the two ways
      const double direct_cost = static_cast<double>(S) * X * gw * kDenseCost;
      int Ng = 2;
      while (Ng < Gout)
        Ng <<= 1;
      int Ns = 2;
      while (Ns < (Wd + 1) / 2 + X - 1)
        Ns <<= 1;
      while (Ns > 2 && static_cast<double>(Ns) * Ng > static_cast<double>(fft_cells) &&
             Ns / 2 >= X + 1)
        Ns >>= 1;
      const bool fft_fits = static_cast<double>(Ns) * Ng <= static_cast<double>(fft_cells) && Ns >= X;
      const int Bs = Ns - X + 1;
      const int strips = fft_fits ? (Wd + Bs - 1) / Bs : 0;
      const int pairs = (strips + 1) / 2;
      int lns = 0, lng = 0;
      while ((1 << lns) < Ns) ++lns;
      while ((1 << lng) < Ng) ++lng;
      const double fft_cost = fft_fits ? static_cast<double>(pairs) * Ns * Ng * 0.5 *
                                             (2.0 * lns + 2.5 * lng) * kButterflyCost
                                       : std::numeric_limits<double>::infinity();
      const bool use_fft = mode == 1 ? (c > 0 && fft_fits) : mode == 2 ? false : fft_cost < direct_cost;
      if (mode == 1 && c > 0 && !fft_fits)
        throw ChainStop();
      if (!use_fft) {
        std::vector<double> row(static_cast<size_t>(Gout));
        // direct sums, destination by destination
        for (int j = ja; j <= jb; ++j) {
          std::fill(row.begin(), row.end(), 0.0);
          const int xa = std::max(xl, j - smax), xb = std::min(xr, j - smin);
          for (int x = xa; x <= xb; ++x) {
            const double w = px[x - xl];
            const double *src = A.data() + static_cast<size_t>(j - x - s0) * gw;
            axpy(row.data() + qx[x - xl], src, w, gw);
          }
          work += static_cast<int64_t>(std::max(0, xb - xa + 1) * gw * kDenseCost);
          take(j, row.data(), 1.0);
        }
      } else {
        if (fft_s.n != Ns)
          fft_s.init(Ns);
        if (fft_g.n != Ng)
          fft_g.init(Ng);
        const double es = fft_s.relerr(), eg = fft_g.relerr();
        const double e2 = (1 + es) * (1 + eg) - 1;
        // kernel: sum of P(Y_c = x), and kappa[b] = sum over the x with q = b
        double k1 = 0.0, kap2 = 0.0;
        int cmax = 1;
        {
          std::vector<double> kap(Ng, 0.0);
          std::vector<int> cnt(Ng, 0);
          for (int i = 0; i < X; ++i) {
            k1 += px[i];
            kap[qx[i]] += px[i];
            cmax = std::max(cmax, ++cnt[qx[i]]);
          }
          for (double v : kap)
            kap2 += v * v;
          k1 *= 1 + f::gam(X + 1.0);
          kap2 = std::sqrt(kap2 * (1 + f::gam(Ng + 2.0))) * (1 + f::kU) * (1 + f::gam(cmax + 1.0));
        }
        const double dk = 1.01 * (f::kMu + 2 * f::kU + std::sqrt(2.0) * f::gam(cmax + 1.0));
        const double ek = eg * (1 + dk) + dk;
        const double Kerr = std::sqrt(static_cast<double>(Ng)) * kap2 * ek;
        const double Kinf = k1 + Kerr;
        const double g2 = std::sqrt(2.0) * f::gam(2);
        const double cfac = e2 + g2 * (1 + e2) + e2 * (1 + g2) * (1 + e2);
        const size_t N = static_cast<size_t>(Ns) * Ng;
        const double invN = 1.0 / static_cast<double>(N);
        D.resize(N);
        buf.resize(static_cast<size_t>(Ng) * 8);
        kbuf.resize(static_cast<size_t>(Ng) * 4);
        buf2.resize(static_cast<size_t>(Ng) * 8);
        const int *rs = fft_s.rev.data(), *rg = fft_g.rev.data();
        qrow.resize(Gout);
        for (int pr = 0; pr < pairs; ++pr) {
          if (dl.passed())
            throw ChainStop();
          const int ja_s = ja + 2 * pr * Bs, jb_s = ja + (2 * pr + 1) * Bs;  // first destinations
          const bool hasb = 2 * pr + 1 < strips;
          std::fill(D.begin(), D.end(), f::cplx(0.0, 0.0));
          double a2 = 0.0, a1 = 0.0;
          for (int i = 0; i < Ns; ++i) {
            const int sa = ja_s - xr + i, sb = jb_s - xr + i;
            const bool ina = sa >= smin && sa <= smax;
            const bool inb = hasb && sb >= smin && sb <= smax;
            if (!ina && !inb)
              continue;
            f::cplx *drow = D.data() + static_cast<size_t>(rs[i]) * Ng;  // bit reversal of the rows
            const double *ra = ina ? A.data() + static_cast<size_t>(sa - s0) * gw : nullptr;
            const double *rb = inb ? A.data() + static_cast<size_t>(sb - s0) * gw : nullptr;
            for (int g = 0; g < gw; ++g) {
              const double u = ra ? ra[g] : 0.0, v = rb ? rb[g] : 0.0;
              drow[g] = f::cplx(u, v);
              a2 += u * u + v * v;
              a1 += u + v;  // >= the modulus (u, v >= 0)
            }
          }
          a2 = std::sqrt(a2 * (1 + f::gam(N + 2.0))) * (1 + f::kU);
          a1 *= 1 + f::gam(N + 1.0);
          // FFT in s, then row by row: FFT in b, product with the kernel
          // spectrum, inverse FFT in b; then FFT in s (the inverse, with conj)
          // (the inputs of each FFT are put in the order of the bit reversal)
          fft_s.stages(D.data(), Ng);
          // rows xi and Ns - xi together: the kernel is real, so its spectrum
          // at (Ns - xi, f) is conj(spectrum at (xi, Ng - f)), and only the
          // rows xi <= Ns / 2 are computed (4 at a time, with 8 rows of data)
          for (int x0 = 0; x0 <= Ns / 2; x0 += 4) {
            const int nk = std::min(4, Ns / 2 + 1 - x0);
            f::cplx *rows[8] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
            for (int b = 0; b < nk; ++b) {
              const int xi = x0 + b, xm = (Ns - xi) & (Ns - 1);
              rows[b] = D.data() + static_cast<size_t>(xi) * Ng;
              if (xm != xi)
                rows[4 + b] = D.data() + static_cast<size_t>(xm) * Ng;
            }
            for (int g = 0; g < Ng; ++g) {
              f::cplx *o = buf.data() + static_cast<size_t>(g) * 8;
              const int gr = rg[g];
              for (int b = 0; b < 8; ++b)
                o[b] = rows[b] ? rows[b][gr] : f::cplx(0.0, 0.0);
            }
            std::fill(kbuf.begin(), kbuf.end(), f::cplx(0.0, 0.0));
            for (int i = 0; i < X; ++i) {
              f::cplx *o = kbuf.data() + static_cast<size_t>(rg[qx[i]]) * 4;
              const long long base = static_cast<long long>(i) * x0;
              for (int b = 0; b < 4; ++b) {
                const f::cplx w = fft_s.w[(base + static_cast<long long>(i) * b) & (Ns - 1)];
                o[b] += f::cplx(px[i] * w.real(), px[i] * w.imag());
              }
            }
            fft_g.stages(buf.data(), 8);
            fft_g.stages(kbuf.data(), 4);
            for (int g = 0; g < Ng; ++g) {
              const int gr = rg[g];
              const f::cplx *u = buf.data() + static_cast<size_t>(gr) * 8;
              const f::cplx *kv = kbuf.data() + static_cast<size_t>(gr) * 4;
              const f::cplx *km = kbuf.data() + static_cast<size_t>((Ng - gr) & (Ng - 1)) * 4;
              f::cplx *o = buf2.data() + static_cast<size_t>(g) * 8;
              for (int b = 0; b < 4; ++b) {
                o[b] = std::conj(f::cmul(u[b], kv[b]));
                o[4 + b] = std::conj(f::cmul(u[4 + b], std::conj(km[b])));
              }
            }
            fft_g.stages(buf2.data(), 8);
            for (int g = 0; g < Ng; ++g) {
              const f::cplx *in = buf2.data() + static_cast<size_t>(g) * 8;
              for (int b = 0; b < 8; ++b)
                if (rows[b])
                  rows[b][g] = in[b];
            }
          }
          fft_s.run(D.data(), Ng);
          work += static_cast<int64_t>(static_cast<double>(N) * 0.5 * (2.0 * lns + 2.5 * lng) *
                                       kButterflyCost);
          // the result is conj(D) / N: strip a in the real part, strip b in the imaginary part
          double w2 = 0.0;
          for (int t = 0; t < (hasb ? 2 : 1); ++t) {
            const int j0 = t == 0 ? ja_s : jb_s;
            const int j1 = std::min(jb, j0 + Bs - 1);
            for (int j = j0; j <= j1; ++j) {
              const int o = j - j0 + X - 1;
              const f::cplx *drow = D.data() + static_cast<size_t>(o) * Ng;
              for (int g = 0; g < Gout; ++g)
                qrow[g] = t == 0 ? drow[g].real() : -drow[g].imag();
              take(j, qrow.data(), invN);
              w2 += wj[j - ja] * wj[j - ja];
            }
          }
          const double ez = 1.01 * (a2 * Kinf * cfac + kap2 * ek * std::min(std::sqrt(static_cast<double>(Ng)) * a2, a1));
          err += ez * std::sqrt(static_cast<double>(Gout) * w2 * (1 + f::gam(Wd + 4.0))) * 1.01;
        }
      }
      // trim the rows of small probability at both ends
      int first = 0, last = Wd - 1;
      auto rowmass = [&](int i) {
        return wj[i] * d::sum_range(An.data() + static_cast<size_t>(i) * gn, gn);
      };
      double mf = 0.0, ml = 0.0;
      while (first <= last && (mf = rowmass(first)) < kStateCut) {
        lost.add(mf);
        ++first;
      }
      while (last > first && (ml = rowmass(last)) < kStateCut) {
        lost.add(ml);
        --last;
      }
      if (first > last) {
        S = 0;
        break;
      }
      s0 = ja + first;
      S = last - first + 1;
      gw = gn;
      A.assign(An.begin() + static_cast<size_t>(first) * gn,
               An.begin() + static_cast<size_t>(last + 1) * gn);
    }
    // last cell: x = n - s, term computed here (not rounded)
    const double nr = (k - 1) * (1.0 + 2e-6);
    for (int i = 0; i < S; ++i) {
      const int s = s0 + i;
      if (s > n)
        continue;
      double el, eh;
      term(k - 1, n - s, el, eh);
      const double w = d::dpois_raw(n - s, mc[k - 1]) / pnn;
      const double *row = A.data() + static_cast<size_t>(i) * gw;
      const double bh = std::ceil((thi - el) / h + 1e-6);
      const double bl = std::floor((tlo - eh - E) / h - nr - 1e-6) + 1.0;
      const int Bhi = static_cast<int>(std::min<double>(gw, std::max<double>(0.0, bh)));
      const int Blo = static_cast<int>(std::min<double>(Bhi, std::max<double>(0.0, bl)));
      double se = 0.0, su = 0.0;
      for (int g = Bhi; g < gw; ++g)
        se += row[g];
      for (int g = Blo; g < Bhi; ++g)
        su += row[g];
      ext.add(w * se);
      unc.add(w * su);
    }
    if (ferr)
      *ferr = err;
    rel += d::gam_n(gw + 2.0);  // the sums of the last rows
    last_lost = lost.val();
    const double e = ext.val(), all = e + unc.val() + lost.val();
    const double plo = std::min(1.0, std::max(0.0, e - err) * (1.0 - rel));
    const double phi = std::min(1.0, (all + err) * (1.0 + rel));
    return {plo, phi};
  }

  // The same chain with exact lists in place of the bins
  // (detail_ordered::exact_lists): each state keeps the values of the
  // partial sum, at most B per state, with no rounding of the terms. The run
  // stops (stopped = true) when a state has more than B values, at the
  // deadline, above max_work operations (if > 0) or above the memory limit.
  // The uncertain part is only the mass of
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
    o.max_work = max_work;
    o.max_items = max_cells / 2;
    o.max_row_cells = max_cells;
    struct Stop {};
    try {
      res = d::exact_lists(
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
    // the rounding of the probabilities (exact_lists widens lo and hi by
    // its own bound; the rows of the chain are binomial rows of n trials)
    return res;
  }

 private:
  struct State {
    int s, glo, ghi;
    size_t off;
    double mass;
  };
  using Row = detail_ordered::Row;

  StatTerms terms;
  double beta = 0.0;
  std::vector<int> ord, blo, bhi;
  std::vector<double> r, mu, pc;  // pc: p in the chain order
  detail_fft::FFT1 fft_s, fft_g;  // FFTs of the last sizes used by run_fft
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
      mag = log_factorial(x) + x * std::abs(terms.coef[i]) + std::abs(bx);
      break;
    case StatTerms::LLR:
      mag = 2.0 * x * (std::log(x > 0 ? static_cast<double>(x) : 1.0) + std::abs(terms.coef[i])) +
            std::abs(bx);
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
  // Memory: 3 arrays of R <= n doubles (rest_bytes()).
  static double rest_bytes(int n) { return 24.0 * (n + 1.0); }
  void rest_bounds() {
    L.assign(k, {});
    if (k < 2)
      return;
    int R = 0;  // largest r used
    for (int c = 0; c + 1 < k; ++c)
      R = std::max(R, n - blo[c]);
    std::vector<double> D, D2, inc(R);
    double base = 0.0, base_abs = 0.0;
    for (int c = k - 2; c >= 0; --c) {
      const int i = c + 1;
      double run = -std::numeric_limits<double>::infinity(), el0, eh0;
      term(i, 0, el0, eh0);
      double ehx = eh0;
      for (int x = 0; x < R; ++x) {
        double el1, eh1;
        term(i, x + 1, el1, eh1);
        run = std::max(run, el1 - ehx);
        inc[x] = run;
        ehx = eh1;
      }
      check_interrupt();
      base += el0;
      base_abs += std::abs(el0);
      // the R smallest of D and inc, merged
      D2.resize(R);
      {
        size_t a = 0, b = 0;
        for (int t = 0; t < R; ++t)
          D2[t] = (a < D.size() && (b >= inc.size() || D[a] <= inc[b])) ? D[a++] : inc[b++];
      }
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
  int64_t work = 0;    // multiply-adds (run_fft: converted, see kButterflyCost)
  bool exact = false;  // from the lists, with no merge and no uncertain mass
  bool fft = false;    // the last complete run used the FFT (run_fft)
  double fft_err = 0;  // its bound of the rounding error of the FFT (in the bounds)
  std::string note;    // why the width is above tol: time limit, memory limit, cut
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
//
// Direct sums (run) or FFT (run_fft). fft = 1: the FFT for all the runs;
// fft = 0: the direct sums; fft = -1 (automatic): after the first run (G =
// 256, direct sums), one run of the FFT with the same grid. The later runs
// use the FFT if its work was smaller (in multiply-adds of run, see
// kButterflyCost) and if its error bound, which grows about as sqrt(G),
// stays below 5% of the tolerance (tol p_upper); else the direct sums. With
// the FFT, the grids are powers of 2 (no padding of the FFT).
//
// Memory. The cells of a run grow about as G. So each next grid is at most
// what fits in 90% of the memory limit (max_cells), from the cells of the last
// complete run of the same method, and the FFT gives way to the direct sums
// when its next grid (a power of 2) does not fit. If a run still stops at the
// memory limit, the grid is made 30% smaller and the run starts again. The
// refinement stops when the next grid would be less than 1.25 times the last
// complete one.
inline ChainResult chain_bounds(const std::vector<double> &p,
                                const std::vector<int> &x,
                                const std::string &stat, double lam,
                                double rtol, double max_seconds, double tol,
                                int grid, double z = 12.0, int fft = -1,
                                size_t max_cells = 0) {
  Deadline dl;
  dl.set(max_seconds);
  GofChain ch(p, x, stat, lam, rtol, z);
  if (max_cells > 0)
    ch.max_cells = max_cells;  // a smaller memory limit (tests)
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
      // the threshold (ties) and of the cuts, and the bins cannot reduce it.
      // r.lo and r.hi include the bound of the rounding of the probabilities.
      res.exact = r.exact;
      res.lower = r.exact ? r.hi : r.lo;
      res.upper = r.hi;
      if (!r.exact)
        res.note = "ties or cuts";
      return res;
    }
  }
  int G = grid > 0 ? grid : 256;
  const int64_t work_lists = res.work;  // work of the lists, before the bins
  bool use_fft = fft == 1, tried = fft != -1;
  double rate = 0.0, rate_direct = 0.0;  // seconds per bin of a run
  double ferr = 0.0;
  // memory: grid and fraction of max_cells of the last complete run of each
  // method; the largest grid that fits is about 0.9 G / use
  int mem_g[2] = {0, 0};
  double mem_u[2] = {0.0, 0.0};
  auto note_mem = [&](bool f, int g, double u) {
    mem_g[f] = g;
    mem_u[f] = u;
  };
  auto fits = [&](bool f) -> double {
    return mem_u[f] > 0.0 ? 0.9 * mem_g[f] / mem_u[f] : 1e300;
  };
  auto seconds = [](std::chrono::steady_clock::time_point t) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
  };
  auto done = [&] { return res.upper - res.lower <= tol * res.upper; };
  // The cuts remove mass that goes to the upper bound only (very small
  // p-values): when the mass cut by a run is above tol * p_lower, larger grids
  // cannot reach the tolerance, and the refinement stops.
  auto cut_too_large = [&] { return ch.last_lost > tol * res.lower; };
  for (;;) {
    const auto t1 = std::chrono::steady_clock::now();
    std::pair<double, double> b;
    try {
      b = use_fft ? ch.run_fft(G, res.work, dl, grid > 0 ? 1 : 0, &ferr)
                  : ch.run(G, res.work, dl);
    } catch (const ChainStop &) {
      // deadline, a fixed grid, or no complete run yet: stop
      if (dl.passed()) {
        res.note = "time limit";
        break;
      }
      if (grid > 0 || res.grid == 0) {
        res.note = "memory limit";
        break;
      }
      // memory limit: this method fits at most about 0.7 G
      note_mem(use_fft, G, 0.9 / 0.7);
      if (use_fft) {
        use_fft = false;
        rate = rate_direct;
      }
      const int Gn = static_cast<int>(std::min(0.7 * G, fits(false)));
      if (Gn < 1.25 * res.grid) {
        res.note = "memory limit";
        break;
      }
      G = Gn;
      continue;
    }
    note_mem(use_fft, G, ch.mem_use);
    rate = seconds(t1) / G;
    if (!use_fft)
      rate_direct = rate;
    res.lower = std::max(res.lower, b.first);
    res.upper = std::min(res.upper, b.second);
    res.grid = G;
    res.fft = use_fft;
    res.fft_err = use_fft ? ferr : 0.0;
    if (grid > 0 || done() || G >= (1 << 24))
      break;
    if (cut_too_large()) {
      res.note = "cut";
      break;
    }
    if (!tried) {
      // the FFT with the same grid: its work and its error choose the method
      tried = true;
      const auto t2 = std::chrono::steady_clock::now();
      try {
        int64_t wf = 0;
        const auto bf = ch.run_fft(G, wf, dl, 0, &ferr);
        note_mem(true, G, ch.mem_use);
        const double rf = seconds(t2) / G;
        res.work += wf;
        res.lower = std::max(res.lower, bf.first);
        res.upper = std::min(res.upper, bf.second);
        if (done())
          break;
        if (wf < res.work - wf - work_lists && 2.0 * ferr <= 0.05 * tol * res.upper) {
          use_fft = true;
          rate = rf;
        }
      } catch (const ChainStop &) {
        if (dl.passed()) {
          res.note = "time limit";
          break;
        }
      }
    }
    // next grid: the width is about proportional to 1 / G, the cost to G.
    // Aim at the tolerance (with 30% more), at most 16 G, and at most what
    // fits in 80% of the time left.
    const double need = 1.3 * (res.upper - res.lower) / (tol * res.upper);
    double f = std::min(16.0, std::max(need, 2.0));
    if (use_fft && 2.0 * ferr * std::sqrt(f) > 0.05 * tol * res.upper) {
      use_fft = false;  // the error of the FFT would be too large
      rate = rate_direct;
    }
    if (dl.active)
      f = std::min(f, 0.8 * dl.left() / std::max(rate * G, 1e-6));
    if (f < 1.5) {
      res.note = "time limit";
      break;
    }
    int Gn = static_cast<int>(std::min<double>(G * f, 1 << 24));
    if (use_fft) {  // a power of 2, at least 2 G, that fits in memory
      const double cap = std::min<double>(Gn, fits(true));
      int g2 = 1;
      while (2.0 * g2 <= cap)
        g2 *= 2;
      if (g2 >= 2 * G) {
        Gn = g2;
      } else {
        use_fft = false;  // the next grid of the FFT does not fit
        rate = rate_direct;
      }
    }
    if (!use_fft)
      Gn = static_cast<int>(std::min<double>(Gn, fits(false)));
    if (Gn < 1.25 * G) {
      res.note = "memory limit";  // the memory limit allows no real refinement
      break;
    }
    G = Gn;
  }
  if (done())
    res.note.clear();
  return res;
}

// ─── Public API ─────────────────────────────────────────────────────

// p, checked and normalized: at least 2 categories, finite, > 0.
inline std::vector<double> checked_probs(const std::vector<double> &p_raw,
                                         const char *name) {
  if (p_raw.size() < 2)
    throw std::invalid_argument(std::string(name) +
                                " must have at least 2 categories");
  for (double v : p_raw)
    if (!(v > 0.0) || !std::isfinite(v))
      throw std::invalid_argument(std::string("all entries of ") + name +
                                  " must be positive and finite");
  return stabilize_probs(p_raw);
}

// About log(number of outcomes y with X^2(y) < max(X^2(x), 1)): the lattice
// points of an ellipsoid of dimension k - 1, volume
// V_{k-1} r^(k-1) sqrt(prod_i n p_i / n), r^2 = X^2(x), and at most the number
// of all the outcomes. The other statistics have about the same sets {T < T(x)}.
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
  const double ellipsoid = lv + h * std::log(3.141592653589793) - std::lgamma(h + 1.0) +
                           h * std::log(std::max(x2, 1.0));
  // the ellipsoid can be far larger than the simplex (a tiny p_i with a large
  // count): there are at most C(n + d - 1, d - 1) outcomes
  const double all = std::lgamma(n + d + 0.0) - std::lgamma(n + 1.0) - std::lgamma(d + 0.0);
  return std::min(ellipsoid, all);
}

// Predicted time of the meet in the middle (k >= 5), in seconds, from
// N = exp(log_sublevel_count). k >= 6: it lists about 12 N^0.6 points (fit for
// k = 6 to 12, the factor is 3.5 to 13), 5e7 points per second. k = 5:
// 1.1 N^0.75 / 5e7 seconds (fit on 30 cases, n = 30 to 1e5, p from 0.5 to
// 1e-8: the time is 0.88 to 1.26 times the prediction when it is above 1 ms;
// 0.75 = ceil(k/2) / (k - 1) is the exponent of N in the cost of the method).
// 0 for k < 5 (no prediction).
inline double predicted_exact_seconds(const std::vector<double> &p,
                                      const std::vector<int> &x, int n) {
  const int d = static_cast<int>(p.size());
  if (d < kMitmMinK)
    return 0.0;
  const double lc = log_sublevel_count(p, x, n);
  if (d == 5)
    return 1.1 * std::exp(0.75 * lc) / 5e7;
  return 12.0 * std::exp(0.6 * lc) / 5e7;
}

// Threshold of the p-value of x: T(x) - rtol max(|T(x)|, 1), with T(x)
// summed in the order of the categories (p normalized).
inline double observed_threshold(const std::vector<double> &p,
                                 const std::vector<int> &x, int n,
                                 const std::string &stat, double lam,
                                 double rtol) {
  const int d = static_cast<int>(p.size());
  StatTerms terms;
  terms.init(stat, p.data(), d, n, lam);
  double t = terms.offset;
  for (int i = 0; i < d; ++i)
    t += terms(i, x[i]);
  return t - rtol * std::max(std::abs(t), 1.0);
}

inline PValueResult chain_pvalue(const std::vector<double> &p,
                                 const std::vector<int> &x,
                                 const std::string &stat, double lam,
                                 double rtol, double max_seconds, double tol) {
  const ChainResult c =
      chain_bounds(p, x, stat, lam, rtol, max_seconds, tol, 0);
  PValueResult r = make_pvalue(c.upper, 0, c.work);
  r.exact = c.exact;
  r.p_lower = c.lower;
  r.p_upper = c.upper;
  r.method = "dp";
  r.note = c.note;
  r.grid = c.grid;
  return r;
}

// Joins two reasons: "a; b", or the one that is not empty.
inline std::string join_notes(const std::string &a, const std::string &b) {
  return a.empty() ? b : b.empty() ? a : a + "; " + b;
}

// P-value P(T(X) >= T(x) - tau) for X ~ Mult(n, p), n = sum(x),
// tau = rtol * max(|T(x)|, 1).
//
// method: "bypass" (last-level bypass), "mitm" (meet in the middle): exact.
// "dp": exact lists, then certified bounds p_lower <= p <= p_upper (exact =
// false, pvalue = p_upper), refined until p_upper - p_lower <= tol * p_upper
// or until max_seconds. The old names "rows" (bypass) and "chain" (dp) also
// work. "auto": bypass for k < 5, meet in the middle from k = 5, and:
//   1. if the predicted time of the exact method (predicted_exact_seconds,
//      k >= 5) is above max_seconds, dp has all the time;
//   2. else the exact method has max_seconds / 2; if it does not end, or if
//      it reaches its memory budget (kMitmMaxPoints), dp has the time that
//      is left.
// max_seconds <= 0 or infinite: no time limit ("auto" is then exact, unless
// the exact method reaches its memory budget). With an explicit exact method,
// the time limit or the memory budget gives an error (TimeLimit,
// MemoryLimit).
//
// Categories with p_i = 0: if x_i = 0 they are removed; if x_i > 0 the
// p-value is 0 (an outcome that is impossible under the null).
//
// With theta > 0, a Chernoff bound is computed first. If it is below theta,
// it is returned (below_theta, exact = false). If not, the p-value is computed
// as usual.
inline PValueResult pvalue_impl(const std::vector<double> &p_in,
                           const std::vector<int> &x_in,
                           const std::string &stat = "chisq",
                           double lam = 2.0 / 3.0,
                           const std::string &method = "auto",
                           double theta = 0.0, double rtol = 1e-8,
                           double max_seconds = 0.0, double tol = 1e-3) {
  if (p_in.size() < 2)
    throw std::invalid_argument("p must have at least 2 categories");
  if (x_in.size() != p_in.size())
    throw std::invalid_argument("x and p must have the same length");
  const bool is_dp = method == "dp" || method == "chain";
  const bool is_bypass = method == "bypass" || method == "rows";
  if (method != "auto" && method != "mitm" && !is_dp && !is_bypass)
    throw std::invalid_argument("method must be 'auto', 'bypass', 'mitm' or 'dp'");
  check_max_seconds(max_seconds);
  if (!(tol > 0.0))
    throw std::invalid_argument("tol must be > 0");
  if (!(theta >= 0.0))
    throw std::invalid_argument("theta must be >= 0");
  if (!(rtol >= 0.0))
    throw std::invalid_argument("rtol must be >= 0");
  if (stat != "chisq" && stat != "llr" && stat != "cressie_read" && stat != "prob")
    throw std::invalid_argument("stat must be one of 'chisq', 'llr', 'cressie_read', 'prob'");
  if (stat == "cressie_read" && !(lam > -1.0))
    throw std::invalid_argument("cressie_read needs lambda > -1");
  long long n = 0;
  for (size_t i = 0; i < x_in.size(); ++i) {
    if (x_in[i] < 0)
      throw std::invalid_argument("counts must be >= 0");
    if (!(p_in[i] >= 0.0) || !std::isfinite(p_in[i]))
      throw std::invalid_argument("all entries of p must be >= 0 and finite");
    n += x_in[i];
  }
  if (n <= 0)
    throw std::invalid_argument("the counts must sum to a positive n");
  if (n > 100000000LL)
    throw std::invalid_argument("the total count n must be at most 1e8");
  // categories with p_i = 0
  std::vector<double> p_raw;
  std::vector<int> x;
  for (size_t i = 0; i < x_in.size(); ++i) {
    if (p_in[i] > 0.0) {
      p_raw.push_back(p_in[i]);
      x.push_back(x_in[i]);
    } else if (x_in[i] > 0) {
      PValueResult r = make_pvalue(0.0, 0, 0);
      r.method = "trivial";
      r.note = "a category with p = 0 has a positive count";
      return r;
    }
  }
  if (p_raw.size() < 2) {  // one category left: one outcome
    PValueResult r = make_pvalue(1.0, 1, 0);
    r.method = "trivial";
    r.note = "one category with p > 0";
    return r;
  }
  const std::vector<double> p = checked_probs(p_raw, "p");
  const int ni = static_cast<int>(n);
  const double t = observed_threshold(p, x, ni, stat, lam, rtol);
  if (theta > 0.0) {  // a certified bound below theta is enough
    const double lb = log_tail_bound(p, ni, t, stat, lam);
    if (lb < std::log(theta)) {
      PValueResult r = make_pvalue(std::exp(lb), 0, 0);
      r.below_theta = true;
      r.exact = false;
      r.p_lower = 0.0;
      r.method = "chernoff";
      r.note = "below theta";
      return r;
    }
  }
  if (is_dp)
    return chain_pvalue(p, x, stat, lam, rtol, max_seconds, tol);
  const bool mitm = use_mitm(is_bypass ? "bypass" : method, static_cast<int>(p.size()));
  auto exact = [&](const Deadline *dl) {
    const TailResult v = exact_tail(p, nullptr, ni, t, stat, lam, mitm, dl);
    PValueResult r = make_pvalue(v.tail, v.outcomes, v.evaluations);
    r.method = mitm ? "mitm" : "bypass";
    return r;
  };
  Deadline all(max_seconds);
  if (method != "auto") {
    try {
      return exact(all.active ? &all : nullptr);
    } catch (const ExactStop &) {
      throw TimeLimit(std::string("method '") + (mitm ? "mitm" : "bypass") +
                      "' did not end within max_seconds; increase max_seconds, or use "
                      "method = 'auto' or 'dp' for certified bounds");
    } catch (const ExactMemory &) {
      throw MemoryLimit("method 'mitm' needs more memory than its budget; use method = "
                        "'auto' or 'dp' for certified bounds, or theta > 0");
    }
  }
  std::string why;
  if (!all.active || predicted_exact_seconds(p, x, ni) <= max_seconds) {
    Deadline half(all.active ? 0.5 * max_seconds : 0.0);
    try {
      return exact(half.active ? &half : nullptr);
    } catch (const ExactStop &) {
      why = "time limit of the exact method";
    } catch (const ExactMemory &) {
      why = "memory limit of the exact method";
    } catch (const std::bad_alloc &) {
      why = "memory limit of the exact method";
    }
  } else {
    why = "predicted time of the exact method above max_seconds";
  }
  PValueResult r = chain_pvalue(p, x, stat, lam, rtol,
                                all.active ? std::max(all.left(), 1e-3) : 0.0, tol);
  if (!r.exact)
    r.note = join_notes(why, r.note);
  return r;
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
  throw MemoryLimit(
      "the computation needs too much memory (too many outcomes for this k, "
      "n and threshold); use method = 'auto' or 'dp' for certified bounds, or "
      "theta > 0 to get only p < theta");
}

// Runs an exact computation with no time limit; the memory budget of meet
// in the middle gives a MemoryLimit error.
template <class F>
inline double exact_or_error(F f) {
  try {
    return f();
  } catch (const ExactMemory &) {
    throw MemoryLimit("meet in the middle needs more memory than its budget for this k, n "
                      "and threshold; use method = 'bypass', or a smaller n");
  }
}

// P(T(X) < t) for X ~ Mult(n, p): 1 - P(T(X) >= t).
inline double cdf(const std::vector<double> &p_raw, int n, double t,
                  const std::string &stat = "chisq", double lam = 2.0 / 3.0,
                  const std::string &method = "auto") {
  const std::vector<double> p = checked_probs(p_raw, "p");
  if (n <= 0)
    throw std::invalid_argument("n must be positive");
  const bool mitm = use_mitm(method, static_cast<int>(p.size()));
  return 1.0 - exact_or_error([&] { return exact_tail(p, nullptr, n, t, stat, lam, mitm).tail; });
}

// Smallest t with P(T(X) >= t) <= alpha, for X ~ Mult(n, p).
inline double critical_value(const std::vector<double> &p_raw, int n,
                             double alpha, const std::string &stat = "chisq",
                             double lam = 2.0 / 3.0,
                             const std::string &method = "auto") {
  const std::vector<double> p = checked_probs(p_raw, "p");
  if (n <= 0)
    throw std::invalid_argument("n must be positive");
  if (!(alpha > 0.0 && alpha < 1.0))
    throw std::invalid_argument("alpha must be in (0, 1)");
  const double scale = stat == "prob" ? 1.0 : 2.0;
  const int d = static_cast<int>(p.size());
  if (!use_mitm(method, d)) {
    SublevelScan s;
    std::vector<int> order;
    scan_setup(s, order, p, n, stat, lam);
    const double t = critical_level(s, alpha, scale, 200).t;
    return t + 1e-9 * (1.0 + std::abs(t));  // away from the value of T below
  }
  return exact_or_error([&] {
    MitmSum m;
    m.setup(p, nullptr, n, stat, lam);
    auto tail_at = [&](double t, int64_t &size) { return m.tail_at(t, size); };
    const double t = level_search(tail_at, d, m.t_min, alpha, scale, 200).t;
    return t + 1e-9 * (1.0 + std::abs(t));  // away from the value of T below
  });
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
    throw std::invalid_argument("q must have the same length as p");
  if (n <= 0)
    throw std::invalid_argument("n must be positive");
  const bool mitm = use_mitm(method, static_cast<int>(p.size()));
  return exact_or_error([&] { return exact_tail(p, &q, n, t, stat, lam, mitm).tail; });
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
    throw std::invalid_argument("n must be positive");
  if (!(eps > 0.0 && eps < 1.0))
    throw std::invalid_argument("eps must be in (0, 1)");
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
      throw MemoryLimit(
          "more outcomes than max_outcomes (estimate " +
          std::to_string(static_cast<long long>(std::exp(std::min(lest, 60.0)))) +
          ")");
  }
  SublevelScan s;
  std::vector<int> order;
  scan_setup(s, order, p, n, "prob", 0.0);
  LevelResult lv = critical_level(s, eps, 1.0, 200, 0.5 * eps);
  if (lv.size > max_outcomes)
    throw MemoryLimit("more outcomes than max_outcomes; increase max_outcomes or eps");
  HighMassResult r;
  r.x.reserve(static_cast<size_t>(lv.size) * d);
  r.prob.reserve(static_cast<size_t>(lv.size));
  s.cur.assign(s.d, 0);
  s.order_of = order.data();
  s.out_x = &r.x;
  s.out_p = &r.prob;
  s.max_out = max_outcomes;
  r.mass = 1.0 - s.tail_at(lv.t);
  r.level = lv.t;
  r.passes = lv.passes + 1;
  return r;
}

}  // namespace multinomial
}  // namespace exactcounts
