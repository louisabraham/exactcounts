// fastmultinomial.hpp: exact p-values, distribution, critical values and
// power of separable convex test statistics of the multinomial distribution
// (Pearson X^2, log-likelihood ratio G, Cressie-Read, probability), by
// interval slices and binomial row sums. Header-only; used by the Python
// package `multinomial` and the R package `FastMultinomial`.
//
// Method: "Faster exact multinomial tests" (paper/ in this repository).
// The branch and bound of Bejerano, Friedman and Tishby (2004) is included
// as a reference method for the benchmarks.
//
// Copyright (c) 2026 Louis Abraham. MIT license.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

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

namespace fastmultinomial {

// ─── Cached log tables ───────────────────────────────────────────

struct LogTables {
  int n = -1;
  std::vector<double> log_fact;
  std::vector<double> log_int;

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
  }
};

static LogTables &cached_tables() {
  static LogTables tables;
  return tables;
}

// ─── Statistics ─────────────────────────────────────────────────────
//
// A separable statistic T(x) = offset + sum_i g_i(x_i), with each g_i
// discrete convex: the probability statistic -log P(X = x), Pearson X^2,
// the log-likelihood ratio G and the Cressie-Read family.

struct PValueResult {
  double pvalue;
  bool below_theta;     // stopped early: the p-value is only below theta
  int64_t outcomes;     // outcomes of {T < t} (rows) or nodes (branch and bound)
  int64_t evaluations;  // evaluations of the statistic and of its bounds
};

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
  const double *lf = nullptr;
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
  // Last range computed for a first use: cR = P(clo <= Y <= chi), Y ~
  // Bin(cM, q). The next row has M = cM +- 1 and ends that moved a little,
  // so its range follows in O(1 + moves) (see step()).
  bool cur_ok = false;
  int cM = 0, clo = 0, chi = 0;
  double cR = 0.0, pl = 0.0, ph = 0.0;

  void init(double q_, const double *lf_, int n) {
    q = q_;
    lf = lf_;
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
  double lpmf(int M, int y) const {
    return lf[M] - lf[y] - lf[M - y] + y * lq + (M - y) * l1q;
  }
  int mode(int M) const {
    int m = static_cast<int>((M + 1) * q);
    return m > M ? M : m;
  }

  int build(int M) {
    const int m0 = mode(M);
    const double top = lpmf(M, m0) - 60.0;  // drop terms below e^-60 of the mode
    int a = m0, b = m0;
    while (a > 0 && lpmf(M, a - 1) > top)
      --a;
    while (b < M && lpmf(M, b + 1) > top)
      ++b;
    const int w = b - a + 1;
    Table t;
    t.a = a;
    t.L.resize(w);
    t.R.resize(w);
    for (int y = a; y <= b; ++y)
      t.L[y - a] = std::exp(lpmf(M, y));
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
  std::unique_ptr<double[]> GT, FT;
  std::vector<int> glo, ghi, flo, fhi;
  std::vector<int> gflo, gfhi;  // part of GT already filled
  std::vector<int> xstar;       // a minimizer of T (sorted categories)
  double tstar = 0.0;           // sum_c g_c(xstar_c) = T(x*) - offset
  GroupAlloc wa, wb;            // buffers of the walks of prepare()
  std::vector<double> lp; // log q_c
  std::vector<double> pr; // q_c: the masses are under Mult(n, q), q = p
                          // by default (q != p: power of the test)
  std::vector<double> p;  // sorted probabilities
  std::vector<double> P;  // P[c] = p[0] + ... + p[c]
  double mass = 0.0;
  int64_t popped = 0, evaluated = 0;
  bool stop = false;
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
  FM_ALWAYS_INLINE double lg(int c, int t) const { return t * lp[c] - lf[t]; }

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
      if (gflo[c] > gfhi[c]) {
        for (int t = lo; t <= hi; ++t)
          G[t] = terms(c, t);
        gflo[c] = lo;
        gfhi[c] = hi;
      } else {  // both ranges contain xstar[c]: the union is an interval
        for (int t = lo; t < gflo[c]; ++t)
          G[t] = terms(c, t);
        for (int t = gfhi[c] + 1; t <= hi; ++t)
          G[t] = terms(c, t);
        gflo[c] = std::min(gflo[c], lo);
        gfhi[c] = std::max(gfhi[c], hi);
      }
    }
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

  void rows_pair(int M, double partT, double partLP) {
    auto psi = [&](int y) { return g(1, y) + g(0, M - y); };
    const double lim = limit_exact - partT;
    const int ya = row_lo(M), yb = row_hi(M);
    if (ya > yb)
      return;
    const int y0 = argmin(ya, yb, guess(1, M), psi);
    ++evaluated;
    if (!(psi(y0) < lim))
      return;
    const int hi = gallop_up(y0, yb, hint_hi, psi, lim, evaluated);
    const int lo = gallop_down(y0, hint_lo, psi, lim, evaluated, ya);
    hint_lo = lo;
    hint_hi = hi;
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
    mass += std::exp(partLP + M * log_p01 - lf[M]) * binom.range(M, lo, hi);
    if (mass > 1.0 - theta)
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
    if (xa > xb)
      return;
    const int x0 = argmin(xa, xb, guess(c, M), phi);
    for (int x = x0; x <= xb && !stop; ++x) {
      if (!(phi(x) < lim))
        break;
      if (out_x)
        cur[c] = x;
      rec(c - 1, M - x, partT + g(c, x), partLP + lg(c, x));
    }
    for (int x = x0 - 1; x >= xa && !stop; --x) {
      if (!(phi(x) < lim))
        break;
      if (out_x)
        cur[c] = x;
      rec(c - 1, M - x, partT + g(c, x), partLP + lg(c, x));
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
  s.mass = 0.0;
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
    s.cap = need;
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
  s.binom.init(s.pr[1] / p01, s.lf, n);
}

static void scan_set_threshold(SublevelScan &s, double thresh) {
  s.limit_exact = thresh - s.offset;
  s.margin = 1e-9 * (1.0 + std::abs(thresh) + std::abs(s.offset));
  s.prepare(s.limit_exact + s.margin);
}

static PValueResult pvalue_rows_impl(const std::vector<double> &p_in,
                                       const std::vector<int> &x_obs,
                                       const std::string &stat, double lam,
                                       double theta, double rtol) {
  const int d = static_cast<int>(p_in.size());
  int n = 0;
  for (int v : x_obs)
    n += v;
  // One scan per thread, reused: its buffers keep their size between calls
  // (allocations were a third of the time of a small p-value).
  static thread_local SublevelScan s;
  static thread_local std::vector<int> order, sorted_of;
  scan_setup(s, order, p_in, n, stat, lam, theta);
  sorted_of.resize(d);
  for (int c = 0; c < d; ++c)
    sorted_of[order[c]] = c;
  double t_obs = s.offset;  // summed in the original order
  for (int i = 0; i < d; ++i)
    t_obs += s.terms(sorted_of[i], x_obs[i]);
  scan_set_threshold(s, t_obs - rtol * std::max(std::abs(t_obs), 1.0));
  s.rec(d - 1, n, 0.0, cached_tables().log_fact[n]);
  double pv = 1.0 - s.mass;
  return {pv > 0.0 ? pv : 0.0, s.stop, s.popped, s.evaluated};
}

// Mass of the sublevel set {T < t}, under Mult(n, q) (q = p by default; with
// q != p, 1 - mass is the power at q of the test that rejects when T >= t).
struct SublevelResult {
  double mass;
  int64_t size, evaluated;
};

static SublevelResult sublevel_impl(const std::vector<double> &p_raw, int n,
                                      double t, const std::string &stat,
                                      double lam,
                                      const std::vector<double> &q_raw = {}) {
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
  s.rec(d - 1, n, 0.0, cached_tables().log_fact[n]);
  return {s.mass, s.popped, s.evaluated};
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
static LevelResult critical_level(SublevelScan &s, double eps, double scale,
                                  int max_iter, double accept = 0.0) {
  const int d = s.d;
  const double lf_n = cached_tables().log_fact[s.n];
  const double t_min = s.offset + s.tstar;
  int passes = 0;
  int64_t size = 0;
  auto mass_at = [&](double t) {
    s.mass = 0.0;
    s.popped = 0;
    s.stop = false;
    s.hint_lo = s.hint_hi = -1;
    s.binom.forget_seen();
    scan_set_threshold(s, t);
    s.rec(d - 1, s.n, 0.0, lf_n);
    ++passes;
    size = s.popped;
    return s.mass;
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
    return {1.0, false, 0, 0};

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
  return {pv, false, s.calls, s.evals + s.adds};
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

// Exact p-value P(T(X) >= T(x) - tau) for X ~ Mult(n, p), n = sum(x),
// tau = rtol * max(|T(x)|, 1). method "rows" (this package) or "bb" (the
// branch and bound of Bejerano et al., for benchmarks). With theta > 0 the
// computation may stop early and only report p < theta (below_theta).
inline PValueResult pvalue(const std::vector<double> &p_raw,
                           const std::vector<int> &x,
                           const std::string &stat = "chisq",
                           double lam = 2.0 / 3.0,
                           const std::string &method = "rows",
                           double theta = 0.0, double rtol = 1e-8) {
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
  if (method == "rows")
    return pvalue_rows_impl(p, x, stat, lam, theta, rtol);
  if (method == "bb")
    return pvalue_bb_impl(p, x, stat, lam, rtol);
  throw std::runtime_error("method must be 'rows' or 'bb'");
}

// P(T(X) < t) for X ~ Mult(n, p).
inline double cdf(const std::vector<double> &p_raw, int n, double t,
                  const std::string &stat = "chisq", double lam = 2.0 / 3.0) {
  checked_probs(p_raw, "p");
  return sublevel_impl(p_raw, n, t, stat, lam).mass;
}

// Smallest t with P(T(X) >= t) <= alpha, for X ~ Mult(n, p).
inline double critical_value(const std::vector<double> &p_raw, int n,
                             double alpha, const std::string &stat = "chisq",
                             double lam = 2.0 / 3.0) {
  const std::vector<double> p = checked_probs(p_raw, "p");
  if (n <= 0)
    throw std::runtime_error("n must be positive");
  if (!(alpha > 0.0 && alpha < 1.0))
    throw std::runtime_error("alpha must be in (0, 1)");
  SublevelScan s;
  std::vector<int> order;
  scan_setup(s, order, p, n, stat, lam, 0.0);
  const double scale = stat == "prob" ? 1.0 : 2.0;
  return critical_level(s, alpha, scale, 200).t;
}

// P_q(T_p(X) >= t) for X ~ Mult(n, q), T computed with p: the power at q of
// the test of the null p that rejects when T >= t.
inline double power(const std::vector<double> &p_raw,
                    const std::vector<double> &q_raw, int n, double t,
                    const std::string &stat = "chisq",
                    double lam = 2.0 / 3.0) {
  checked_probs(p_raw, "p");
  checked_probs(q_raw, "q");
  const double m = sublevel_impl(p_raw, n, t, stat, lam, q_raw).mass;
  return m < 1.0 ? 1.0 - m : 0.0;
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
  s.mass = 0.0;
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
  s.rec(s.d - 1, n, 0.0, cached_tables().log_fact[n]);
  s.out_x = nullptr;
  s.out_p = nullptr;
  r.mass = s.mass;
  r.level = lv.t;
  r.passes = lv.passes + 1;
  return r;
}

}  // namespace fastmultinomial
