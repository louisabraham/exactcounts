// Exact conditional test for 2 x k tables (header-only, C++17).
//
// Given the column totals c_i = x_i + y_i, the counts x of sample 1 are
// multivariate hypergeometric:
//   P(x) = prod_i C(c_i, x_i) / C(N, n1),  0 <= x_i <= c_i,  sum x_i = n1.
// p-value = P(T(X) >= T(x_obs)) with T separable and convex in x:
//   "prob" : T = -log P(x)                (Fisher-Freeman-Halton ordering)
//   "chisq": T = N^2/(n1 n2) sum (x_i - n1 c_i/N)^2 / c_i   (Pearson X^2)
//   "llr"  : T = sum_i x_i log x_i + y_i log y_i   (the G-test; G = 2 (T + const))
// Ties: a table counts as "at least as extreme" when T >= T_obs - tau,
// tau = 1e-7 ("prob"), 1e-8 max(|T_obs|, 1) ("chisq") or as table_rxc ("llr").
// 2 x 2 tables also have the one-sided tests of Fisher (alternative "less":
// P(X_0 <= x_0), "greater": P(X_0 >= x_0), with X_0 the count of row 1,
// column 1), as R's fisher.test and scipy.stats.fisher_exact.
//
// Method (after the empty columns are dropped):
//   k = 2, 3: Small2k (below). The last two columns are in closed form:
//     given the rest, T is convex in the count of the pair, so the tail is
//     two sums of a hypergeometric law, from the boundary outward (O(1) set-up,
//     no table of log factorials; fast for any n and any p). For k = 3, the
//     two tails change from one total of the pair to the next by a few
//     terms (tail_update.hpp): O(sqrt N) in all, instead of O(N).
//   k >= 4: the network method of rxc.hpp (table_rxc, meet in the middle):
//     faster than Small2k, which has the same exponent for k = 4, 5 but a
//     larger constant. For k = 4, 5, when meet in the middle stops at its
//     memory limit, Small2k (no memory) runs with half of the time left.
// max_seconds > 0: the result after this time is a certified bound
// (exact = false, p_lower <= p <= p_upper).
// The method names are those of the paper: "bypass" (k = 2, 3: the closed form
// of the last two columns), "mitm" (k >= 4, table_rxc).
//
// Groups, LogFact and add_comp are also used by ranks.hpp.
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "lpmf.hpp"
#include "result.hpp"
#include "rxc.hpp"
#include "tail_update.hpp"

namespace exactcounts {
namespace detail_table2k {

// Table of log(j!) for j = 0..N; lchoose(n, k) = log C(n, k).
struct LogFact {
  std::vector<double> lf;
  explicit LogFact(int N) : lf(N + 1, 0.0) {
    for (int j = 1; j <= N; ++j) lf[j] = std::lgamma(j + 1.0);
  }
  double operator()(int n, int k) const { return lf[n] - lf[k] - lf[n - k]; }
};

// Compensated addition (Kahan-Babuska / Neumaier step).
inline void add_comp(double& total, double& comp, double term) {
  const double tt = total + term;
  comp += std::fabs(total) >= std::fabs(term) ? (total - tt) + term : (term - tt) + total;
  total = tt;
}

// Split of the k columns in two groups: 0..a-1 and a..k-1.
// start[i] = first column of the group of i; cap[i] = sum of c over the
// group up to i.
struct Groups {
  int k = 0, n1 = 0, N = 0, a = 0;
  std::vector<int> c;  // column totals, sorted decreasing
  std::vector<int> start, cap;

  void setup(const std::vector<int>& cc, int n1_) {
    c = cc;
    k = (int)c.size();
    n1 = n1_;
    N = 0;
    for (int v : c) N += v;
    a = (k + 1) / 2;
    start.resize(k);
    cap.resize(k);
    for (int i = 0; i < k; ++i) {
      start[i] = i < a ? 0 : a;
      cap[i] = (i == start[i] ? 0 : cap[i - 1]) + c[i];
    }
  }

  // F[i][r] = min of sum_{j in group, j <= i} g[j][z_j] over sum z_j = r,
  // r = 0..min(cap[i], n1). Greedy on the increments (g[j] convex).
  std::vector<std::vector<double>> greedy_min(const std::vector<std::vector<double>>& g) const {
    std::vector<std::vector<double>> F(k);
    for (int i = 0; i < k; ++i) {
      const int R = std::min(cap[i], n1);
      F[i].resize(R + 1);
      std::vector<int> z(i - start[i] + 1, 0);
      double cur = 0;
      for (int j = start[i]; j <= i; ++j) cur += g[j][0];
      F[i][0] = cur;
      for (int r = 1; r <= R; ++r) {
        int best = -1;
        double bi = 0;
        for (int j = start[i]; j <= i; ++j) {
          const int zj = z[j - start[i]];
          if (zj >= c[j]) continue;
          const double inc = g[j][zj + 1] - g[j][zj];
          if (best < 0 || inc < bi) { bi = inc; best = j; }
        }
        z[best - start[i]]++;
        cur += bi;
        F[i][r] = cur;
      }
    }
    return F;
  }

  // -log C(c_j, s) for each column j and s = 0..c_j.
  std::vector<std::vector<double>> neg_lchoose(const LogFact& lc) const {
    std::vector<std::vector<double>> gp(k);
    for (int i = 0; i < k; ++i) {
      gp[i].resize(c[i] + 1);
      for (int s = 0; s <= c[i]; ++s) gp[i][s] = -lc(c[i], s);
    }
    return gp;
  }
};

inline double at_or_inf(const std::vector<std::vector<double>>& F, int i, int r) {
  return (r < 0 || r >= (int)F[i].size()) ? 1e300 : F[i][r];
}

// Common input checks of the 2 x k functions. Returns n1 and n2.
inline std::pair<int, int> check_counts(const std::vector<int>& x, const std::vector<int>& y) {
  if (x.size() != y.size()) throw std::invalid_argument("x and y must have the same length");
  long long n1 = 0, n2 = 0;
  for (size_t j = 0; j < x.size(); ++j) {
    if (x[j] < 0 || y[j] < 0) throw std::invalid_argument("counts must be >= 0");
    n1 += x[j];
    n2 += y[j];
  }
  if (n1 == 0 || n2 == 0) throw std::invalid_argument("each row must have at least one observation");
  if (n1 + n2 > 100000000LL) throw std::invalid_argument("the total count must be at most 1e8");
  return {(int)n1, (int)n2};
}

// ---- 2 x 2 tables: one free cell, x ~ hypergeometric. No table of log
// factorials (O(1) set-up for any n).
// log of the binomial probability C(n, x) p^x q^(n-x) with the saddle point
// form (Loader 2000, as R dbinom): relative error near 1e-15 for any n.
using detail_lpmf::bd0;       // lpmf.hpp
using detail_lpmf::stirlerr;
inline double ldbinom(double x, double n, double p, double q) {
  if (x == 0) return n == 0 ? 0.0 : (p < q ? n * std::log1p(-p) : n * std::log(q));
  if (x == n) return q < p ? n * std::log1p(-q) : n * std::log(p);
  const double lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(x, n * p) - bd0(n - x, n * q);
  return lc - 0.5 * (1.8378770664093454835606594728112 + std::log(x) + std::log1p(-x / n));
}
// log P(X = x), X = white balls in `draws` draws from `white` + `black` balls
inline double ldhyper(int x, int white, int black, int draws) {
  const double N = double(white) + black, p = draws / N, q = (N - draws) / N;
  return ldbinom(x, white, p, q) + ldbinom(draws - x, black, p, q) - ldbinom(draws, N, p, q);
}

// Hypergeometric law: v = white balls in s draws from c0 white and c1 black
// balls, v in [lo, hi].
struct Hyp {
  int c0, c1, s, lo, hi, mode;
  Hyp(int c0_, int c1_, int s_) : c0(c0_), c1(c1_), s(s_) {
    lo = std::max(0, s - c1); hi = std::min(c0, s);
    mode = (int)((double(s) + 1) * (c0 + 1) / (double(c0) + c1 + 2));
    mode = std::min(hi, std::max(lo, mode));
  }
  double lp(int v) const { return ldhyper(v, c0, c1, s); }
  // sum of P(v), v = from, from + step, ..., to. Terms: the ratio of two
  // terms, with the log computed again every 128 steps (no drift).
  // tail = true: stop when the rest is below 1e-18 of the sum (the law is
  // log-concave: past the mode, the ratio decreases).
  double sum(int from, int to, int step, bool tail, std::int64_t& work) const {
    double acc = 0, t = 1, prev = -1, base = lp(from), total = 0;  // terms: exp(base) t
    for (int v = from, k = 0; step > 0 ? v <= to : v >= to; v += step, ++k) {
      if (k > 0) {
        if (k % 128 == 0) {
          total += std::exp(base) * acc;
          acc = 0; t = 1; base = lp(v);
        } else if (step > 0) {
          t *= double(c0 - v + 1) * (s - v + 1) / (double(v) * (c1 - s + v));
        } else {
          t *= double(v + 1) * (c1 - s + v + 1) / (double(c0 - v) * (s - v));
        }
      }
      ++work;
      acc += t;
      if (!tail) continue;
      const double cur = std::exp(base) * t;
      if ((step > 0 ? v >= mode : v <= mode) && prev > 0) {
        const double q = cur / prev;
        if (q < 1 && cur * q / (1 - q) < 1e-18 * (total + std::exp(base) * acc)) break;
      }
      prev = cur;
    }
    return total + std::exp(base) * acc;
  }
  // P(v <= a) + P(v >= b), a < b. A narrow centre (p not small): 1 - centre.
  double tails(int a, int b, std::int64_t& work) const {
    if (a < lo && b > hi) return 0.0;
    if (a >= b) return 1.0;
    const double N = double(c0) + c1;
    const double sd = std::sqrt(double(s) * c0 / N * c1 / N * (N - s) / std::max(1.0, N - 1));
    const int ca = std::max(a + 1, lo), cb = std::min(b - 1, hi);
    if (cb - ca + 1 <= 2 * sd + 2) {
      const double p = 1.0 - (ca <= cb ? sum(ca, cb, +1, false, work) : 0.0);
      if (p >= 0.1) return p;
    }
    return (a >= lo ? sum(std::min(a, hi), lo, -1, true, work) : 0.0) +
           (b <= hi ? sum(std::max(b, lo), hi, +1, true, work) : 0.0);
  }
};

// Hypergeometric law for TailTracker (tail_update.hpp).
struct LdHyper {
  double operator()(double y, double c0, double c1, double m) const { return ldhyper(y, c0, c1, m); }
};
using HypLaw = detail_tails::HypergeometricLaw<LdHyper>;

using detail_rxc::argmin;
using detail_rxc::down_end;
using detail_rxc::up_end;

// Exact test of a 2 x k table with k = 2..5 columns. Columns are sorted by
// total (increasing); the last two columns ("the pair") are the largest.
// Given the counts x_0..x_{k-3} of the first row in the other columns, the
// count y of the first row in the pair is hypergeometric and T is convex in
// y, so the part of the tail is y <= a or y >= b: two hypergeometric tails
// (Hyp::tails), no listing. The counts x_0..x_{k-3} are listed column by
// column: for column j and remaining total s, f(x) = past + phi_j(x) +
// min(s - x) (min(t) = the smallest T of the later columns with total t,
// greedy on the convex increments) is convex in x, so the values x with
// all completions in the tail are two outer intervals (their mass is two
// hypergeometric tails); only the values between them are listed. No
// branch is left out because of its probability.
// T: "prob": -sum log C(c_j, x_j) (+ a constant); "chisq": Pearson X^2.
// Ties: T >= T_obs - tau, as table_2xk.
struct Small2k {
  bool chisq = false;
  int kind = detail_rxc::kProb;  // TableStat
  int k = 0, n1 = 0, N = 0;
  std::vector<int> c, capR;       // capR[j] = sum of c_l, l >= j
  std::vector<double> e, lfc;     // chisq: expected counts; prob: log c_j!
  double K = 0, lim = 0;
  bool big = false;               // N > 1e6: precise log C (no lgamma)
  std::vector<std::vector<double>> mn;  // mn[j][t]: min of sum_{l >= j} phi_l, total t
  std::vector<int> ha, hb, hm;     // hints of the searches, per level
  detail_rxc::Neu acc;
  // Tails of the pair: summed again for each total s (direct), or changed
  // from the tails of the last s (update, see tail_update.hpp).
  bool update = false;
  detail_tails::TailTracker<HypLaw> plo, phi_up;
  std::int64_t work = 0, next_tick = 1 << 16;
  double maxsec = 0;
  std::chrono::steady_clock::time_point t0;
  void tick() {
    next_tick = work + (1 << 16);
    check_interrupt();
    if (maxsec > 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > maxsec)
      throw std::runtime_error("time limit");
  }

  double phi_raw(int j, int x) const {
    if (chisq) { const double d = x - e[j]; return K * d * d / c[j]; }
    if (kind == detail_rxc::kLlr) return detail_rxc::xlogx(x) + detail_rxc::xlogx(c[j] - x);
    if (big) return -ldbinom(x, c[j], 0.5, 0.5);
    return -(lfc[j] - std::lgamma(x + 1.0) - std::lgamma(c[j] - x + 1.0));
  }
  // The term of column j at the count x. For "prob" and "llr", each value
  // costs two lgamma (or logs), and the searches ask for the same values many
  // times: a direct-mapped cache per column keeps the last values (no set-up
  // cost, a fixed memory; a miss only computes the value again).
  struct TermCache {
    std::vector<int> key;
    std::vector<double> val;
    int mask = 0;
  };
  mutable std::vector<TermCache> tc;
  void init_cache() {
    tc.assign(chisq ? 0 : k, TermCache());
    for (auto& t : tc) {
      t.key.assign(4096, -1);
      t.val.assign(4096, 0.0);
      t.mask = 4095;
    }
  }
  double phi(int j, int x) const {
    if (chisq) return phi_raw(j, x);
    TermCache& t = tc[j];
    const int i = x & t.mask;
    if (t.key[i] == x) return t.val[i];
    const double v = phi_raw(j, x);
    t.key[i] = x;
    t.val[i] = v;
    return v;
  }

  void init(int kind_, const std::vector<int>& cc, int n1_) {
    kind = kind_; chisq = kind == detail_rxc::kChisq; c = cc; k = (int)c.size(); n1 = n1_;
    N = 0;
    for (int v : c) N += v;
    big = N > 1000000;
    capR.assign(k + 1, 0);
    for (int j = k - 1; j >= 0; --j) capR[j] = capR[j + 1] + c[j];
    K = double(N) * N / (double(n1) * (N - n1));
    e.resize(k); lfc.resize(k);
    for (int j = 0; j < k; ++j) { e[j] = double(n1) * c[j] / N; lfc[j] = std::lgamma(c[j] + 1.0); }
    init_cache();
    // mn[j][t], j >= 1, t = 0..min(n1, capR[j]): greedy on the increments
    mn.assign(k, {});
    for (int j = 1; j <= k - 2; ++j) {  // used by the levels j - 1 <= k - 3
      if (update && j == k - 2) continue;  // pair_min: no table
      const int T = std::min(n1, capR[j]);
      std::vector<int> z(k, 0);
      std::vector<double> inc(k), cur(k);
      double v = 0;
      for (int l = j; l < k; ++l) {
        cur[l] = phi(l, 0); v += cur[l];
        inc[l] = c[l] > 0 ? phi(l, 1) - cur[l] : 1e300;
      }
      mn[j].resize(T + 1);
      mn[j][0] = v;
      for (int t = 1; t <= T; ++t) {
        int b = j;
        for (int l = j + 1; l < k; ++l) if (inc[l] < inc[b]) b = l;
        v += inc[b];
        ++z[b];
        cur[b] += inc[b];
        inc[b] = z[b] < c[b] ? phi(b, z[b] + 1) - cur[b] : 1e300;
        mn[j][t] = v;
      }
    }
    ha.assign(k, 0); hb.assign(k, 0); hm.assign(k, 0);
    if (k >= 2) {
      plo.law.c0 = phi_up.law.c0 = c[k - 2];
      plo.law.c1 = phi_up.law.c1 = c[k - 1];
    }
    plo.upper = false;
    phi_up.upper = true;
    plo.reset();
    phi_up.reset();
  }

  // mn[j][t]. With update, the table of the pair (j = k - 2) is not built
  // (O(N) set-up): its minimum is found when needed (psi is convex, the
  // search starts from the last argmin; O(1) steps from one t to the next).
  int hmn = -1;
  double mn_at(int j, int t) {
    if (!(update && j == k - 2)) return mn[j][t];
    const int a = k - 2, b = k - 1;
    auto psi = [&](int y) { ++work; return phi(a, y) + phi(b, t - y); };
    const int lo = std::max(0, t - c[b]), hi = std::min(c[a], t);
    const int g = hmn >= 0 ? hmn : (int)(double(t) * c[a] / (double(c[a]) + c[b]));
    hmn = argmin(psi, lo, hi, g);
    return psi(hmn);
  }

  // tail mass of the pair (columns k-2, k-1) with total s, T of the pair >= thr
  double pair(int s, double thr) {
    const int a = k - 2, b = k - 1;
    const Hyp h(c[a], c[b], s);
    auto psi = [&](int y) { ++work; return phi(a, y) + phi(b, s - y); };
    if (h.lo == h.hi) return psi(h.lo) >= thr ? 1.0 : 0.0;
    const int m = argmin(psi, h.lo, h.hi, hm[a] ? hm[a] : h.mode);
    hm[a] = m;
    if (psi(m) >= thr) return 1.0;
    const int ya = down_end(psi, h.lo, m, thr, ha[a] ? ha[a] : m);
    const int yb = up_end(psi, m, h.hi, thr, hb[a] ? hb[a] : m);
    ha[a] = ya; hb[a] = yb;
    if (!update) return h.tails(ya, yb, work);
    return plo.get(s, ya, work) + phi_up.get(s, yb, work);
  }

  // column j, remaining total s, T of the filled columns = past, log
  // probability of the branch = lw
  void level(int j, int s, double past, double lw) {
    if (work >= next_tick) tick();
      if (j == k - 2) { acc.add(std::exp(lw) * pair(s, lim - past)); return; }
    const Hyp h(c[j], capR[j + 1], s);
    auto f = [&](int x) { ++work; return past + phi(j, x) + mn_at(j + 1, s - x); };
    const int m = argmin(f, h.lo, h.hi, hm[j] ? hm[j] : h.mode);
    hm[j] = m;
    if (f(m) >= lim) { acc.add(std::exp(lw)); return; }
    const int xa = down_end(f, h.lo, m, lim, ha[j] ? ha[j] : m);
    const int xb = up_end(f, m, h.hi, lim, hb[j] ? hb[j] : m);
    ha[j] = xa; hb[j] = xb;
    const double out = (xa >= h.lo || xb <= h.hi) ? h.tails(xa, xb, work) : 0.0;
    if (out > 0) acc.add(std::exp(lw) * out);
    // listed: the values x in (xa, xb), which have completions on both sides of lim
    // (log P(x) from the last one by the ratio of two terms, computed again
    // from its formula every 64 values: no drift)
    const int lo = std::max(xa + 1, h.lo), hi = std::min(xb - 1, h.hi);
    double l = 0;
    for (int x = lo; x <= hi; ++x) {
      if (((x - lo) & 63) == 0) l = h.lp(x);
      else l += std::log(double(h.c0 - x + 1) * (h.s - x + 1) / (double(x) * (h.c1 - h.s + x)));
      level(j + 1, s - x, past + phi(j, x), lw + l);
    }
  }
};

// Method of the tails of the pair (Small2k::update). Auto: update for
// k = 3, direct for k = 2. Measured (experiments/bench/tails_dev, N = 1e2 to
// 1e7): for k = 3, update is never slower (1 to 190 times faster; O(sqrt N)
// instead of O(N)). For k = 2 there is one pair only, so update gives no
// gain; at p near 0.5 it is slower (the direct sums use 1 - centre).
inline bool use_pair_update(int k) {
  switch (tail_method_option) {
  case TailMethod::Direct: return false;
  case TailMethod::Update: return true;
  default: return k >= 3;
  }
}

// p-value of a 2 x k table, k = 2..5 (Small2k). c: column totals (> 0),
// x: counts of row 1, n1 = sum x (0 < n1 < N). kind: TableStat.
// max_seconds > 0: after this time, the result is a certified bound
// [p found so far, log_bound of rxc.hpp], exact = false.
inline TestResult small_2xk(std::vector<int> c, std::vector<int> x, int n1, int kind, double max_seconds = 0) {
  const int k = (int)c.size();
  const bool chisq = kind == detail_rxc::kChisq, llr = kind == detail_rxc::kLlr;
  std::vector<int> o(k);
  for (int j = 0; j < k; ++j) o[j] = j;
  std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return c[a] < c[b]; });
  std::vector<int> cs(k), xs(k);
  for (int j = 0; j < k; ++j) { cs[j] = c[o[j]]; xs[j] = x[o[j]]; }
  Small2k S;
  S.update = use_pair_update(k);
  S.init(kind, cs, n1);
  double Tobs = 0, lpobs = 0;
  const double pp = double(n1) / S.N, qq = double(S.N - n1) / S.N;
  for (int j = 0; j < k; ++j) { Tobs += S.phi(j, xs[j]); lpobs += ldbinom(xs[j], cs[j], pp, qq); }
  lpobs -= ldbinom(n1, S.N, pp, qq);  // log P(x_obs)
  // G = 2 (T + N log N - n1 log n1 - n2 log n2 - sum c log c)
  double gconst = detail_rxc::xlogx(S.N) - detail_rxc::xlogx(n1) - detail_rxc::xlogx(S.N - n1);
  for (int v : cs) gconst -= detail_rxc::xlogx(v);
  const double Gobs = 2 * (Tobs + gconst);
  const double statistic = chisq ? Tobs : llr ? std::max(0.0, Gobs) : -lpobs;
  S.lim = Tobs - (chisq ? 1e-8 * std::max(std::fabs(Tobs), 1.0)
                  : llr ? 1e-8 * std::max(Gobs / 2, 1.0) + 1e-13 * std::fabs(Tobs) : 1e-7);
  // A = log(n1! n2! prod c_j! / N!), for the certified bound of a stopped search
  double A = std::lgamma(n1 + 1.0) + std::lgamma(S.N - n1 + 1.0) - std::lgamma(S.N + 1.0);
  for (int v : cs) A += std::lgamma(v + 1.0);
  const double lb = detail_rxc::log_bound({n1, S.N - n1}, cs, S.N, A, kind, lpobs, S.lim);
  S.maxsec = detail_rxc::search_seconds(max_seconds, lb);
  S.t0 = std::chrono::steady_clock::now();
  try {
    if (k == 2) S.acc.add(S.pair(n1, S.lim));
    else S.level(0, n1, 0.0, 0.0);
  } catch (const std::runtime_error& e) {
    if (std::string(e.what()) != "time limit") throw;
    const double lo = std::min(1.0, std::max(0.0, S.acc.val()));
    return bounds_result(statistic, lo, std::max(lo, lb < 0 ? std::exp(lb) : 1.0), S.work, "bypass",
                         "time limit; lower: the tables found; upper: a count of the tables");
  }
  return exact_result(statistic, std::min(1.0, std::max(0.0, S.acc.val())), S.work, "bypass");
}

// One-sided test of Fisher of a 2 x 2 table [[x0, x1], [y0, y1]]: "less":
// P(X_0 <= x0), "greater": P(X_0 >= x0), X_0 hypergeometric given the
// margins. The statistic is x0.
inline TestResult fisher_one_sided(const std::vector<int>& x, const std::vector<int>& y, bool less) {
  const int c0 = x[0] + y[0], c1 = x[1] + y[1], s = x[0] + x[1];
  if (c0 == 0 || c1 == 0 || s == 0 || s == c0 + c1) return exact_result(x[0], 1.0, 0, "trivial");
  const Hyp h(c0, c1, s);
  std::int64_t work = 0;
  const double p = less ? h.tails(x[0], h.hi + 1, work) : h.tails(h.lo - 1, x[0], work);
  return exact_result(x[0], std::min(1.0, std::max(0.0, p)), work, "bypass");
}

}  // namespace detail_table2k

// Exact conditional test of homogeneity for a 2 x k table (rows x and y),
// conditional on both margins. stat = "prob" (Fisher-Freeman-Halton,
// statistic = -log P(x | margins)), "chisq" (Pearson X^2) or "llr" (G).
// alternative: "two-sided", or for a 2 x 2 table "less" or "greater" (one-sided
// test of Fisher; the statistic is then x[0], and stat is not used).
// Columns with zero total are dropped.
inline TestResult table_2xk(const std::vector<int>& x, const std::vector<int>& y,
                            const std::string& stat = "prob", double max_seconds = 0,
                            const std::string& alternative = "two-sided") {
  namespace d = detail_table2k;
  const int kind = detail_rxc::table_stat(stat);
  check_max_seconds(max_seconds);
  if (!std::isfinite(max_seconds)) max_seconds = 0;
  if (alternative != "two-sided") {
    if (alternative != "less" && alternative != "greater")
      throw std::invalid_argument("alternative must be 'two-sided', 'less' or 'greater'");
    if (x.size() != 2 || y.size() != 2)
      throw std::invalid_argument("table_test: alternative 'less' and 'greater' are for 2 x 2 tables only");
    long long total = 0;
    for (int v : {x[0], x[1], y[0], y[1]}) {
      if (v < 0) throw std::invalid_argument("counts must be >= 0");
      total += v;
    }
    if (total > 100000000LL) throw std::invalid_argument("the total count must be at most 1e8");
    return d::fisher_one_sided(x, y, alternative == "less");  // an empty row or column: p = 1
  }
  d::check_counts(x, y);
  // drop empty columns, sort by total decreasing
  std::vector<std::pair<int, int>> col;
  for (size_t j = 0; j < x.size(); ++j)
    if (x[j] + y[j] > 0) col.push_back({x[j], y[j]});
  std::sort(col.begin(), col.end(),
            [](const auto& p, const auto& q) { return p.first + p.second > q.first + q.second; });
  std::vector<int> c, xs;
  int n1 = 0, N = 0;
  for (const auto& p : col) {
    c.push_back(p.first + p.second);
    xs.push_back(p.first);
    n1 += p.first;
    N += p.first + p.second;
  }
  if (c.size() <= 3 && c.size() >= 2 && n1 > 0 && n1 < N) return d::small_2xk(c, xs, n1, kind, max_seconds);
  if (c.size() >= 4 && n1 > 0 && n1 < N) {
    std::vector<std::vector<int>> t(2);
    for (const auto& p : col) { t[0].push_back(p.first); t[1].push_back(p.second); }
    if (c.size() > 5) return table_rxc(t, stat, 1, max_seconds);
    // k = 4, 5: meet in the middle is faster, but it can stop at its memory
    // limit; then the last-level bypass (no memory) gets half of the time left
    detail_rxc::MemoryFallback fb = [&](double secs, TestResult& out) {
      TestResult r = d::small_2xk(c, xs, n1, kind, secs);
      if (!r.exact) return false;
      r.note = "meet in the middle stopped at its memory limit; last-level bypass";
      out = r;
      return true;
    };
    return table_rxc_with(t, stat, 1, max_seconds, fb);
  }
  return exact_result(0.0, 1.0, 0, "trivial");  // one column left: p = 1
}

}  // namespace exactcounts
