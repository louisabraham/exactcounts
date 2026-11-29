// Exact conditional test for 2 x k tables (header-only, C++17).
//
// Given the column totals c_i = x_i + y_i, the counts x of sample 1 are
// multivariate hypergeometric:
//   P(x) = prod_i C(c_i, x_i) / C(N, n1),  0 <= x_i <= c_i,  sum x_i = n1.
// p-value = P(T(X) >= T(x_obs)) with T separable and convex in x:
//   "prob" : T = -log P(x)                (Fisher-Freeman-Halton ordering)
//   "chisq": T = N^2/(n1 n2) sum (x_i - n1 c_i/N)^2 / c_i   (Pearson X^2)
// Ties: a table counts as "at least as extreme" when T >= T_obs - tau,
// tau = 1e-7 ("prob") or 1e-8 max(|T_obs|, 1) ("chisq").
//
// Method (after the empty columns are dropped):
//   k = 2, 3: Small2k (below). The last two columns are in closed form:
//     given the rest, T is convex in the count of the pair, so the tail is
//     two sums of a hypergeometric law, from the boundary outward (O(1) set-up,
//     no table of log factorials; fast for any n and any p). For k = 3, the
//     two tails change from one total of the pair to the next by a few
//     terms (tail_update.hpp): O(sqrt N) in all, instead of O(N).
//   k >= 4: the network method of rxc.hpp (table_rxc): its nodes (the
//     remaining total) are shared, while the work of Small2k grows as the
//     product of the column ranges.
// max_seconds > 0: the result after this time is a certified bound
// (exact = false, p_lower <= p <= p_upper).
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
    if (x[j] < 0 || y[j] < 0) throw std::invalid_argument("counts must be non-negative");
    n1 += x[j];
    n2 += y[j];
  }
  if (n1 == 0 || n2 == 0) throw std::invalid_argument("each sample must have at least one observation");
  if (n1 + n2 > 100000000LL) throw std::invalid_argument("total count too large");
  return {(int)n1, (int)n2};
}

// ---- 2 x 2 tables: one free cell, x ~ hypergeometric. No table of log
// factorials (O(1) set-up for any n).
// log of the binomial probability C(n, x) p^x q^(n-x) with the saddle point
// form (Loader 2000, as R dbinom): relative error near 1e-15 for any n.
inline double stirlerr(double n) {  // log(n!) - log(sqrt(2 pi n) (n / e)^n)
  const double S0 = 1.0 / 12, S1 = 1.0 / 360, S2 = 1.0 / 1260, S3 = 1.0 / 1680, S4 = 1.0 / 1188;
  if (n <= 15) return std::lgamma(n + 1.0) - (n + 0.5) * std::log(n) + n - 0.918938533204672741780329736406;
  const double nn = n * n;
  if (n > 500) return (S0 - S1 / nn) / n;
  if (n > 80) return (S0 - (S1 - S2 / nn) / nn) / n;
  if (n > 35) return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
  return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
}
inline double bd0(double x, double np) {  // x log(x / np) + np - x, without cancellation
  if (std::fabs(x - np) < 0.1 * (x + np)) {
    double v = (x - np) / (x + np), s = (x - np) * v, ej = 2 * x * v;
    v *= v;
    for (int j = 1; j < 1000; ++j) {
      ej *= v;
      const double s1 = s + ej / (2 * j + 1);
      if (s1 == s) return s1;
      s = s1;
    }
    return s;
  }
  return x * std::log(x / np) + np - x;
}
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

// Hypergeometric law for TailTracker (tail_update.hpp): Y_m = white balls
// in m draws from c0 white and c1 black balls.
struct HypLaw {
  int c0 = 0, c1 = 0;
  int lo(int m) const { return std::max(0, m - c1); }
  int hi(int m) const { return std::min(c0, m); }
  double h(int m, int y) const { return double(c0 - y) / (double(c0) + c1 - m); }
  double ry(int m, int y) const {
    return double(c0 - y) * (m - y) / ((y + 1.0) * (double(c1) - m + y + 1));
  }
  double rm(int m, int y) const {
    return (double(c1) - m + y) / (m + 1.0 - y) * ((m + 1.0) / (double(c0) + c1 - m));
  }
  double lpmf(int m, int y) const { return ldhyper(y, c0, c1, m); }
};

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
// hypergeometric tails); only the values between them are listed.
// Truncation: a branch with probability below theta = 1e-17 P(x_obs) /
// (k prod_j (c_j + 1)) is not listed; all these branches together have a
// mass below 1e-17 P(x_obs) <= 1e-17 p.
// T: "prob": -sum log C(c_j, x_j) (+ a constant); "chisq": Pearson X^2.
// Ties: T >= T_obs - tau, as table_2xk.
struct Small2k {
  bool chisq = false;
  int k = 0, n1 = 0, N = 0;
  std::vector<int> c, capR;       // capR[j] = sum of c_l, l >= j
  std::vector<double> e, lfc;     // chisq: expected counts; prob: log c_j!
  double K = 0, lim = 0, logth = 0;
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
    if (maxsec > 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > maxsec)
      throw std::runtime_error("time limit");
  }

  double phi(int j, int x) const {
    if (chisq) { const double d = x - e[j]; return K * d * d / c[j]; }
    if (big) return -ldbinom(x, c[j], 0.5, 0.5);
    return -(lfc[j] - std::lgamma(x + 1.0) - std::lgamma(c[j] - x + 1.0));
  }

  void init(bool chisq_, const std::vector<int>& cc, int n1_) {
    chisq = chisq_; c = cc; k = (int)c.size(); n1 = n1_;
    N = 0;
    for (int v : c) N += v;
    big = N > 1000000;
    capR.assign(k + 1, 0);
    for (int j = k - 1; j >= 0; --j) capR[j] = capR[j + 1] + c[j];
    K = double(N) * N / (double(n1) * (N - n1));
    e.resize(k); lfc.resize(k);
    for (int j = 0; j < k; ++j) { e[j] = double(n1) * c[j] / N; lfc[j] = std::lgamma(c[j] + 1.0); }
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
    // listed: x in (xa, xb) with lw + log P(x) >= logth (log-concave: an interval)
    const double need = logth - lw;
    auto lp = [&](int x) { ++work; return h.lp(x); };
    if (lp(h.mode) < need) return;
    auto neg = [&](int x) { return -lp(x); };  // convex
    const int lo = std::max(xa + 1, down_end(neg, h.lo, h.mode, -need, h.mode) + 1);
    const int hi = std::min(xb - 1, up_end(neg, h.mode, h.hi, -need, h.mode) - 1);
    for (int x = lo; x <= hi; ++x) level(j + 1, s - x, past + phi(j, x), lw + h.lp(x));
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
// x: counts of row 1, n1 = sum x (0 < n1 < N).
// max_seconds > 0: after this time, the result is a certified bound
// [p found so far, log_bound of rxc.hpp], exact = false.
inline TestResult small_2xk(std::vector<int> c, std::vector<int> x, int n1, bool chisq, double max_seconds = 0) {
  const int k = (int)c.size();
  std::vector<int> o(k);
  for (int j = 0; j < k; ++j) o[j] = j;
  std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return c[a] < c[b]; });
  std::vector<int> cs(k), xs(k);
  for (int j = 0; j < k; ++j) { cs[j] = c[o[j]]; xs[j] = x[o[j]]; }
  Small2k S;
  S.update = use_pair_update(k);
  S.init(chisq, cs, n1);
  double Tobs = 0, lpobs = 0;
  const double pp = double(n1) / S.N, qq = double(S.N - n1) / S.N;
  for (int j = 0; j < k; ++j) { Tobs += S.phi(j, xs[j]); lpobs += ldbinom(xs[j], cs[j], pp, qq); }
  lpobs -= ldbinom(n1, S.N, pp, qq);  // log P(x_obs)
  const double statistic = chisq ? Tobs : -lpobs;
  const std::string method = chisq ? "2xk-pair-chisq" : "2xk-pair-prob";
  S.lim = Tobs - (chisq ? 1e-8 * std::max(std::fabs(Tobs), 1.0) : 1e-7);
  double lcount = std::log(double(k));
  for (int j = 0; j + 2 < k; ++j) lcount += std::log(cs[j] + 1.0);
  S.logth = std::log(1e-17) + lpobs - lcount;
  // A = log(n1! n2! prod c_j! / N!), for the certified bound of a stopped search
  double A = std::lgamma(n1 + 1.0) + std::lgamma(S.N - n1 + 1.0) - std::lgamma(S.N + 1.0);
  for (int v : cs) A += std::lgamma(v + 1.0);
  const double lb = detail_rxc::log_bound({n1, S.N - n1}, cs, S.N, A, chisq, lpobs, S.lim);
  S.maxsec = detail_rxc::search_seconds(max_seconds, lb);
  S.t0 = std::chrono::steady_clock::now();
  try {
    if (k == 2) S.acc.add(S.pair(n1, S.lim));
    else S.level(0, n1, 0.0, 0.0);
  } catch (const std::runtime_error& e) {
    if (std::string(e.what()) != "time limit") throw;
    const double lo = std::min(1.0, std::max(0.0, S.acc.val()));
    return bounds_result(statistic, lo, std::max(lo, lb < 0 ? std::exp(lb) : 1.0), S.work, "2xk-bound (time limit)");
  }
  return exact_result(statistic, std::min(1.0, std::max(0.0, S.acc.val())), S.work, method);
}

}  // namespace detail_table2k

// Exact conditional test of homogeneity for a 2 x k table (rows x and y),
// conditional on both margins. stat = "prob" (Fisher-Freeman-Halton,
// statistic = -log P(x | margins)) or "chisq" (Pearson X^2).
// Columns with zero total are dropped.
inline TestResult table_2xk(const std::vector<int>& x, const std::vector<int>& y,
                            const std::string& stat = "prob", double max_seconds = 0) {
  namespace d = detail_table2k;
  if (stat != "prob" && stat != "chisq")
    throw std::invalid_argument("stat must be \"prob\" or \"chisq\"");
  const bool chisq = stat == "chisq";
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
  if (c.size() <= 3 && c.size() >= 2 && n1 > 0 && n1 < N) return d::small_2xk(c, xs, n1, chisq, max_seconds);
  if (c.size() >= 4 && n1 > 0 && n1 < N) {
    std::vector<std::vector<int>> t(2);
    for (const auto& p : col) { t[0].push_back(p.first); t[1].push_back(p.second); }
    return table_rxc(t, stat, 1, max_seconds);
  }
  return exact_result(0.0, 1.0, 0, chisq ? "2xk-chisq" : "2xk-prob");  // one column left: p = 1
}

}  // namespace exactcounts
