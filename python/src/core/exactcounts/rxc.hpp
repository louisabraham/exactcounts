// Exact conditional test for r x c contingency tables (both margins fixed).
// Network algorithm with meet in the middle. Header-only, C++17.
//
//   TestResult table_rxc(table, stat = "prob", threads = 1, max_seconds = 0);
//
// Given the row totals R and the column totals C, a table x has probability
//   P(x) = prod R_i! prod C_j! / (N! prod x_ij!).
// The p-value is P(T(X) >= T(x_obs)) with T separable over the cells:
//   prob : T = sum log x_ij!              (Fisher-Freeman-Halton ordering)
//   chisq: T = sum (x_ij - e_ij)^2 / e_ij  (Pearson X^2), e_ij = R_i C_j / N
// Ties: T >= T_obs - tau, tau = 1e-7 (prob, as R fisher.test) or
// 1e-8 max(|T_obs|, 1) (chisq).
// The returned statistic is -log P(x_obs | margins) for "prob" and Pearson
// X^2 for "chisq".
//
// Network. The table is filled column by column (the rows are the smaller
// dimension). The node at stage k is the vector of the remaining row totals
// before column k. Rows that are exchangeable for T (all rows for "prob";
// rows with the same total R_i for "chisq") are sorted, so many partial
// tables go to the same node. Given the node, column k is multivariate
// hypergeometric, and the rest of the table does not depend on the past.
// A path from the root to a node has a "past" value (the sum of T over the
// filled cells) and a mass (product of the hypergeometric probabilities).
//
// Bounds. For each node, a lower bound lb and an upper bound ub of the rest
// of T (the columns not yet filled):
//   lb: Lagrangian dual of min sum_ij g_ij(x_ij) with the row and column
//       totals as constraints (the cell problems are separable and convex).
//       Dual values: one round of coordinate ascent ("prob"); the exact
//       continuous optimum ("chisq"). Any dual values give a valid bound.
//   ub: each convex cell function is below its chord on [0, cap]; any dual
//       point of the resulting transportation LP bounds the max. For "prob"
//       also min(sum_i log rho_i!, sum_j log C_j!).
// Both bounds are sums over the cells, so a partial column x_0..x_i adds a
// non-negative penalty per filled cell. A past value P is "resolved" when
// P + lb >= T_obs - tau (all completions in the tail: its mass goes to the
// p-value) or P + ub < T_obs - tau (no completion in the tail: dropped).
//
// Discovery. From the root, stage by stage, each node u gets the range
// [pmin, pmax] of its past values that are not resolved. The columns of u
// are listed cell by cell (one hypergeometric draw per cell, exchangeable
// rows as one draw of their sum and then a partition). A branch whose
// penalty shows that all its completions are in the tail for P = pmin is
// not listed: its mass is summed directly from the hypergeometric terms (or
// as 1 - listed mass when that mass is < 1/2), so no mass is dropped and
// there is no truncation parameter. A branch with no completion in the tail
// for P = pmax is dropped. The other columns are the transitions of u.
//
// Lists and meet in the middle. Forward lists L(u) hold the distinct past
// values of node u with their masses (only values not resolved). Backward
// lists F(u) hold the distinct values of the rest of T with their
// conditional probabilities, only in the window [lim - pmax, lim - pmin]
// (lim = T_obs - tau); the mass above the window is one number Fin(u) (in the
// tail for every past of u), the mass below is dropped. Values of T closer
// than eps = 1e-13 max(1, |T_obs|) are merged (a hash on T rounded to eps);
// a merge moves a value by at most eps, so only a table with T within
// c * eps of lim can change side (eps is 1e6 times smaller than tau). At
// each step, the side (forward or backward) with the smaller number of new
// entries moves one stage; when both sides are at the same stage, each
// forward entry is joined with the sorted backward list of its node (suffix
// sums).
//
// Accuracy: the masses are products of exp(log binomial) terms. With log
// factorials in double precision, each table probability has a relative
// error of about 1e-16 N log N (about 1e-13 for N = 1000).
// Last two columns (tables with 3 columns, r = 3): the discovery and the
// lists stop at stage c - 2; for each forward entry (past P, mass m) of a
// node, the tail mass of the rest is found in closed form (last2): rows
// 0..r-3 of column c - 2 are listed, and for the two last rows the rest of T
// is convex in one count y, so its tail is y <= a or y >= b, two sums of a
// hypergeometric law. This removes the stage c - 1 nodes and transitions.
//
// Stopped search. When max_seconds > 0 (times from the start of the call):
//  1. Chernoff bounds with Hoelder (rxc_bounds.hpp), up to 0.05 max_seconds;
//     the upper bound is also at most exp(log_bound).
//  2. The exact search, until 0.45 max_seconds; when the upper bound of 1 is
//     below 1e-10, the decision does not depend on the exact value: the
//     search stops after at most 1 s and the result is the bounds of 1
//     (search_seconds).
//  3. When the search stops (time, or the memory limit): the bounds of
//     rxc_bounds.hpp (Fourier method and Chernoff bounds on the lattice of
//     the partial sums), until 0.9 max_seconds, then the bound search (see
//     bound_search) until max_seconds, unless the interval is already
//     narrow (width <= 2 % of p_upper). The result is the intersection of
//     all the certified intervals (exact = false).
//
// Memory: the transitions of all stages are kept (24 bytes each); more than
// 1e8 transitions stop the search ("memory limit", a bound as above).
#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#ifdef RXC_TRACE
#include <cstdio>
#endif
#include <cmath>
#include <cstdint>
#include <exception>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "result.hpp"
#include "tail_update.hpp"
#include "rxc_bounds.hpp"

namespace exactcounts {
namespace detail_rxc {

// Neumaier compensated sum.
struct Neu {
  double s = 0, c = 0;
  void add(double v) {
    double t = s + v;
    c += std::fabs(s) >= std::fabs(v) ? (s - t) + v : (v - t) + s;
    s = t;
  }
  double val() const { return s + c; }
};

struct Trans { int child; double g, h; };  // child node, T of the column, probability
using Ent = std::pair<double, double>;      // (T, mass)

// Sorts by T and merges the entries whose T is at most eps above the first
// T of a group.
inline void merge(std::vector<Ent>& v, double eps) {
  if (v.size() < 2) return;
  std::sort(v.begin(), v.end(), [](const Ent& a, const Ent& b) { return a.first < b.first; });
  size_t o = 0;
  for (size_t k = 1; k < v.size(); ++k) {
    if (v[k].first - v[o].first <= eps) v[o].second += v[k].second;
    else v[++o] = v[k];
  }
  v.resize(o + 1);
}

// Sums the masses of entries with equal T (key: T rounded to a grid of step
// q; two values closer than q can stay apart, which is only slower).
struct Acc {
  std::vector<std::int64_t> key;
  std::vector<Ent> val;
  std::vector<std::uint32_t> used;
  size_t mask = 0;
  double inv = 1;
  void init(double q) { inv = 1 / q; key.assign(64, INT64_MIN); val.resize(64); mask = 63; used.clear(); }
  void grow() {
    std::vector<Ent> items;
    for (auto u : used) items.push_back(val[u]);
    const size_t cap = key.size() * 2;
    key.assign(cap, INT64_MIN); val.resize(cap); mask = cap - 1; used.clear();
    for (auto& e : items) add(e.first, e.second);
  }
  void add(double T, double w) {
    const std::int64_t k = std::llround(T * inv);
    size_t i = (std::uint64_t(k) * 0x9E3779B97F4A7C15ull) >> 20 & mask;
    while (key[i] != k) {
      if (key[i] == INT64_MIN) {
        if (used.size() * 2 >= key.size()) { grow(); add(T, w); return; }
        key[i] = k; val[i] = {T, 0.0}; used.push_back((std::uint32_t)i);
        break;
      }
      i = (i + 1) & mask;
    }
    val[i].second += w;
  }
  // moves the entries to out (sorted by T, merged) and clears
  void take(std::vector<Ent>& out, double eps) {
    out.clear();
    for (auto u : used) { out.push_back(val[u]); key[u] = INT64_MIN; }
    used.clear();
    merge(out, eps);
  }
};

// The nodes of one stage.
struct Stage {
  int r = 0;
  std::vector<int> st;          // node u: st[u r .. u r + r)
  std::vector<int> slot;        // hash table of the nodes
  size_t mask = 0;
  std::vector<double> lb, ub;   // bounds of the rest of T
  std::vector<double> ubl;      // LP part of ub (a sum over the cells)
  std::vector<double> th, m0;   // lb terms of the cells of this column (r per node)
  std::vector<double> tu, cm;   // ubl terms of the cells of this column (r per node)
  std::vector<double> pmin, pmax, bulk;
  std::vector<size_t> tb;       // transitions of u: tr[tb[u] .. tb[u + 1])
  std::vector<Trans> tr;
  int size() const { return (int)(st.size() / r); }
  const int* s(int u) const { return st.data() + (size_t)u * r; }
  static std::uint64_t hs(const int* x, int r) {
    std::uint64_t h = 0x9E3779B97F4A7C15ull;
    for (int i = 0; i < r; ++i) { h ^= (std::uint32_t)x[i]; h *= 0xff51afd7ed558ccdull; h ^= h >> 29; }
    return h;
  }
  void rehash(size_t cap) {
    slot.assign(cap, -1); mask = cap - 1;
    for (int u = 0; u < size(); ++u) {
      size_t i = hs(s(u), r) & mask;
      while (slot[i] >= 0) i = (i + 1) & mask;
      slot[i] = u;
    }
  }
  // (index, true if new)
  std::pair<int, bool> add(const int* x) {
    if (slot.empty() || (size_t)size() * 2 >= slot.size()) rehash(slot.empty() ? 64 : slot.size() * 2);
    size_t i = hs(x, r) & mask;
    while (slot[i] >= 0) {
      const int* y = s(slot[i]);
      int q = 0;
      while (q < r && x[q] == y[q]) ++q;
      if (q == r) return {slot[i], false};
      i = (i + 1) & mask;
    }
    slot[i] = size();
    st.insert(st.end(), x, x + r);
    return {slot[i], true};
  }
};

// One hypergeometric draw: x successes in `draws` draws from a population of
// `pop` with `succ` successes.
struct Draw {
  const double* lf;
  int lo, hi, mode, succ, pop, draws;
  double base;
  Draw(const double* lf_, int pop_, int succ_, int draws_) : lf(lf_), succ(succ_), pop(pop_), draws(draws_) {
    lo = std::max(0, draws - (pop - succ)); hi = std::min(succ, draws);
    base = -lC(pop, draws);
    mode = (int)((double(draws) + 1) * (succ + 1) / (pop + 2));
    mode = std::min(hi, std::max(lo, mode));
  }
  double lC(int n, int k) const { return lf[n] - lf[k] - lf[n - k]; }
  double lh(int x) const { return lC(succ, x) + lC(pop - succ, draws - x) + base; }
  // sum of h(x) for x from `from` by `step` to `to`; stops when the rest is
  // < 1e-18 of the sum (geometric bound: the distribution is log-concave)
  double tail(int from, int to, int step) const {
    double acc = 0, prev = -1;
    for (int x = from; step > 0 ? x <= to : x >= to; x += step) {
      double t = std::exp(lh(x));
      acc += t;
      bool past = step > 0 ? x > mode : x < mode;
      // past the mode the terms decrease (log-concave law): a term that
      // underflows to 0 means that all the rest are 0 too
      if (past && t == 0) break;
      if (past && prev > 0) {
        double q = t / prev;
        if (q < 1 && t * q / (1 - q) < 1e-18 * acc) break;
      }
      prev = t;
    }
    return acc;
  }
  // mass of the values outside [a, b]; kept = mass inside
  double outside(int a, int b, double kept) const {
    if (a == lo && b == hi) return 0.0;
    if (kept < 0.5) return std::max(0.0, 1.0 - kept);
    double out = 0;
    if (a > lo) out += tail(a - 1, lo, -1);
    if (b < hi) out += tail(b + 1, hi, +1);
    return out;
  }
};

// log h(y) from the table of log factorials, for the tails that are updated
// from one draw to the next (tail_update.hpp).
struct LdTable {
  const double* lf = nullptr;
  double operator()(int y, int c0, int c1, int m) const {
    auto lC = [this](int n, int k) { return lf[n] - lf[k] - lf[n - k]; };
    return lC(c0, y) + lC(c1, m - y) - lC(c0 + c1, m);
  }
};
using TableTails = detail_tails::TailTracker<detail_tails::HypergeometricLaw<LdTable>>;

// f convex on the integers [lo, hi], m an argmin. Returns the largest
// v <= m with f(v) >= thr (lo - 1 if none); f decreases on [lo, m].
// Search from the hint h, with steps 1, 2, 4, ... and then a bisection.
template <class F>
inline int down_end(const F& f, int lo, int m, double thr, int h) {
  if (f(m) >= thr) return m;
  h = std::min(m, std::max(lo, h));
  int in, out;  // f(in) >= thr (or in = lo - 1), f(out) < thr
  if (f(h) >= thr) {
    in = h; out = m;
    for (int st = 1; in + st < m; st *= 2) {
      if (f(in + st) >= thr) in += st;
      else { out = in + st; break; }
    }
  } else {
    out = h; in = lo - 1;
    for (int st = 1; out - st >= lo; st *= 2) {
      if (f(out - st) >= thr) { in = out - st; break; }
      out -= st;
    }
  }
  while (out - in > 1) {
    const int md = in + (out - in) / 2;
    if (f(md) >= thr) in = md; else out = md;
  }
  return in;
}
// smallest v >= m with f(v) >= thr (hi + 1 if none); f increases on [m, hi]
template <class F>
inline int up_end(const F& f, int m, int hi, double thr, int h) {
  auto g = [&](int v) { return f(-v); };
  return -down_end(g, -hi, -m, thr, -h);
}
// an argmin of f convex on [lo, hi], search from the hint h: the smallest v
// with v == hi or f(v + 1) >= f(v) (this test is monotone in v)
template <class F>
inline int argmin(const F& f, int lo, int hi, int h) {
  h = std::min(hi, std::max(lo, h));
  auto up = [&](int v) { return v >= hi || f(v + 1) >= f(v); };
  int l, r;  // up(l) false (or l = lo - 1), up(r) true
  if (up(h)) {
    r = h; l = lo - 1;
    for (int st = 1; r - st >= lo; st *= 2) {
      if (!up(r - st)) { l = r - st; break; }
      r -= st;
    }
  } else {
    l = h; r = hi;
    for (int st = 1; l + st < hi; st *= 2) {
      if (up(l + st)) { r = l + st; break; }
      l += st;
    }
  }
  while (r - l > 1) {
    const int md = l + (r - l) / 2;
    if (up(md)) r = md; else l = md;
  }
  return r;
}

// Time of the exact search when the call has a time limit (max_seconds > 0).
// When the log of a certified upper bound (log_bound, or the bounds of
// rxc_bounds.hpp) is already below log 1e-10, the decision does not depend on
// the exact value: the search stops after at most 1 s and the bound is
// returned.
inline double search_seconds(double max_seconds, double log_bound) {
  if (max_seconds > 0 && log_bound < std::log(1e-10)) return std::min(max_seconds, 1.0);
  return max_seconds;
}

// The closed form of the last two columns is used when c <= close2_max_c.
inline int close2_max_c = 3;
// Rows with equal totals (Net::split_run): 0 = the cheaper listing, 1 = always as
// a run, 2 = always one row at a time (1 and 2: for the tests).
inline int run_option = 0;

// Runs f(worker, i) for i in [0, n) on `threads` threads.
template <class F>
inline void pfor(int n, int threads, F f) {
  if (threads <= 1 || n < 64) {
    for (int i = 0; i < n; ++i) f(0, i);
    return;
  }
  std::atomic<int> next(0);
  std::atomic<bool> stop(false);
  std::vector<std::exception_ptr> err(threads);
  auto body = [&](int t) {
    try {
      for (;;) {
        if (stop) return;
        const int i = next.fetch_add(1);
        if (i >= n) return;
        f(t, i);
      }
    } catch (...) {
      err[t] = std::current_exception();
      stop = true;
    }
  };
  std::vector<std::thread> th;
  for (int t = 1; t < threads; ++t) th.emplace_back(body, t);
  body(0);
  for (auto& x : th) x.join();
  for (auto& e : err)
    if (e) std::rethrow_exception(e);
}

struct Net {
  bool chisq = false;
  int r = 0, c = 0, N = 0, threads = 1;
  bool close2 = false;  // the last two columns: closed form (last2), no lists
  int kend = 0;         // the discovery expands the stages k < kend
  std::vector<int> R, C, grp, gstart;  // rows sorted by group; gstart: first row of each group, then r
  std::vector<double> lf;              // lf[k] = log k!
  std::vector<std::vector<std::vector<double>>> g;  // g[i][k][x]: T of cell (i, k) with value x
  double lim = 0, eps = 0, margin = 0;
  std::vector<Stage> S;
  double maxsec = 0;
  std::chrono::steady_clock::time_point t0;
  long long work = 0;
  size_t ntrans = 0;

  void tick() const {
    if (maxsec > 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > maxsec)
      throw std::runtime_error("time limit");
  }

  // canonical node: decreasing order inside each group
  void canon(int* y) const {
    for (size_t q = 0; q + 1 < gstart.size(); ++q) {
      const int a = gstart[q], b = gstart[q + 1];
      for (int i = a + 1; i < b; ++i) {
        int v = y[i], j = i;
        while (j > a && y[j - 1] < v) { y[j] = y[j - 1]; --j; }
        y[j] = v;
      }
    }
  }

  // argmin over integer x in [0, cap] of g[i][j][x] - th x (g convex in x)
  int xstar(int i, int j, double th, int cap) const {
    if (!chisq) {
      if (th <= 0) return 0;
      const double e = std::exp(th);
      return e >= cap ? cap : (int)e;
    }
    const double e = double(R[i]) * C[j] / N;
    const int x = (int)std::floor(e * (1 + th / 2));
    if (x < 0) return 0;
    if (x >= cap) return cap;
    return (g[i][j][x] - th * x <= g[i][j][x + 1] - th * (x + 1)) ? x : x + 1;
  }

  // Lower bound of the rest of T (columns k..c-1) given rho: Lagrangian dual
  //   sum_i lam_i rho_i + sum_j mu_j C_j + sum_ij min_x (g_ij(x) - (lam_i + mu_j) x).
  // th, m0: the terms of the cells of column k.
  std::vector<double> lam, mu, el_, em_;
  double bound(const int* rho, int k, double* th, double* m0) {
    double S0 = 0;
    for (int i = 0; i < r; ++i) S0 += rho[i];
    lam.assign(r, 0.0); mu.assign(c, 0.0);
    if (chisq) {  // continuous optimum (e_ij has the product form R_i C_j / N)
      for (int i = 0; i < r; ++i) lam[i] = 2 * (rho[i] * double(N) / (double(R[i]) * S0) - 1);
    } else {  // start: log of the expected cell; one round of coordinate ascent
      // The argmin of log x! - (lam_i + mu_j) x is min(cap, floor(el_i em_j))
      // with el = e^lam, em = e^mu: the bisections work on el and em (no exp).
      el_.resize(r); em_.resize(c);
      // bisection steps: fewer for small tables (there the set-up time counts
      // more than the quality of the bound)
      const int nbis = N <= 300 ? 7 : 14;
      const double sq = std::sqrt(S0), E2 = 7.38905609893065;  // e^2
      for (int i = 0; i < r; ++i) el_[i] = (rho[i] + 0.5) / sq;
      for (int j = k; j < c; ++j) em_[j] = (C[j] + 0.5) / sq;
      auto xs = [](double v, int cap) { return v >= cap ? cap : (int)v; };
      for (int i = 0; i < r; ++i) {
        if (!rho[i]) continue;
        auto cnt = [&](double l) {
          int s = 0;
          for (int j = k; j < c; ++j) s += xs(l * em_[j], std::min(rho[i], C[j]));
          return s;
        };
        double a = el_[i] / 2.718281828459045, b = el_[i] * 2.718281828459045;
        while (cnt(a) > rho[i]) a /= E2;
        while (cnt(b) < rho[i]) b *= E2;
        for (int q = 0; q < nbis; ++q) { const double md = std::sqrt(a * b); if (cnt(md) < rho[i]) a = md; else b = md; }
        el_[i] = b;
      }
      for (int j = k; j < c; ++j) {
        auto cnt = [&](double l) {
          int s = 0;
          for (int i = 0; i < r; ++i) s += xs(el_[i] * l, std::min(rho[i], C[j]));
          return s;
        };
        double a = em_[j] / 2.718281828459045, b = em_[j] * 2.718281828459045;
        while (cnt(a) > C[j]) a /= E2;
        while (cnt(b) < C[j]) b *= E2;
        for (int q = 0; q < nbis; ++q) { const double md = std::sqrt(a * b); if (cnt(md) < C[j]) a = md; else b = md; }
        em_[j] = b;
      }
      for (int i = 0; i < r; ++i) lam[i] = std::log(el_[i]);
      for (int j = k; j < c; ++j) mu[j] = std::log(em_[j]);
      double v = 0;
      for (int i = 0; i < r; ++i) v += lam[i] * rho[i];
      for (int j = k; j < c; ++j) v += mu[j] * C[j];
      for (int i = 0; i < r; ++i)
        for (int j = k; j < c; ++j) {
          const double t = lam[i] + mu[j];
          const int x = xs(el_[i] * em_[j], std::min(rho[i], C[j]));
          const double mm = g[i][j][x] - t * x;
          v += mm;
          if (j == k) { th[i] = t; m0[i] = mm; }
        }
      return v;
    }
    double v = 0;
    for (int i = 0; i < r; ++i) v += lam[i] * rho[i];
    for (int j = k; j < c; ++j) v += mu[j] * C[j];
    for (int i = 0; i < r; ++i)
      for (int j = k; j < c; ++j) {
        const double t = lam[i] + mu[j];
        const int x = xstar(i, j, t, std::min(rho[i], C[j]));
        const double mm = g[i][j][x] - t * x;
        v += mm;
        if (j == k) { th[i] = t; m0[i] = mm; }
      }
    return v;
  }

  // Upper bound of the rest of T. Returns min(LP bound, simple bound) and
  // sets ubl_v = LP bound; tu, cm: the terms of the cells of column k.
  std::vector<std::pair<double, int>> bp_;
  std::vector<double> ul_, um_;
  double ubl_v = 0;
  double upper(const int* rho, int k, double* tu, double* cm) {
    ul_.assign(r, 0.0); um_.assign(c, 0.0);
    auto cap = [&](int i, int j) { return std::min(rho[i], C[j]); };
    auto sl = [&](int i, int j) { const int cp = cap(i, j); return cp ? (g[i][j][cp] - g[i][j][0]) / cp : 0.0; };
    // the minimizer over l of l * tot + sum max(0, (s - l) cap): walk the sorted breakpoints
    auto best = [&](double tot) {
      std::sort(bp_.begin(), bp_.end());
      double slope = tot;
      for (auto& q : bp_) slope -= q.second;
      double l = 0;
      for (size_t q = 0; q < bp_.size() && slope < 0; ++q) { slope += bp_[q].second; l = bp_[q].first; }
      return l;
    };
    for (int it = 0; it < 2; ++it) {
      for (int i = 0; i < r; ++i) {
        bp_.clear();
        for (int j = k; j < c; ++j)
          if (cap(i, j)) bp_.push_back({sl(i, j) - um_[j], cap(i, j)});
        ul_[i] = best(rho[i]);
      }
      for (int j = k; j < c; ++j) {
        bp_.clear();
        for (int i = 0; i < r; ++i)
          if (cap(i, j)) bp_.push_back({sl(i, j) - ul_[i], cap(i, j)});
        um_[j] = best(C[j]);
      }
    }
    double v = 0;
    for (int i = 0; i < r; ++i) v += ul_[i] * rho[i];
    for (int j = k; j < c; ++j) v += um_[j] * C[j];
    for (int i = 0; i < r; ++i)
      for (int j = k; j < c; ++j) {
        const double t = ul_[i] + um_[j];
        v += g[i][j][0] + std::max(0.0, (sl(i, j) - t) * cap(i, j));
        if (j == k) { tu[i] = t; cm[i] = std::max(g[i][j][0], g[i][j][cap(i, j)] - t * cap(i, j)); }
      }
    v += 1e-9 * (std::fabs(v) + 1);  // rounding of the sums
    ubl_v = v;
    if (!chisq) {  // log a! + log b! <= log (a + b)!
      double a = 0, b = 0;
      for (int i = 0; i < r; ++i) a += lf[rho[i]];
      for (int j = k; j < c; ++j) b += lf[C[j]];
      v = std::min(v, std::min(a, b));
    }
    return v;
  }

  // index of node y at stage k (made, with its bounds, if new)
  int node(int k, const int* y) {
    Stage& s = S[k];
    auto pr = s.add(y);
    if (pr.second) {
      if (k == c) {
        s.lb.push_back(0); s.ub.push_back(0); s.ubl.push_back(0);
      } else {
        const size_t o = (size_t)pr.first * r;
        s.th.resize(o + r); s.m0.resize(o + r); s.tu.resize(o + r); s.cm.resize(o + r);
        s.lb.push_back(bound(y, k, s.th.data() + o, s.m0.data() + o));
        s.ub.push_back(upper(y, k, s.tu.data() + o, s.cm.data() + o));
        s.ubl.push_back(ubl_v);
      }
    }
    return pr.first;
  }

  // ---- listing of the columns of one node
  // Penalties of a filled cell (i, k) with value x (both >= 0):
  //   pen(x) = g(x) - th_i x - m0_i  (in-tail test: acc + pen >= slack)
  //   qd(x)  = cm_i - (g(x) - tu_i x) (out-of-tail test: aq + qd > bo)
  std::vector<int> xv, yv, runl_;
  std::vector<Trans> tmp;
  Neu bulkacc;
  // bound mode (bound_pass): outacc = mass of the columns with no completion
  // in the tail; branches with log mass (given the node) below cut_ are not
  // listed (their mass is neither in nor out).
  bool bmode_ = false;
  Neu outacc;
  double cut_ = -1e300;
  const int* rho_ = nullptr;
  const double *th_ = nullptr, *m0_ = nullptr, *tu_ = nullptr, *cm_ = nullptr;
  double slack_ = 0, bo_ = 0;
  int k_ = 0;

  long long nleaf_ = 0;
  void leaf(double lh, double gg) {
    if ((++nleaf_ & 4095) == 0) {
      tick();
      if (tmp.size() + ntrans > 100000000) throw std::runtime_error("memory limit");
    }
    for (int t = 0; t < r; ++t) yv[t] = rho_[t] - xv[t];
    canon(yv.data());
    tmp.push_back({node(k_ + 1, yv.data()), gg, lh});
  }
  // rows i.. of the column; pop = sum of rho over rows i.., rem = rest of C_k,
  // lh = log mass, acc / aq = penalties, gg = T of the filled cells
  void rec(int i, int pop, int rem, double lh, double acc, double gg, double aq) {
    if (runl_[i] > 1) { run(i, runl_[i], pop, rem, lh, acc, gg, aq); return; }
    const double* gi = g[i][k_].data();
    auto pen = [&](int x) { return gi[x] - th_[i] * x - m0_[i]; };
    auto qd = [&](int x) { return cm_[i] - (gi[x] - tu_[i] * x); };
    if (i == r - 1) {  // last row: forced
      if (acc + pen(rem) >= slack_) { bulkacc.add(std::exp(lh)); return; }
      if (aq + qd(rem) > bo_) { if (bmode_) outacc.add(std::exp(lh)); return; }
      xv[i] = rem;
      leaf(lh, gg + gi[rem]);
      return;
    }
    const Draw d(lf.data(), pop, rho_[i], rem);
    const int x0 = std::min(d.hi, std::max(d.lo, xstar(i, k_, th_[i], std::min(rho_[i], C[k_]))));
    if (!(acc + pen(x0) < slack_)) { bulkacc.add(std::exp(lh)); return; }
    int a = x0, b = x0;  // pen is convex: the listed values are an interval
    while (a - 1 >= d.lo && acc + pen(a - 1) < slack_) --a;
    while (b + 1 <= d.hi && acc + pen(b + 1) < slack_) ++b;
    double kept = 0;
    int xa = a, xb = b;
    if (bmode_) {  // only the values with lh + log P(x) >= cut_ (an interval: log-concave law)
      const int m = std::min(b, std::max(a, d.mode));
      if (lh + d.lh(m) < cut_) { xa = 1; xb = 0; }
      else {
        xa = xb = m;
        while (xa - 1 >= a && lh + d.lh(xa - 1) >= cut_) --xa;
        while (xb + 1 <= b && lh + d.lh(xb + 1) >= cut_) ++xb;
      }
      kept = 1.0;  // outside() then sums the two tails directly
    }
    for (int x = xa; x <= xb; ++x) {
      if ((++nleaf_ & 4095) == 0) tick();
      const double l = d.lh(x);
      if (!bmode_) kept += std::exp(l);
      const double q = aq + qd(x);
      if (q > bo_) { if (bmode_) outacc.add(std::exp(lh + l)); continue; }
      xv[i] = x;
      rec(i + 1, pop - rho_[i], rem - x, lh + l, acc + pen(x), gg + gi[x], q);
    }
    const double out = d.outside(a, b, kept);
    if (out > 0) bulkacc.add(std::exp(lh) * out);
  }

  // Rows i..i+L-1 have the same remaining total, group and bound terms: they
  // are exchangeable. Their sum t is one hypergeometric draw; given t, the
  // values are listed as non-increasing sequences with their number of
  // orderings. State of the run being listed:
  int ri_ = 0, rL_ = 0, rpop_ = 0, rrem_ = 0, rt_ = 0;
  double rlh_ = 0, racc_ = 0, rgg_ = 0, rlt_ = 0, raq_ = 0;
  bool rlast_ = false;
  void parts(int l, int s, int maxv, double lp, double P, double G, double Q) {
    const int rho = rho_[ri_];
    const double* gi = g[ri_][k_].data();
    if (l == rL_) {
      double lm = lf[rL_];  // log of the number of orderings
      for (int p = ri_; p < ri_ + rL_;) {
        int q = p + 1;
        while (q < ri_ + rL_ && xv[q] == xv[p]) ++q;
        lm -= lf[q - p];
        p = q;
      }
      const double lt = rlh_ + rlt_ + lp + lm;
      if (racc_ + P >= slack_) { bulkacc.add(std::exp(lt)); return; }
      if (raq_ + Q > bo_) { if (bmode_) outacc.add(std::exp(lt)); return; }
      if (rlast_) leaf(lt, rgg_ + G);
      else rec(ri_ + rL_, rpop_ - rL_ * rho, rrem_ - rt_, lt, racc_ + P, rgg_ + G, raq_ + Q);
      return;
    }
    const int left = rL_ - l;
    const int lo = (s + left - 1) / left, hi = std::min(maxv, s);
    for (int x = hi; x >= lo; --x) {
      xv[ri_ + l] = x;
      parts(l + 1, s - x, x, lp + lf[rho] - lf[x] - lf[rho - x], P + gi[x] - th_[ri_] * x - m0_[ri_],
            G + gi[x], Q + cm_[ri_] - (gi[x] - tu_[ri_] * x));
    }
  }
  void run(int i, int L, int pop, int rem, double lh, double acc, double gg, double aq) {
    const int rho = rho_[i];
    const int cp = std::min(rho, C[k_]);
    const double* gi = g[i][k_].data();
    auto pen = [&](int x) { return gi[x] - th_[i] * x - m0_[i]; };
    auto qd = [&](int x) { return cm_[i] - (gi[x] - tu_[i] * x); };
    // min over the run values with sum t of the sum of pen (convex): even spread
    auto D = [&](int t) { const int q = t / L, rr = t % L; return (L - rr) * pen(q) + (rr ? rr * pen(q + 1) : 0.0); };
    // min of the sum of qd (concave): a vertex (values cp, .., cp, t mod cp, 0, .., 0)
    auto Qmin = [&](int t) {
      if (cp == 0) return L * qd(0);
      const int j = std::min(L, t / cp), rr = t - j * cp;
      return j * qd(cp) + (j < L ? qd(rr) + (L - j - 1) * qd(0) : 0.0);
    };
    const bool last = i + L == r;
    const Draw d(lf.data(), pop, L * rho, rem);
    const int lo = last ? rem : d.lo, hi = last ? rem : d.hi;
    int t0 = std::min(hi, std::max(lo, L * xstar(i, k_, th_[i], cp)));
    while (t0 > lo && D(t0 - 1) < D(t0)) --t0;
    while (t0 < hi && D(t0 + 1) < D(t0)) ++t0;
    if (!(acc + D(t0) < slack_)) { bulkacc.add(std::exp(lh)); return; }
    int a = t0, b = t0;
    while (a - 1 >= lo && acc + D(a - 1) < slack_) --a;
    while (b + 1 <= hi && acc + D(b + 1) < slack_) ++b;
    double kept = 0;
    int ta = a, tb = b;
    if (bmode_ && !last) {  // as in rec: only t with lh + log P(t) >= cut_
      const int m = std::min(b, std::max(a, d.mode));
      if (lh + d.lh(m) < cut_) { ta = 1; tb = 0; }
      else {
        ta = tb = m;
        while (ta - 1 >= a && lh + d.lh(ta - 1) >= cut_) --ta;
        while (tb + 1 <= b && lh + d.lh(tb + 1) >= cut_) ++tb;
      }
      kept = 1.0;
    }
    for (int t = ta; t <= tb; ++t) {
      const double lt = last ? 0.0 : d.lh(t);
      if (!bmode_) kept += std::exp(lt);
      if (aq + Qmin(t) > bo_) { if (bmode_) outacc.add(std::exp(lh + lt)); continue; }
      // parts() can call rec() and run() again: keep the state of this run
      const int s_ri = ri_, s_rL = rL_, s_pop = rpop_, s_rem = rrem_, s_t = rt_;
      const double s_lh = rlh_, s_acc = racc_, s_gg = rgg_, s_lt = rlt_, s_aq = raq_;
      const bool s_last = rlast_;
      ri_ = i; rL_ = L; rpop_ = pop; rrem_ = rem; rt_ = t;
      rlh_ = lh; racc_ = acc; rgg_ = gg; raq_ = aq; rlast_ = last;
      rlt_ = lt - (lf[L * rho] - lf[t] - lf[L * rho - t]);  // P(values | t) = prod C(rho, x) / C(L rho, t)
      parts(0, t, std::min(rho, t), 0.0, 0.0, 0.0, 0.0);
      ri_ = s_ri; rL_ = s_rL; rpop_ = s_pop; rrem_ = s_rem; rt_ = s_t;
      rlh_ = s_lh; racc_ = s_acc; rgg_ = s_gg; rlt_ = s_lt; raq_ = s_aq; rlast_ = s_last;
    }
    if (!last) {
      const double out = d.outside(a, b, kept);
      if (out > 0) bulkacc.add(std::exp(lh) * out);
    }
  }

  // A run of L >= 3 rows is listed without pruning: about C^(L-1) / (L! (L-1)!)
  // sequences for a column total C. One row at a time, only the values with a
  // penalty below the slack are listed: at most w^(L-1) columns, with w the
  // number of these values. True when the second way is clearly cheaper (large
  // tables: w is of order sqrt(C)).
  bool split_run(int i, int L) const {
    if (L < 3 || bmode_ || run_option == 1) return false;
    if (run_option == 2) return true;
    const double C_k = C[k_];
    double seq = 1.0;
    for (int l = 2; l <= L; ++l) seq *= C_k / (double(l) * (l - 1));
    if (seq < 1e5) return false;
    const int cp = std::min(rho_[i], C[k_]);
    const double* gi = g[i][k_].data();
    auto in = [&](int x) { return gi[x] - th_[i] * x - m0_[i] < slack_; };
    const int x0 = xstar(i, k_, th_[i], cp);
    if (!in(x0)) return false;
    int lo = 0, hi = cp;  // ends of the interval of values (the penalty is convex)
    for (int b = x0; lo < b;) { const int m = lo + (b - lo) / 2; if (in(m)) b = m; else lo = m + 1; }
    for (int a = x0; a < hi;) { const int m = a + (hi - a + 1) / 2; if (in(m)) a = m; else hi = m - 1; }
    return 4.0 * std::pow(double(hi - lo + 1), L - 1) < seq;
  }

  // Lists the columns of node u at stage k for the pasts in [pmin, pmax].
  // Returns the mass of the columns with all completions in the tail; the
  // other columns go to tmp (merged by child and T; h = probability).
  std::vector<int> x_rho;
  std::vector<double> x_th, x_m0, x_tu, x_cm;
  double expand(int k, int u, double pmin, double pmax) {
    const Stage& s = S[k];
    const size_t o = (size_t)u * r;
    k_ = k;
    // local copies of the node data (the listing reads them many times)
    std::vector<int>& rho = x_rho;
    std::vector<double>&th = x_th, &m0 = x_m0, &tu = x_tu, &cm = x_cm;
    rho.assign(s.s(u), s.s(u) + r);
    th.assign(s.th.begin() + o, s.th.begin() + o + r); m0.assign(s.m0.begin() + o, s.m0.begin() + o + r);
    tu.assign(s.tu.begin() + o, s.tu.begin() + o + r); cm.assign(s.cm.begin() + o, s.cm.begin() + o + r);
    rho_ = rho.data(); th_ = th.data(); m0_ = m0.data(); tu_ = tu.data(); cm_ = cm.data();
    slack_ = lim + margin - pmin - s.lb[u];
    bo_ = pmax + s.ubl[u] - lim + margin;
    runl_.assign(r + 1, 1);
    for (int i = 0; i < r;) {
      int j = i + 1;
      while (j < r && grp[j] == grp[i] && rho[j] == rho[i] && th[j] == th[i] && m0[j] == m0[i] && tu[j] == tu[i] &&
             cm[j] == cm[i])
        ++j;
      if (!split_run(i, j - i)) runl_[i] = j - i;
      i = j;
    }
    tmp.clear();
    bulkacc = Neu();
    outacc = Neu();
    if (slack_ <= 0) return 1.0;
    if (bo_ < 0) { outacc.add(1.0); return 0.0; }
    int pop = 0;
    for (int i = 0; i < r; ++i) pop += rho[i];
    rec(0, pop, C[k], 0.0, 0.0, 0.0, 0.0);
    // two columns go to the same child only when exchangeable rows are
    // permuted (canon); without such rows, there is nothing to merge
    if (gstart.size() == (size_t)r + 1) {
      for (auto& t : tmp) t.h = std::exp(t.h);
      return bulkacc.val();
    }
    std::sort(tmp.begin(), tmp.end(), [](const Trans& a, const Trans& b) {
      return a.child != b.child ? a.child < b.child : a.g < b.g;
    });
    size_t n = 0;
    for (size_t t = 0; t < tmp.size(); ++t) {
      const double h = std::exp(tmp[t].h);
      if (n > 0 && tmp[t].child == tmp[n - 1].child && tmp[t].g - tmp[n - 1].g <= eps) tmp[n - 1].h += h;
      else { tmp[n] = tmp[t]; tmp[n].h = h; ++n; }
    }
    tmp.resize(n);
    return bulkacc.val();
  }

  // Discovery from the root: nodes, ranges [pmin, pmax] of the pasts not
  // resolved, transitions (only those with a past not resolved), and
  // bulk(u) = mass of the columns of u that are in the tail for every past.
  void discover() {
    S.assign(c + 1, Stage());
    for (auto& s : S) s.r = r;
    xv.assign(r, 0); yv.assign(r, 0);
    node(0, R.data());
    S[0].pmin.assign(1, 0.0); S[0].pmax.assign(1, 0.0);
    for (int k = 0; k < kend; ++k) {
      Stage& cur = S[k];
      Stage& nx = S[k + 1];
      cur.tb.assign(1, 0); cur.bulk.assign(cur.size(), 0.0);
      for (int u = 0; u < cur.size(); ++u) {
        if (!(cur.pmin[u] <= cur.pmax[u])) { cur.tb.push_back(cur.tr.size()); continue; }
        if ((u & 255) == 0) tick();
        Neu bk;
        bk.add(expand(k, u, cur.pmin[u], cur.pmax[u]));
        nx.pmin.resize(nx.size(), 1e300); nx.pmax.resize(nx.size(), -1e300);
        for (const Trans& e : tmp) {
          const double inT = lim + margin - nx.lb[e.child], outT = lim - margin - nx.ub[e.child];
          if (cur.pmin[u] + e.g >= inT) { bk.add(e.h); continue; }  // in the tail for every past
          if (cur.pmax[u] + e.g < outT) continue;                    // out of the tail for every past
          nx.pmin[e.child] = std::min(nx.pmin[e.child], std::max(cur.pmin[u] + e.g, outT));
          nx.pmax[e.child] = std::max(nx.pmax[e.child], std::min(cur.pmax[u] + e.g, inT));
          cur.tr.push_back(e);
        }
        work += tmp.size();
        cur.bulk[u] = bk.val();
        cur.tb.push_back(cur.tr.size());
        if (cur.tr.size() + ntrans > 100000000) throw std::runtime_error("memory limit");
      }
      ntrans += cur.tr.size();
#ifdef RXC_TRACE
      std::fprintf(stderr, "discover stage %d: nodes %d, next nodes %d, transitions %zu, t=%.3f\n", k, cur.size(), nx.size(),
                   cur.tr.size(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
#endif
      nx.pmin.resize(nx.size(), 1e300); nx.pmax.resize(nx.size(), -1e300);
    }
  }

  // ---- bound search (after a stopped exact search)
  // A forward pass, stage by stage (the nodes with the largest mass first),
  // with lists of entries per node. An entry is an interval [lo, hi] of past
  // values with its total mass m. Each mass goes to one of three places:
  // "in" (all its completions are in the tail), "out" (no completion is in
  // the tail), or the list of a child node. In a node, a branch of the column
  // listing with probability (given the node) below tau is not listed
  // (cut_ = log tau). The entries of a node are merged by cells of width w of
  // lo (at most about bmaxn entries per node when tau > 0: w grows for a wide
  // range).
  //
  // No mass is lost or counted two times. The columns of node u (given u)
  // have probabilities that sum to 1, and expand() puts each column in one
  // part: bulk (in, for all pasts of u: the in-test uses the smallest lo),
  // outacc (out, for all pasts: the out-test uses the largest hi), tmp
  // (listed), or not listed (cut). For each entry [lo, hi] with mass m and
  // each listed column (g, h), the mass m h goes to in (lo + g + lb(child) >=
  // lim + margin), to out (hi + g + ub(child) < lim - margin), or to the
  // list of the child. At the last stage the table is complete: lo + g >= lim
  // gives in, hi + g < lim gives out, else the mass stays in no part. At
  // stage c - 2 (r <= last2_rows), the rest is in closed form: q(P) = tail
  // mass of the rest for the past P (last2) increases with P, so m q(lo) goes
  // to in and m (1 - q(hi)) to out. A node is listed once per pass, and its
  // list is empty after that. So at all times
  //   in + out + (mass in the lists) + (mass in no part) = 1,
  // and in <= p <= 1 - out. A stop (time, memory, work cap) at any point of a
  // pass keeps this property, because a node adds its masses to in, out and
  // the lists only after its listing is complete. The bounds are valid at all
  // times. The passes use tau = 1e-4, 1e-7, ..., then a pass with tau = 0
  // and w = eps; the best bounds of all passes are kept (each pass gives
  // valid bounds). The rounding of the masses is in the margin rel.
  Neu bin_, bout_;
  long long bwork_ = 0, bcap_ = 0;  // work of the bound search; cap (0: none)
  // An entry of the bound search: past values in [lo, hi], total mass m.
  struct BEnt { double lo, hi, m; };
  static constexpr double bmaxn = 128;  // about the largest number of entries of a node
  int last2_rows = 3;                   // last2 in the bound search when r <= last2_rows
  // sorts by lo and merges the entries whose lo is in the same cell of width w
  // wide = true: at most about bmaxn cells (wider cells for a wide range)
  static void bmerge(std::vector<BEnt>& v, double w, bool wide) {
    std::sort(v.begin(), v.end(), [](const BEnt& a, const BEnt& b) { return a.lo < b.lo; });
    if (wide && v.size() > bmaxn) {  // at most about bmaxn bins: wider bins for a wide range
      double top = v[0].hi;
      for (auto& e : v) top = std::max(top, e.hi);
      w = std::max(w, (top - v[0].lo) / bmaxn);
    }
    if (v.empty()) return;
    // cells [base + j w, base + (j + 1) w) of lo; hi - lo of a merged entry is
    // below w + (the largest width before), so the widths grow at most by w
    // per stage
    const double base = v[0].lo;
    size_t o = 0;
    double cell = std::floor((v[0].lo - base) / w);
    for (size_t k = 1; k < v.size(); ++k) {
      const double ck = w > 0 ? std::floor((v[k].lo - base) / w) : (v[k].lo == v[o].lo ? cell : cell + 1);
      if (ck == cell) { v[o].hi = std::max(v[o].hi, v[k].hi); v[o].m += v[k].m; }
      else { v[++o] = v[k]; cell = ck; }
    }
    v.resize(o + 1);
  }
  void bound_pass(double tau, double w) {
    bin_ = Neu(); bout_ = Neu();
    std::vector<std::vector<BEnt>> cur(1, std::vector<BEnt>{{0.0, 0.0, 1.0}}), nxt;
    std::vector<double> sf;
    q_ha.assign(1, -1); q_hb.assign(1, -1); q_hm.assign(1, -1);
    for (int k = 0; k < c; ++k) {
      Stage& nx = S[k + 1];
      nxt.assign(nx.size(), {});
      std::vector<size_t> mlim(nx.size(), 1024);  // merge a list when it is longer
      // the nodes with a large mass first
      std::vector<std::pair<double, int>> order;
      for (int u = 0; u < (int)cur.size(); ++u) {
        if (cur[u].empty()) continue;
        bmerge(cur[u], w, tau > 0);
        double M = 0;
        for (auto& e : cur[u]) M += e.m;
        order.push_back({-M, u});
      }
      std::sort(order.begin(), order.end());
#ifdef RXC_TRACE
      { size_t ne = 0; for (auto& v : cur) ne += v.size();
        std::fprintf(stderr, "  pass tau %g stage %d: nodes %zu entries %zu in %.3g out %.3g t=%.2f\n", tau, k, order.size(), ne,
                     bin_.val(), bout_.val(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); }
#endif
      size_t nent = 0;
      for (auto& ou : order) {
        const int u = ou.second;
        std::vector<BEnt>& E = cur[u];
        const double M = -ou.first;
        double wmax = 0, pmax = -1e300;
        for (const auto& e : E) { wmax = std::max(wmax, e.hi - e.lo); pmax = std::max(pmax, e.hi); }
        if (k == c - 2 && r <= last2_rows) {  // the last two columns in closed form (last2)
          // the tail mass of the rest increases with the past: in with lo, out with hi
          for (const auto& e : E) {
            const double qlo = std::min(1.0, std::max(0.0, last2(u, e.lo)));
            const double qhi = e.hi == e.lo ? qlo : std::min(1.0, std::max(0.0, last2(u, e.hi)));
            bin_.add(e.m * qlo);
            bout_.add(e.m * (1 - qhi));
          }
          bwork_ += (long long)E.size();
          std::vector<BEnt>().swap(E);
          if (bcap_ > 0 && bwork_ > bcap_) throw std::runtime_error("work cap");
          tick();
          continue;
        }
        cut_ = tau > 0 ? std::log(tau) : -1e300;
        const double bulk = expand(k, u, E.front().lo, pmax);
        bin_.add(M * bulk);
        bout_.add(M * outacc.val());
        if ((int)nxt.size() < nx.size()) { nxt.resize(nx.size()); mlim.resize(nx.size(), 1024); }
        sf.assign(E.size() + 1, 0.0);  // suffix sums of the masses (E sorted by lo)
        for (size_t q = E.size(); q-- > 0;) sf[q] = sf[q + 1] + E[q].m;
        auto first_lo = [&](double x) {  // first entry with lo >= x
          return (size_t)(std::lower_bound(E.begin(), E.end(), x, [](const BEnt& a, double v) { return a.lo < v; }) -
                          E.begin());
        };
        for (const Trans& t : tmp) {
          // in: lo + g >= X_in; out: hi + g < X_out (sure when lo + g < X_out - wmax)
          const bool last = k + 1 == c;  // complete table: T >= lim decides
          const double Xin = last ? lim - t.g : lim + margin - t.g - nx.lb[t.child];
          const double Xout = last ? lim - t.g : lim - margin - t.g - nx.ub[t.child];
          const size_t qi = first_lo(Xin);
          const size_t qo = std::min(qi, first_lo(Xout - wmax));
          bin_.add(t.h * sf[qi]);
          bout_.add(t.h * (sf[0] - sf[qo]));
          for (size_t q = qo; q < qi; ++q) {
            const BEnt& e = E[q];
            if (e.hi < Xout) { bout_.add(t.h * e.m); continue; }
            if (last) continue;  // lo < lim <= hi: neither (only when w > 0)
            auto& L = nxt[t.child];
            L.push_back({e.lo + t.g, e.hi + t.g, e.m * t.h});
            ++nent;
            if (L.size() > mlim[t.child]) {
              nent -= L.size();
              bmerge(L, w, tau > 0);
              nent += L.size();
              mlim[t.child] = 2 * L.size() + 1024;
            }
          }
        }
        bwork_ += (long long)tmp.size() + (long long)E.size();
        std::vector<BEnt>().swap(E);
        if (nent > 50000000 || nx.size() > 20000000) throw std::runtime_error("memory limit");
        if (bcap_ > 0 && bwork_ > bcap_) throw std::runtime_error("work cap");
        tick();
      }
      cur.swap(nxt);
    }
  }
  // Runs the passes until a limit; returns [p_lower, p_upper].
  std::pair<double, double> bound_search() {
    S.assign(c + 1, Stage());
    for (auto& st : S) st.r = r;
    xv.assign(r, 0); yv.assign(r, 0);
    ntrans = 0;
    node(0, R.data());
    bmode_ = true;
    double lo = 0, hi = 1;
    // rounding: masses are products of exp(log binomial) terms
    const double rel = 1e-15 * (N * std::log(N + 1.0) + 100);
    auto keep = [&]() {
#ifdef RXC_TRACE
      std::fprintf(stderr, "bound pass: in %.3g out %.6g work %lld t=%.2f\n", bin_.val(), bout_.val(), bwork_,
                   std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
#endif
      lo = std::max(lo, bin_.val() * (1 - rel));
      hi = std::min(hi, 1 - bout_.val() * (1 - rel) + rel);
    };
    const double scale = std::max(1.0, std::fabs(lim));
    for (double tau = 1e-4;; tau *= 1e-3) {
      if (tau < 1e-30) tau = 0;
      try {
        bound_pass(tau, tau > 0 ? 1e-2 * scale : eps);
      } catch (const std::runtime_error& e) {
        const std::string w = e.what();
        if (w != "time limit" && w != "memory limit" && w != "work cap") throw;
#ifdef RXC_TRACE
        std::fprintf(stderr, "bound pass stopped: %s\n", w.c_str());
#endif
        keep();
        break;
      }
      keep();
      if (tau == 0 || hi - lo <= 1e-12 * lo) break;
    }
    bmode_ = false;
    return {std::max(0.0, lo), std::min(1.0, std::max(lo, hi))};
  }

  // ---- lists
  struct Worker {
    Acc acc;
    Neu tail;
    long long work = 0, ticks = 0;
  };
  std::vector<Worker> W;
  void tick_work(Worker& w, long long n) {
    w.work += n;
    w.ticks += n;
    if (w.ticks > (1 << 18)) { w.ticks = 0; tick(); }
  }

  // number of forward entries made by the step a -> a + 1
  double cost_forward(int a, const std::vector<std::vector<Ent>>& L) const {
    double cost = 0;
    const Stage& s = S[a];
    const Stage& s1 = S[a + 1];
    for (int u = 0; u < (int)L.size(); ++u) {
      const auto& A = L[u];
      if (A.empty()) continue;
      for (size_t q = s.tb[u]; q < s.tb[u + 1]; ++q) {
        const Trans& e = s.tr[q];
        cost += std::lower_bound(A.begin(), A.end(), Ent{lim + margin - e.g - s1.lb[e.child], -1e300}) -
                std::lower_bound(A.begin(), A.end(), Ent{lim - margin - e.g - s1.ub[e.child], -1e300});
      }
    }
    return cost;
  }
  // number of backward entries made by the step b -> b - 1
  double cost_backward(int b, const std::vector<std::vector<Ent>>& F) const {
    double cost = 0;
    const Stage& t = S[b - 1];
    for (int u = 0; u < t.size(); ++u) {
      if (!(t.pmin[u] <= t.pmax[u])) continue;
      const double inT = lim + margin - t.pmin[u], outT = lim - margin - t.pmax[u];
      for (size_t q = t.tb[u]; q < t.tb[u + 1]; ++q) {
        const Trans& e = t.tr[q];
        const auto& B = F[e.child];
        cost += std::lower_bound(B.begin(), B.end(), Ent{inT - e.g, -1e300}) -
                std::lower_bound(B.begin(), B.end(), Ent{outT - e.g, -1e300});
      }
    }
    return cost;
  }

  // ---- the last two columns (stage c - 2) in closed form.
  // Node u at stage c - 2 with remaining row totals rho; column c - 2 has the
  // values x_i (sum C[c-2]) and the last column rho_i - x_i, so the rest of T
  // is sum_i phi_i(x_i), phi_i convex. Rows 0..r-3 are listed (one
  // hypergeometric draw per row); for rows r-2 and r-1, x_{r-2} = y and
  // x_{r-1} = rem - y: psi(y) = phi_{r-2}(y) + phi_{r-1}(rem - y) is convex, so
  // the tail is y <= a or y >= b, two sums of the hypergeometric law of y.
  // A listing of a row goes out from the mode and stops when the rest of
  // the mass is below 1e-18 of the sum found, or below 1e-300 of the mass
  // listed (geometric bound): at most O(sqrt N) values per row. From one value
  // to the next, rem changes by 1 and a, b by a few units, so the two tails
  // are changed from the last ones (tail_update.hpp): O(1) terms per value.
  const int* q_rho = nullptr;
  std::vector<int> q_ha, q_hb, q_hm;  // hints of the searches
  TableTails q_low, q_up;             // tails of the last draw of the last two rows
  double phi2(int i, int x) const { return g[i][c - 2][x] + g[i][c - 1][q_rho[i] - x]; }
  double pair2(int pop, int rem, double thr) {
    const int i = r - 2;
    const Draw d(lf.data(), pop, q_rho[i], rem);
    auto psi = [&](int y) { return phi2(i, y) + phi2(i + 1, rem - y); };
    ++work;
    if (d.lo == d.hi) return psi(d.lo) >= thr ? 1.0 : 0.0;
    const int m = argmin(psi, d.lo, d.hi, q_hm[0] >= 0 ? q_hm[0] : d.mode);
    q_hm[0] = m;
    if (psi(m) >= thr) return 1.0;
    const int ya = down_end(psi, d.lo, m, thr, q_ha[0] >= 0 ? q_ha[0] : m);
    const int yb = up_end(psi, m, d.hi, thr, q_hb[0] >= 0 ? q_hb[0] : m);
    q_ha[0] = ya; q_hb[0] = yb;
    if (yb - ya - 1 <= 16) {  // narrow centre: 1 - centre when the tail is not small
      double cen = 0;
      for (int y = std::max(ya + 1, d.lo); y <= std::min(yb - 1, d.hi); ++y) cen += std::exp(d.lh(y));
      if (cen <= 0.9) return std::max(0.0, 1.0 - cen);
    }
    if (tail_method_option != TailMethod::Direct) {
      std::int64_t terms = 0;
      return q_low.get(rem, ya, terms) + q_up.get(rem, yb, terms);
    }
    return (ya >= d.lo ? d.tail(ya, d.lo, -1) : 0.0) + (yb <= d.hi ? d.tail(yb, d.hi, +1) : 0.0);
  }
  double rows2(int i, int pop, int rem, double thr) {
    if (i == r - 2) return pair2(pop, rem, thr);
    const Draw d(lf.data(), pop, q_rho[i], rem);
    Neu acc;
    auto one = [&](int x) {
      const double t = std::exp(d.lh(x));
      acc.add(t * rows2(i + 1, pop - q_rho[i], rem - x, thr - phi2(i, x)));
      return t;
    };
    // from the mode outward; stop when the rest (geometric bound) < 1e-18 of
    // the sum, or < 1e-300 of the mass listed (when the tail found is 0 or
    // tiny: then at most O(sqrt N) values, and the mass left out is
    // below 1e-300 of the mass of the entry)
    double listed = 0;
    for (int dir = -1; dir <= 1; dir += 2) {
      double prev = -1;
      for (int x = dir < 0 ? d.mode : d.mode + 1; x >= d.lo && x <= d.hi; x += dir) {
        const double t = one(x);
        listed += t;
        if (prev > 0) {
          const double q = t / prev;
          if (q < 1 && t * q / (1 - q) < std::max(1e-18 * acc.val(), 1e-300 * listed)) break;
        }
        prev = t;
      }
    }
    return acc.val();
  }
  double last2(int u, double P) {
    q_rho = S[c - 2].s(u);
    int pop = 0;
    for (int i = 0; i < r; ++i) pop += q_rho[i];
    for (TableTails* t : {&q_low, &q_up}) {
      t->law.c0 = q_rho[r - 2]; t->law.c1 = q_rho[r - 1];
      t->law.logp.lf = lf.data();
      t->reset();
    }
    q_up.upper = true;
    return rows2(0, pop, C[c - 2], lim - P);
  }

  double solve() {
    discover();
    W.assign(std::max(1, threads), Worker());
    for (auto& w : W) w.acc.init(eps);
    Neu tail;
    int a = 0, b = c;
    std::vector<std::vector<Ent>> L(1, std::vector<Ent>{{0.0, 1.0}});
    std::vector<std::vector<Ent>> F(S[c].size(), std::vector<Ent>{{0.0, 1.0}});
    std::vector<double> Fin(S[c].size(), 0.0);
    std::vector<std::vector<double>> Fsuf(S[c].size(), std::vector<double>{1.0, 0.0});
    double costA = -1, costB = -1;
    if (close2) b = kend;
    while (a < b) {
      if (costA < 0) costA = close2 ? 0.0 : cost_forward(a, L);
      if (costB < 0) costB = close2 ? 1.0 : cost_backward(b, F);
      if (costA <= costB) {  // forward step a -> a + 1: each child sums over its parents
        const Stage& cur = S[a];
        const Stage& nx = S[a + 1];
        std::vector<std::vector<double>> Ls(L.size());  // suffix sums of the masses
        for (int u = 0; u < (int)L.size(); ++u) {
          const auto& A = L[u];
          if (A.empty()) continue;
          auto& sf = Ls[u];
          sf.assign(A.size() + 1, 0.0);
          for (size_t q = A.size(); q-- > 0;) sf[q] = sf[q + 1] + A[q].second;
          if (cur.bulk[u] > 0) tail.add(sf[0] * cur.bulk[u]);
        }
        std::vector<size_t> ib(nx.size() + 1, 0);  // incoming transitions of each child
        for (int u = 0; u < (int)L.size(); ++u)
          if (!L[u].empty())
            for (size_t t = cur.tb[u]; t < cur.tb[u + 1]; ++t) ++ib[cur.tr[t].child + 1];
        for (int v = 0; v < nx.size(); ++v) ib[v + 1] += ib[v];
        std::vector<size_t> it(ib[nx.size()]);
        std::vector<int> par(it.size());
        {
          std::vector<size_t> pos(ib.begin(), ib.end() - 1);
          for (int u = 0; u < (int)L.size(); ++u)
            if (!L[u].empty())
              for (size_t t = cur.tb[u]; t < cur.tb[u + 1]; ++t) {
                const size_t p = pos[cur.tr[t].child]++;
                it[p] = t; par[p] = u;
              }
        }
        std::vector<std::vector<Ent>> nxL(nx.size());
        pfor(nx.size(), (int)W.size(), [&](int wi, int v) {
          Worker& w = W[wi];
          for (size_t p = ib[v]; p < ib[v + 1]; ++p) {
            const Trans& e = cur.tr[it[p]];
            const auto& A = L[par[p]];
            const size_t hi = std::lower_bound(A.begin(), A.end(), Ent{lim + margin - e.g - nx.lb[v], -1e300}) - A.begin();
            const size_t lo = std::lower_bound(A.begin(), A.begin() + hi, Ent{lim - margin - e.g - nx.ub[v], -1e300}) - A.begin();
            if (hi < A.size()) w.tail.add(e.h * Ls[par[p]][hi]);
            for (size_t q = lo; q < hi; ++q) w.acc.add(A[q].first + e.g, A[q].second * e.h);
            tick_work(w, hi - lo + 1);
          }
          w.acc.take(nxL[v], eps);
        });
        L.swap(nxL);
        ++a;
        costA = -1;
#ifdef RXC_TRACE
        { size_t ne = 0; for (auto& v : L) ne += v.size();
          std::fprintf(stderr, "forward to %d: entries %zu t=%.3f\n", a, ne, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); }
#endif
      } else {  // backward step b -> b - 1
        const Stage& cur = S[b - 1];
        std::vector<std::vector<Ent>> nF(cur.size());
        std::vector<double> nFin(cur.size(), 0.0);
        pfor(cur.size(), (int)W.size(), [&](int wi, int u) {
          if (!(cur.pmin[u] <= cur.pmax[u])) return;
          Worker& w = W[wi];
          const double inT = lim + margin - cur.pmin[u], outT = lim - margin - cur.pmax[u];
          Neu in;
          in.add(cur.bulk[u]);
          for (size_t t = cur.tb[u]; t < cur.tb[u + 1]; ++t) {
            const Trans& e = cur.tr[t];
            const auto& B = F[e.child];
            const size_t hi = std::lower_bound(B.begin(), B.end(), Ent{inT - e.g, -1e300}) - B.begin();
            const size_t lo = std::lower_bound(B.begin(), B.begin() + hi, Ent{outT - e.g, -1e300}) - B.begin();
            in.add(e.h * (Fin[e.child] + Fsuf[e.child][hi]));
            for (size_t q = lo; q < hi; ++q) w.acc.add(B[q].first + e.g, B[q].second * e.h);
            tick_work(w, hi - lo + 1);
          }
          w.acc.take(nF[u], eps);
          nFin[u] = in.val();
        });
        F.swap(nF); Fin.swap(nFin);
        Fsuf.assign(F.size(), {});
        for (size_t u = 0; u < F.size(); ++u) {
          Fsuf[u].assign(F[u].size() + 1, 0.0);
          for (size_t q = F[u].size(); q-- > 0;) Fsuf[u][q] = Fsuf[u][q + 1] + F[u][q].second;
        }
        --b;
        costB = -1;
#ifdef RXC_TRACE
        { size_t ne = 0; for (auto& v : F) ne += v.size();
          std::fprintf(stderr, "backward to %d: entries %zu t=%.3f\n", b, ne, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); }
#endif
      }
    }
    if (close2) {  // each forward entry at stage c - 2: closed form of the rest
      q_ha.assign(1, -1); q_hb.assign(1, -1); q_hm.assign(1, -1);
      for (int u = 0; u < (int)std::min(L.size(), (size_t)S[a].size()); ++u) {
        Neu s;
        for (const auto& e : L[u]) s.add(e.second * last2(u, e.first));
        tail.add(s.val());
        if ((u & 63) == 0) tick();
      }
      for (auto& w : W) { tail.add(w.tail.s); tail.add(w.tail.c); work += w.work; }
      return tail.val();
    }
    // join at stage a == b: for each forward entry, the backward mass with T_B >= lim - T_A
    L.resize(S[a].size()); F.resize(S[a].size()); Fin.resize(S[a].size(), 0.0);
    for (int u = 0; u < S[a].size(); ++u) {
      const auto& A = L[u];
      if (A.empty()) continue;
      const auto& B = F[u];
      size_t idx = B.size();
      Neu s;
      for (const auto& e : A) {
        const double v = lim - e.first;
        while (idx > 0 && B[idx - 1].first >= v) --idx;
        s.add(e.second * (Fin[u] + (B.empty() ? 0.0 : Fsuf[u][idx])));
      }
      tail.add(s.val());
      work += A.size() + B.size();
    }
    for (auto& w : W) { tail.add(w.tail.s); tail.add(w.tail.c); work += w.work; }
    return tail.val();
  }
};


// Certified upper bound of the p-value, without the search (O(r c) work).
// M = number of tables with the margins <= prod over the cells (i, j),
// i, j >= 1, of (min(R_i, C_j) + 1) (row 0 and column 0 follow from the
// totals). log P(x) = A - sum log x_ij!, A = sum log R_i! + sum log C_j! -
// log N!.
//   prob : each table of the tail has P(x) <= P(x_obs) e^tau, so
//          p <= M P(x_obs) e^tau.
//   chisq: log x! >= x log x - x gives log P(x) <= A - K - sum_ij KL_ij, with
//          KL_ij = x log(x / e) - x + e (e = e_ij) and K = sum R log R +
//          sum C log C - N log N - N (sum x log e_ij depends only on the
//          margins). A cell with d = (x - e)^2 / e has KL >= psi_e(d) =
//          (e + s) log(1 + s / e) - s, s = sqrt(d e) (the side x > e is the
//          smaller one). psi_e is concave and increasing in d, and a table of
//          the tail has sum d >= lim. So sum KL >= max(min_ij psi_ij(lim),
//          knapsack bound): with d_ij <= dmax_ij and psi(d) >= d psi(dmax) /
//          dmax, the minimum of sum d_ij psi(dmax_ij) / dmax_ij over sum d >=
//          lim (greedy, smallest ratio first) is a lower bound.
//          p <= M exp(A - K - that bound).
// Returns log of the bound (can be > 0: no information).
// Arguments: R, C (> 0), N, A, and lpobs = log P(x_obs) ("prob").
inline double log_bound(const std::vector<int>& R, const std::vector<int>& C, int N, double A, bool chisq,
                        double lpobs, double lim) {
  const int r = (int)R.size(), c = (int)C.size();
  int i0 = 0, j0 = 0;  // the largest row and column follow from the others
  for (int i = 1; i < r; ++i) if (R[i] > R[i0]) i0 = i;
  for (int j = 1; j < c; ++j) if (C[j] > C[j0]) j0 = j;
  double logM = 0;
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < c; ++j)
      if (i != i0 && j != j0) logM += std::log(std::min(R[i], C[j]) + 1.0);
  if (!chisq) return logM + lpobs + 1e-7 + 1e-9 * (std::fabs(lpobs) + 1);
  auto xlx = [](double x) { return x > 0 ? x * std::log(x) : 0.0; };
  double K = -xlx(N) - N;
  for (int v : R) K += xlx(v);
  for (int v : C) K += xlx(v);
  auto psi = [](double e, double d) {
    const double s = std::sqrt(d * e);
    return (e + s) * std::log1p(s / e) - s;
  };
  double best = 1e300;
  std::vector<std::pair<double, double>> items;  // (psi(dmax) / dmax, dmax)
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < c; ++j) {
      const double e = double(R[i]) * C[j] / N, cap = std::min(R[i], C[j]);
      const double dmax = std::max((cap - e) * (cap - e), e * e) / e;
      best = std::min(best, psi(e, std::max(lim, 0.0)));
      if (dmax > 0) items.push_back({psi(e, dmax) / dmax, dmax});
    }
  std::sort(items.begin(), items.end());
  double need = std::max(lim, 0.0), ks = 0;
  for (auto& it : items) {
    const double d = std::min(need, it.second);
    ks += d * it.first;
    need -= d;
    if (need <= 0) break;
  }
  if (need > 0) return -1e300;  // no table reaches lim
  const double kl = std::max(best, ks) * (1 - 1e-12);
  return logM + A - K - kl + 1e-9 * (std::fabs(A) + std::fabs(K) + 1);
}
}  // namespace detail_rxc

namespace detail_rxc {
// Set-up of the network for a table (checks done). Returns false when the
// table has fewer than 2 non-empty rows or columns (p = 1). statistic: as
// table_rxc; lb: log_bound.
inline bool setup_net(const std::vector<std::vector<int>>& table, bool chisq, int threads, long long total, Net& P,
                      double& statistic, double& lb) {
  namespace d = detail_rxc;
  const size_t c0 = table[0].size();
  // drop empty rows and columns; rows = the smaller dimension
  std::vector<size_t> ri, cj;
  for (size_t i = 0; i < table.size(); ++i) {
    long long s = 0;
    for (int v : table[i]) s += v;
    if (s) ri.push_back(i);
  }
  for (size_t j = 0; j < c0; ++j) {
    long long s = 0;
    for (auto& row : table) s += row[j];
    if (s) cj.push_back(j);
  }
  if (ri.size() < 2 || cj.size() < 2) return false;
  const bool tr = ri.size() > cj.size();
  const int r = (int)(tr ? cj.size() : ri.size()), c = (int)(tr ? ri.size() : cj.size());
  std::vector<std::vector<int>> y(r, std::vector<int>(c));
  for (int a = 0; a < r; ++a)
    for (int b = 0; b < c; ++b) y[a][b] = tr ? table[ri[b]][cj[a]] : table[ri[a]][cj[b]];
  std::vector<int> R(r, 0), C(c, 0);
  for (int a = 0; a < r; ++a)
    for (int b = 0; b < c; ++b) { R[a] += y[a][b]; C[b] += y[a][b]; }
  // rows and columns by total, decreasing (rows with equal totals are next to each other)
  std::vector<int> ro(r), co(c);
  for (int a = 0; a < r; ++a) ro[a] = a;
  for (int b = 0; b < c; ++b) co[b] = b;
  std::stable_sort(ro.begin(), ro.end(), [&](int a, int b) { return R[a] > R[b]; });
  std::stable_sort(co.begin(), co.end(), [&](int a, int b) { return C[a] > C[b]; });

  P.chisq = chisq; P.r = r; P.c = c; P.threads = threads;
  for (int a : ro) P.R.push_back(R[a]);
  for (int b : co) P.C.push_back(C[b]);
  P.N = (int)total;
  P.lf.assign(P.N + 2, 0.0);
  {  // log k! = sum of log j (compensated sum: error near 1e-16 sqrt(k) log k,
     // below the rounding of the stored value; faster than lgamma)
    d::Neu s;
    for (int k = 2; k <= P.N + 1; ++k) { s.add(std::log(double(k))); P.lf[k] = s.val(); }
  }
  P.grp.assign(r, 0);
  P.gstart.assign(1, 0);
  for (int i = 1; i < r; ++i) {
    P.grp[i] = P.grp[i - 1];
    if (chisq && P.R[i] != P.R[i - 1]) { ++P.grp[i]; P.gstart.push_back(i); }
  }
  P.gstart.push_back(r);
  P.g.assign(r, std::vector<std::vector<double>>(c));
  double Tobs = 0;
  for (int i = 0; i < r; ++i)
    for (int k = 0; k < c; ++k) {
      const int mx = std::min(P.R[i], P.C[k]);
      P.g[i][k].resize(mx + 1);
      const double e = double(P.R[i]) * P.C[k] / P.N;
      for (int v = 0; v <= mx; ++v) P.g[i][k][v] = chisq ? (v - e) * (v - e) / e : P.lf[v];
      Tobs += P.g[i][k][y[ro[i]][co[k]]];
    }
  const double tau = chisq ? 1e-8 * std::max(std::fabs(Tobs), 1.0) : 1e-7;
  P.lim = Tobs - tau;
  P.eps = 1e-13 * std::max(1.0, std::fabs(Tobs));
  // safety margin of the bound tests (rounding of the bounds and of the sums)
  P.margin = 1e-11 * (std::fabs(Tobs) + P.N * std::log(P.N + 1.0) + 1);
  P.close2 = c <= d::close2_max_c;
  P.kend = P.close2 ? c - 2 : c;
  double lconst = -P.lf[P.N];
  for (int v : P.R) lconst += P.lf[v];
  for (int v : P.C) lconst += P.lf[v];
  statistic = chisq ? Tobs : Tobs - lconst;
  lb = d::log_bound(P.R, P.C, P.N, lconst, chisq, -statistic, P.lim);
  return true;
}

// The problem of rxc_bounds.hpp for the network: same sorted margins, cell
// statistic g, log factorials, threshold lim, and margin (a bound of the
// rounding of T: the cells are >= 0 and their sum has relative error far
// below 1e-11).
inline detail_rxcb::Prob bounds_problem(const Net& P) {
  detail_rxcb::Prob q;
  q.r = P.r; q.c = P.c; q.N = P.N; q.R = P.R; q.C = P.C;
  q.g = &P.g; q.lf = &P.lf;
  q.lim = P.lim; q.margin = P.margin; q.chisq = P.chisq;
  return q;
}

// The certified bounds of the bound search with a cap on its work (no
// exact search before). For the tests: a stop at any point gives valid
// bounds. Returns {p_lower, p_upper}.
inline std::pair<double, double> bound_search_capped(const std::vector<std::vector<int>>& table,
                                                     const std::string& stat, long long work_cap) {
  long long total = 0;
  for (auto& row : table)
    for (int v : row) total += v;
  Net P;
  double statistic = 0, lb = 0;
  if (!setup_net(table, stat == "chisq", 1, total, P, statistic, lb)) return {1.0, 1.0};
  P.bcap_ = work_cap;
  return P.bound_search();
}
}  // namespace detail_rxc

// Exact conditional test of independence for an r x c table given both
// margins. stat: "prob" (Fisher-Freeman-Halton; statistic = -log P(x |
// margins)) or "chisq" (Pearson X^2). threads >= 1 (the list steps use the
// threads; the discovery and the bounds use one thread). max_seconds > 0:
// when the exact search stops (see "Stopped search" above), the result is a
// certified bound (exact = false, p_lower <= p <= p_upper, pvalue = p_upper).
// Rows and columns with zero total are dropped; a table that then has fewer
// than 2 rows or columns gives p = 1.
inline TestResult table_rxc(const std::vector<std::vector<int>>& table, const std::string& stat = "prob",
                            int threads = 1, double max_seconds = 0) {
  namespace d = detail_rxc;
  namespace b = detail_rxcb;
  const std::string method = "rxc-network";
  if (stat != "prob" && stat != "chisq") throw std::invalid_argument("table_rxc: stat must be \"prob\" or \"chisq\"");
  if (threads < 1) throw std::invalid_argument("table_rxc: threads must be >= 1");
  if (!(max_seconds >= 0)) throw std::invalid_argument("table_rxc: max_seconds must be >= 0");
  if (table.size() < 2) throw std::invalid_argument("table_rxc: need at least 2 rows");
  const size_t c0 = table[0].size();
  if (c0 < 2) throw std::invalid_argument("table_rxc: need at least 2 columns");
  long long total = 0;
  for (auto& row : table) {
    if (row.size() != c0) throw std::invalid_argument("table_rxc: rows have different lengths");
    for (int v : row) {
      if (v < 0) throw std::invalid_argument("table_rxc: negative count");
      total += v;
    }
  }
  if (total > 100000000LL) throw std::invalid_argument("table_rxc: total count too large");
  const bool chisq = stat == "chisq";

  d::Net P;
  double statistic = 0, lb = 0;
  if (!d::setup_net(table, chisq, threads, total, P, statistic, lb)) return exact_result(0.0, 1.0, 0, method);
  if (!(max_seconds > 0)) {  // no time limit: the exact search only
    P.maxsec = 0;
    P.t0 = std::chrono::steady_clock::now();
    try {
      const double p = std::min(1.0, std::max(0.0, P.solve()));
      return exact_result(statistic, p, P.work, method);
    } catch (const std::runtime_error& e) {
      if (std::string(e.what()) != "memory limit") throw;
      // no time limit but too many transitions: the cheap Chernoff bounds of
      // rxc_bounds.hpp (no lattice: that needs a time limit), then the bound
      // search, as before
      b::Prob bp = d::bounds_problem(P);
      b::Options o;
      o.lattice = false;
      o.fourier = false;
      const b::Bounds bb = b::tail_bounds(bp, o);
      double hi = std::min(bb.hi, lb < 0 ? std::exp(lb) : 1.0), lo = std::min(bb.lo, hi);
      std::string how = bb.how;
      long long work = P.work + bb.work;
      if (hi - lo > 0.02 * hi) {
        const auto bs = P.bound_search();
        work += P.bwork_;
        if (bs.second < hi || bs.first > lo) how += "; bound search";
        hi = std::min(hi, bs.second);
        lo = std::max(lo, std::min(bs.first, hi));
      }
      return bounds_result(statistic, lo, hi, work, "rxc-bound (memory limit; " + how + ")");
    }
  }
  const auto start = std::chrono::steady_clock::now();
  auto at = [&](double frac) {
    return start + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                       std::chrono::duration<double>(frac * max_seconds));
  };
  auto since = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(); };
  // 1. Chernoff bounds with Hoelder (cheap)
  b::Prob bp = d::bounds_problem(P);
  bp.has_deadline = true;
  bp.deadline = at(0.05);
  b::Options quick_opt;
  quick_opt.lattice = false;
  quick_opt.fourier = false;
  const b::Bounds q = b::tail_bounds(bp, quick_opt);
  double lo = q.lo, hi = std::min(q.hi, lb < 0 ? std::exp(lb) : 1.0);
  std::string how = q.how;
  long long work = q.work;
  // 2. the exact search: 0.45 max_seconds, or 1 s when hi < 1e-10
  const double quick = d::search_seconds(max_seconds, hi > 0 ? std::log(hi) : -1e300);
  const bool short_search = quick < max_seconds;
  P.t0 = start;
  P.maxsec = short_search ? since() + quick : 0.45 * max_seconds;
  std::string stop;
  try {
    const double p = std::min(1.0, std::max(0.0, P.solve()));
    return exact_result(statistic, p, P.work + work, method);
  } catch (const std::runtime_error& e) {
    stop = e.what();
    if (stop != "time limit" && stop != "memory limit") throw;
  }
  work += P.work;
  auto result = [&]() {
    lo = std::min(lo, hi);
    return bounds_result(statistic, std::max(0.0, lo), std::min(1.0, hi), work, "rxc-bound (" + stop + "; " + how + ")");
  };
  if (short_search) return result();
  // 3. the bounds of rxc_bounds.hpp, then the bound search
  bp.deadline = at(0.9);
  const b::Bounds nb = b::tail_bounds(bp);
  work += nb.work;
  if (nb.hi < hi || nb.lo > lo) how = nb.how;
  hi = std::min(hi, nb.hi);
  lo = std::max(lo, nb.lo);
  if (hi - lo <= 0.02 * hi) return result();
  P.maxsec = max_seconds;
  const auto bs = P.bound_search();
  work += P.bwork_;
  if (bs.second < hi || bs.first > lo) how += "; bound search";
  hi = std::min(hi, bs.second);
  lo = std::max(lo, std::min(bs.first, hi));
  return result();
}

}  // namespace exactcounts
