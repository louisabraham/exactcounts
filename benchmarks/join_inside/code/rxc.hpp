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
//   llr  : T = sum x_ij log x_ij           (the G-test: G = 2 (T - sum R_i log R_i
//          - sum C_j log C_j + N log N), so G and T give the same order)
// Ties: T >= T_obs - tau, tau = 1e-7 (prob, as R fisher.test),
// 1e-8 max(|T_obs|, 1) (chisq), or 1e-8 max(G_obs / 2, 1) + 1e-13 |T_obs| (llr).
// The returned statistic is -log P(x_obs | margins) for "prob", Pearson X^2
// for "chisq" and G for "llr".
// The result names the method as the paper does: "bypass" for tables with 3
// columns (closed form of the last two columns), "mitm" for larger tables,
// "fourier" or "chernoff" for the certified bounds (the bound that gave the
// upper end), and "trivial" for p = 1 with no computation.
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
// Bound. For each node, a lower bound lb of the rest of T (the columns not
// yet filled): the Lagrange bound of min sum_ij g_ij(x_ij) with the row and
// column totals as constraints: the minimum is found for each cell apart. Any
// multipliers give a valid bound. They have a closed form: those of the best
// table of real numbers ("chisq"), or nearly those ("prob"). The bound is a
// sum over the cells, so a partial column x_0..x_i adds a non-negative
// penalty per filled cell. A past value P is "resolved" when
// P + lb >= T_obs - tau: all its completions are in the tail, and its mass
// goes to the p-value. (An upper bound of the rest, to drop the pasts with no
// completion in the tail, made no measurable difference, and was removed in
// December 2026: benchmarks/tables_mitm.)
//
// Discovery. From the root, stage by stage, each node u gets the range
// [pmin, pmax] of its past values that are not resolved. The columns of u
// are listed cell by cell (one hypergeometric draw per cell, exchangeable
// rows as one draw of their sum and then a partition). A branch whose
// penalty shows that all its completions are in the tail for P = pmin is
// not listed: its mass is summed directly from the hypergeometric terms (or
// as 1 - listed mass when that mass is < 1/2), so no mass is dropped and
// there is no truncation parameter. The other columns are the transitions of u.
//
// Lists and meet in the middle. Forward lists L(u) hold the distinct past
// values of node u with their masses (only values not resolved). Backward
// lists F(u) hold the distinct values of the rest of T with their
// conditional probabilities, only in the window [lim - pmax, lim - pmin]
// (lim = T_obs - tau); the mass above the window is one number Fin(u) (in the
// tail for every past of u), the mass below is dropped. Values of T closer
// than eps = min(1e-13 a, max(1e-3 tau, 1e-15 a)), a = max(1, |T_obs|), are
// merged (a hash on T rounded to eps); a merge moves a value by at most eps,
// so only a table with T within c * eps of lim can change side. eps is 1000
// times smaller than tau, except for "prob" when N is above about 10^6: then
// 1e-15 a, about 5 units of the last place of T, is the floor. At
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
// Time limit. When max_seconds > 0 (times from the start of the call):
//  1. Young's bound (rxc_bounds.hpp): cheap, at most 0.1 max_seconds.
//  2. The exact search. When the upper bound of 1 is below 1e-10, the
//     decision does not depend on the exact value: the search stops after at
//     most 1 s. Else it stops when the time left is the time that the Fourier
//     method needs (1000 sums on its lattice, at most 0.8 max_seconds). It
//     has all the time when the Fourier method cannot be used: its lattice is
//     too large, or the upper bound of 1 is below 1e-5.
//  3. When the search stops (time, or the memory limit): the Fourier method
//     (rxc_bounds.hpp), until max_seconds or until the interval is narrow
//     (width <= 2 % of p_upper).
// The result is the larger lower bound and the smaller upper bound of 1 and
// 3 (exact = false). Without a time limit, only the memory limit can stop the
// search; 1 and 3 then run after it, without a time limit.
//
// Memory: the transitions of all stages are kept (24 bytes each); more than
// 3e7 transitions (max_transitions, 720 MB), more than kMaxNodeBytes of nodes
// or more than kMaxEntries entries of the lists stop the search ("memory
// limit"): about 2 GB in all.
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
#include <functional>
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

// The statistic of a table: the order of the tables (see the top of this file).
enum TableStat { kProb = 0, kChisq = 1, kLlr = 2 };

inline int table_stat(const std::string& stat) {
  if (stat == "prob") return kProb;
  if (stat == "chisq") return kChisq;
  if (stat == "llr") return kLlr;
  throw std::invalid_argument("table_test: stat must be 'prob', 'chisq' or 'llr'");
}

// x log x (0 at x = 0)
inline double xlogx(double x) { return x > 0 ? x * std::log(x) : 0.0; }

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

inline double prof_add = 0, prof_copy = 0, prof_sort = 0, prof_suf = 0, prof_join = 0, prof_fjoin = 0;  // PROFILE
inline int radix_mode = 0, fuse_mode = 0;  // EXPERIMENT: radix sort in take(); last step joined at once (no sort, no list)
inline double prof_now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
struct Trans { int child; double g, h; };  // child node, T of the column, probability
using Ent = std::pair<double, double>;      // (T, mass)

// Sorts by T and merges the entries whose T is at most eps above the first
// T of a group.
inline void merge_sorted(std::vector<Ent>& v, double eps) {
  if (v.size() < 2) return;
  size_t o = 0;
  for (size_t k = 1; k < v.size(); ++k) {
    if (v[k].first - v[o].first <= eps) v[o].second += v[k].second;
    else v[++o] = v[k];
  }
  v.resize(o + 1);
}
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
  // LSD radix sort (8-bit digits) on the grid key: the keys of the slots are distinct and in the
  // order of T (k = llround(T / q) is monotone), so the order is the same as the sort by T
  std::vector<std::uint64_t> rk, tk;
  std::vector<Ent> rv, tv;
  void take_radix(std::vector<Ent>& out, double eps) {
    const double t0 = prof_now();
    const size_t n = used.size();
    std::int64_t kmin = INT64_MAX, kmax = INT64_MIN;
    for (auto u : used) { kmin = std::min(kmin, key[u]); kmax = std::max(kmax, key[u]); }
    rk.resize(n); rv.resize(n); tk.resize(n); tv.resize(n);
    for (size_t i = 0; i < n; ++i) { const auto u = used[i]; rk[i] = std::uint64_t(key[u] - kmin); rv[i] = val[u]; key[u] = INT64_MIN; }
    used.clear();
    const std::uint64_t range = std::uint64_t(kmax - kmin);
    int passes = 0;
    while (passes < 8 && (range >> (8 * passes)) != 0) ++passes;
    std::uint32_t h[8][256] = {};
    for (size_t i = 0; i < n; ++i) { const std::uint64_t k = rk[i]; for (int p = 0; p < passes; ++p) ++h[p][(k >> (8 * p)) & 255]; }
    for (int p = 0; p < passes; ++p) {
      if (h[p][(rk[0] >> (8 * p)) & 255] == n) continue;  // one digit for all: nothing to do
      std::uint32_t pos[256], acc = 0;
      for (int d = 0; d < 256; ++d) { pos[d] = acc; acc += h[p][d]; }
      for (size_t i = 0; i < n; ++i) { const std::uint32_t q = pos[(rk[i] >> (8 * p)) & 255]++; tk[q] = rk[i]; tv[q] = rv[i]; }
      rk.swap(tk); rv.swap(tv);
    }
    out.assign(rv.begin(), rv.end());
    const double t1 = prof_now();
    merge_sorted(out, eps);
    prof_copy += t1 - t0; prof_sort += prof_now() - t1;  // here "copy" holds the radix passes and the copy
  }
  // calls f(entry) for each entry (any order) and clears
  template <class Fn> void drain(Fn f) {
    for (auto u : used) { f(val[u]); key[u] = INT64_MIN; }
    used.clear();
  }
  void take(std::vector<Ent>& out, double eps) {
    if (radix_mode && used.size() >= 64) { take_radix(out, eps); return; }
    const double t0 = prof_now();
    out.clear();
    for (auto u : used) { out.push_back(val[u]); key[u] = INT64_MIN; }
    used.clear();
    const double t1 = prof_now();
    merge(out, eps);
    prof_copy += t1 - t0; prof_sort += prof_now() - t1;
  }
};

// The nodes of one stage.
struct Stage {
  int r = 0;
  std::vector<int> st;          // node u: st[u r .. u r + r)
  std::vector<int> slot;        // hash table of the nodes
  size_t mask = 0;
  std::vector<double> lb;       // lower bound of the rest of T
  std::vector<double> th, m0;   // lb terms of the cells of this column (r per node)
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

// An upper bound below this value decides the test: the exact value is not
// needed, and the exact search then has at most 1 s.
constexpr double kFarBelow = 1e-10;
// Time of the exact search when the call has a time limit (max_seconds > 0),
// log_bound: log of a certified upper bound.
inline double search_seconds(double max_seconds, double log_bound) {
  if (max_seconds > 0 && log_bound < std::log(kFarBelow)) return std::min(max_seconds, 1.0);
  return max_seconds;
}

// Knobs for the tests and the benchmarks only (core/tests, benchmarks); the
// bindings do not change them.
// The closed form of the last two columns is used when c <= close2_max_c.
inline int close2_max_c = 3;
// Rows with equal totals (Net::split_run): 0 = the cheaper listing, 1 = always as
// a run, 2 = always one row at a time (1 and 2: for the tests).
inline int run_option = 0;
// Lower bound of the rest of T that resolves a past (Net::node): 0 = lb (the
// default), 1 = no lb (no early accept; for the measurements of
// benchmarks/tables_mitm, where 2 and 3 were the upper bound, now
// removed: 2 = 0, 3 = 1). The p-value does not change, only the cost.
inline int bounds_option = 0;
// EXPERIMENT: 1 = transpose against the default; col_perm: order of the columns after the sort (indices into the sorted columns)
inline int flip_option = 0;
inline std::vector<int> col_perm;
// EXPERIMENT: 0 = whole columns; 1 = the middle column (odd c >= 5) is cut after row r/2; 2 = every column is cut
inline int split_option = 0;
// EXPERIMENT: >= 0 forces the join stage (forward moves while a < join_at, backward while b > join_at)
inline int join_at = -1;
inline int count_mode = 0;  // EXPERIMENT: 1 = every column has mass 1, so the list masses count the partial tables
// EXPERIMENT: >= 0: bit k cuts column k (sorted order) after row cut_h (0: r / 2)
inline int cut_mask = -1;
inline int cut_h = 0;
// EXPERIMENT: bit k: a cut column k is discovered in two half stages, then its transitions are composed into one whole stage
inline int compose_mask = 0;
// EXPERIMENT: step rule. 0 = work (number of entries made); 1 = estimated time from a sample of the nodes:
// kA per entry made, kE per entry kept after the merge, kTF / kTB per transition visited (forward / backward)
inline int step_rule = 0;
inline double kA = 2e-9, kAB = 3.5e-9, kE = 45e-9, kTF = 5e-9, kTB = 80e-9, kS = 40e-9;
inline int est_log = 0;
inline double est_budget_knob = 3e5;
// The search stops ("memory limit") when it has more transitions (24 bytes each;
// smaller values: for the tests).
inline size_t max_transitions = 30000000;
// Memory budget of the nodes (bytes) and of the entries of the lists (16 bytes
// each, and 8 for their suffix sums); larger values: for the benchmarks that
// count the operations of the method itself.
inline double kMaxNodeBytes = 5e8;
inline double kMaxEntries = 3e7;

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
  int kind = kProb;    // TableStat
  int r = 0, c = 0, N = 0, threads = 1;
  bool close2 = false;  // the last two columns: closed form (last2), no lists
  int kend = 0;         // the discovery expands the stages k < kend
  int nst = 0;          // number of stages (c without a cut)
  std::vector<int> sc, s0, s1;  // stage s lists rows [s0, s1) of column sc
  std::vector<long long> Ssum;  // Ssum[k] = C_k + ... + C_{c-1}
  int kc_ = 0, r0_ = 0, r1_ = 0, Ck_ = 0;
  std::vector<int> R, C, grp, gstart;  // rows sorted by group; gstart: first row of each group, then r
  std::vector<double> lf;              // lf[k] = log k!
  // gsup[k]: the cell function g(k) (log k! or k log k)
  std::vector<double> gsup;
  double node_bytes = 0;               // memory of the nodes
  std::vector<std::vector<std::vector<double>>> g;  // g[i][k][x]: T of cell (i, k) with value x
  double lim = 0, eps = 0, margin = 0;
  std::vector<Stage> S;
  double maxsec = 0;
  std::chrono::steady_clock::time_point t0;
  long long work = 0;
  size_t ntrans = 0;
  struct StepLog { char dir; int stage; double entries, work, sec, mass; };
  std::vector<StepLog> steplog;  // EXPERIMENT
  std::vector<std::pair<int,size_t>> disclog;  // EXPERIMENT: nodes, transitions of each stage
  double secs() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
  long long wsum() const { long long x = 0; for (auto& w : W) x += w.work; return x; }

  void tick() const {
    check_interrupt();
    if (maxsec > 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > maxsec)
      throw std::runtime_error("time limit");
  }

  // canonical node: decreasing order inside each group
  void canon(int* y, int cut = 0) const {
    auto srt = [&](int a, int b) {
      for (int i = a + 1; i < b; ++i) {
        int v = y[i], j = i;
        while (j > a && y[j - 1] < v) { y[j] = y[j - 1]; --j; }
        y[j] = v;
      }
    };
    for (size_t q = 0; q + 1 < gstart.size(); ++q) {
      const int a = gstart[q], b = gstart[q + 1];
      if (cut > a && cut < b) { srt(a, cut); srt(cut, b); } else srt(a, b);
    }
  }

  // argmin over integer x in [0, cap] of g[i][j][x] - th x (g convex in x)
  int xstar(int i, int j, double th, int cap) const {
    if (kind == kLlr) {  // the increments (x + 1) log(x + 1) - x log x cross th near e^(th - 1)
      const double e = std::exp(th - 1);
      int x = e >= cap ? cap : (int)e;
      x = std::max(0, std::min(cap, x));
      while (x > 0 && g[i][j][x] - g[i][j][x - 1] > th) --x;
      while (x < cap && g[i][j][x + 1] - g[i][j][x] < th) ++x;
      return x;
    }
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

  // Lower bound of the rest of T (columns k..c-1) given rho, the Lagrange
  // function
  //   sum_i lam_i rho_i + sum_j mu_j C_j + sum_ij min_x (g_ij(x) - (lam_i + mu_j) x).
  // Multipliers, with S0 = sum_i rho_i:
  //   chisq: those of the best real table x_ij = rho_i C_j / S0 (e_ij has the
  //          product form R_i C_j / N), mu_j = 0;
  //   prob : lam_i = log((rho_i + 1/2) / sqrt(S0)), mu_j = log((C_j + 1/2) / sqrt(S0)).
  // th, m0: the terms of the cells of column k.
  std::vector<double> lam, mu;
  double bound(const int* rho, int st, double* th, double* m0) {
    const int k = sc[st], i0 = s0[st];
    double S0 = 0;
    for (int i = 0; i < r; ++i) S0 += rho[i];
    const int Ck = C[k] - (int)(Ssum[k] - (long long)S0);  // what is left of column k
    if (S0 <= 0) { for (int i = 0; i < r; ++i) { th[i] = 0; m0[i] = 0; } return 0.0; }
    lam.assign(r, 0.0); mu.assign(c, 0.0);
    if (chisq) {
      for (int i = 0; i < r; ++i) lam[i] = 2 * (rho[i] * double(N) / (double(R[i]) * S0) - 1);
    } else {
      // prob: near the best real table; llr: the same plus 1/2 for each
      // (the derivative of x log x is log x + 1)
      const double h = 0.5 * std::log(S0), e = kind == kLlr ? 0.5 : 0.0;
      for (int i = 0; i < r; ++i) lam[i] = std::log(rho[i] + 0.5) - h + e;
      for (int j = k; j < c; ++j) mu[j] = std::log((j == k ? Ck : C[j]) + 0.5) - h + e;
    }
    double v = 0;
    for (int i = 0; i < r; ++i) v += lam[i] * rho[i];
    for (int j = k; j < c; ++j) v += mu[j] * (j == k ? Ck : C[j]);
    for (int i = 0; i < r; ++i) { th[i] = 0; m0[i] = 0; }
    for (int i = 0; i < r; ++i)
      for (int j = k; j < c; ++j) {
        if (j == k && i < i0) continue;
        const double t = lam[i] + mu[j];
        const int x = xstar(i, j, t, std::min(rho[i], j == k ? Ck : C[j]));
        const double mm = g[i][j][x] - t * x;
        v += mm;
        if (j == k) { th[i] = t; m0[i] = mm; }
      }
    return v;
  }

  // index of node y at stage k (made, with its bounds, if new)
  int node(int k, const int* y) {
    Stage& s = S[k];
    auto pr = s.add(y);
    if (pr.second) {
      node_bytes += 24.0 * r + 56;  // st, th, m0; slot, lb, pmin, pmax, bulk, tb
      if (node_bytes > kMaxNodeBytes) throw std::runtime_error("memory limit");
      if (k == nst) {
        s.lb.push_back(0);
      } else {
        const size_t o = (size_t)pr.first * r;
        s.th.resize(o + r); s.m0.resize(o + r);
        s.lb.push_back(bound(y, k, s.th.data() + o, s.m0.data() + o));
        if (bounds_option & 1) s.lb.back() = -1e300;
      }
    }
    return pr.first;
  }

  // ---- listing of the columns of one node
  // Penalty of a filled cell (i, k) with value x (>= 0):
  //   pen(x) = g(x) - th_i x - m0_i  (in-tail test: acc + pen >= slack)
  std::vector<int> xv, yv, runl_;
  std::vector<Trans> tmp;
  Neu bulkacc;
  const int* rho_ = nullptr;
  const double *th_ = nullptr, *m0_ = nullptr;
  double slack_ = 0;
  int k_ = 0;

  long long nleaf_ = 0;
  void leaf(double lh, double gg) {
    if ((++nleaf_ & 4095) == 0) {
      tick();
      if (tmp.size() + ntrans > max_transitions) throw std::runtime_error("memory limit");
    }
    for (int t = 0; t < r; ++t) yv[t] = rho_[t] - xv[t];
    canon(yv.data(), k_ + 1 < nst ? s0[k_ + 1] : 0);
    tmp.push_back({node(k_ + 1, yv.data()), gg, count_mode ? 0.0 : lh});
  }
  // rows i.. of the column; pop = sum of rho over rows i.., rem = rest of C_k,
  // lh = log mass, acc = penalty, gg = T of the filled cells
  void rec(int i, int pop, int rem, double lh, double acc, double gg) {
    if (i == r1_) { leaf(lh, gg); return; }  // end of the rows of a cut column
    if (runl_[i] > 1) { run(i, runl_[i], pop, rem, lh, acc, gg); return; }
    const double* gi = g[i][kc_].data();
    auto pen = [&](int x) { return gi[x] - th_[i] * x - m0_[i]; };
    if (i == r - 1) {  // last row: forced
      if (acc + pen(rem) >= slack_) { bulkacc.add(std::exp(lh)); return; }
      xv[i] = rem;
      leaf(lh, gg + gi[rem]);
      return;
    }
    const Draw d(lf.data(), pop, rho_[i], rem);
    const int x0 = std::min(d.hi, std::max(d.lo, xstar(i, kc_, th_[i], std::min(rho_[i], Ck_))));
    if (!(acc + pen(x0) < slack_)) { bulkacc.add(std::exp(lh)); return; }
    int a = x0, b = x0;  // pen is convex: the listed values are an interval
    while (a - 1 >= d.lo && acc + pen(a - 1) < slack_) --a;
    while (b + 1 <= d.hi && acc + pen(b + 1) < slack_) ++b;
    double kept = 0;
    for (int x = a; x <= b; ++x) {
      if ((++nleaf_ & 4095) == 0) tick();
      const double l = d.lh(x);
      kept += std::exp(l);
      xv[i] = x;
      rec(i + 1, pop - rho_[i], rem - x, lh + l, acc + pen(x), gg + gi[x]);
    }
    const double out = d.outside(a, b, kept);
    if (out > 0) bulkacc.add(std::exp(lh) * out);
  }

  // Rows i..i+L-1 have the same remaining total, group and bound terms: they
  // are exchangeable. Their sum t is one hypergeometric draw; given t, the
  // values are listed as non-increasing sequences with their number of
  // orderings. State of the run being listed:
  int ri_ = 0, rL_ = 0, rpop_ = 0, rrem_ = 0, rt_ = 0;
  double rlh_ = 0, racc_ = 0, rgg_ = 0, rlt_ = 0;
  bool rlast_ = false;
  void parts(int l, int s, int maxv, double lp, double P, double G) {
    const int rho = rho_[ri_];
    const double* gi = g[ri_][kc_].data();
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
      if (rlast_) leaf(lt, rgg_ + G);
      else rec(ri_ + rL_, rpop_ - rL_ * rho, rrem_ - rt_, lt, racc_ + P, rgg_ + G);
      return;
    }
    const int left = rL_ - l;
    const int lo = (s + left - 1) / left, hi = std::min(maxv, s);
    for (int x = hi; x >= lo; --x) {
      xv[ri_ + l] = x;
      parts(l + 1, s - x, x, lp + lf[rho] - lf[x] - lf[rho - x], P + gi[x] - th_[ri_] * x - m0_[ri_],
            G + gi[x]);
    }
  }
  void run(int i, int L, int pop, int rem, double lh, double acc, double gg) {
    const int rho = rho_[i];
    const int cp = std::min(rho, Ck_);
    const double* gi = g[i][kc_].data();
    auto pen = [&](int x) { return gi[x] - th_[i] * x - m0_[i]; };
    // min over the run values with sum t of the sum of pen (convex): even spread
    auto D = [&](int t) { const int q = t / L, rr = t % L; return (L - rr) * pen(q) + (rr ? rr * pen(q + 1) : 0.0); };
    const bool last = i + L == r;
    const Draw d(lf.data(), pop, L * rho, rem);
    const int lo = last ? rem : d.lo, hi = last ? rem : d.hi;
    int t0 = std::min(hi, std::max(lo, L * xstar(i, kc_, th_[i], cp)));
    while (t0 > lo && D(t0 - 1) < D(t0)) --t0;
    while (t0 < hi && D(t0 + 1) < D(t0)) ++t0;
    if (!(acc + D(t0) < slack_)) { bulkacc.add(std::exp(lh)); return; }
    int a = t0, b = t0;
    while (a - 1 >= lo && acc + D(a - 1) < slack_) --a;
    while (b + 1 <= hi && acc + D(b + 1) < slack_) ++b;
    double kept = 0;
    for (int t = a; t <= b; ++t) {
      const double lt = last ? 0.0 : d.lh(t);
      kept += std::exp(lt);
      // parts() can call rec() and run() again: keep the state of this run
      const int s_ri = ri_, s_rL = rL_, s_pop = rpop_, s_rem = rrem_, s_t = rt_;
      const double s_lh = rlh_, s_acc = racc_, s_gg = rgg_, s_lt = rlt_;
      const bool s_last = rlast_;
      ri_ = i; rL_ = L; rpop_ = pop; rrem_ = rem; rt_ = t;
      rlh_ = lh; racc_ = acc; rgg_ = gg; rlast_ = last;
      rlt_ = lt - (lf[L * rho] - lf[t] - lf[L * rho - t]);  // P(values | t) = prod C(rho, x) / C(L rho, t)
      parts(0, t, std::min(rho, t), 0.0, 0.0, 0.0);
      ri_ = s_ri; rL_ = s_rL; rpop_ = s_pop; rrem_ = s_rem; rt_ = s_t;
      rlh_ = s_lh; racc_ = s_acc; rgg_ = s_gg; rlt_ = s_lt; rlast_ = s_last;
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
    if (L < 3 || run_option == 1) return false;
    if (run_option == 2) return true;
    const double C_k = Ck_;
    double seq = 1.0;
    for (int l = 2; l <= L; ++l) seq *= C_k / (double(l) * (l - 1));
    if (seq < 1e5) return false;
    const int cp = std::min(rho_[i], Ck_);
    const double* gi = g[i][kc_].data();
    auto in = [&](int x) { return gi[x] - th_[i] * x - m0_[i] < slack_; };
    const int x0 = xstar(i, kc_, th_[i], cp);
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
  std::vector<double> x_th, x_m0;
  double expand(int k, int u, double pmin) {
    const Stage& s = S[k];
    const size_t o = (size_t)u * r;
    k_ = k;
    // local copies of the node data (the listing reads them many times)
    std::vector<int>& rho = x_rho;
    std::vector<double>&th = x_th, &m0 = x_m0;
    rho.assign(s.s(u), s.s(u) + r);
    th.assign(s.th.begin() + o, s.th.begin() + o + r); m0.assign(s.m0.begin() + o, s.m0.begin() + o + r);
    rho_ = rho.data(); th_ = th.data(); m0_ = m0.data();
    slack_ = lim + margin - pmin - s.lb[u];
    kc_ = sc[k]; r0_ = s0[k]; r1_ = s1[k];
    {
      long long S0 = 0;
      for (int i = 0; i < r; ++i) S0 += rho[i];
      Ck_ = C[kc_] - (int)(Ssum[kc_] - S0);
    }
    xv.assign(r, 0);
    runl_.assign(r + 1, 1);
    for (int i = r0_; i < r1_;) {
      int j = i + 1;
      while (j < r1_ && grp[j] == grp[i] && rho[j] == rho[i] && th[j] == th[i] && m0[j] == m0[i]) ++j;
      if (!split_run(i, j - i)) runl_[i] = j - i;
      i = j;
    }
    tmp.clear();
    bulkacc = Neu();
    if (slack_ <= 0) return 1.0;
    int pop = 0;
    for (int i = r0_; i < r; ++i) pop += rho[i];
    rec(r0_, pop, Ck_, 0.0, 0.0, 0.0);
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
    S.assign(nst + 1, Stage());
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
        bk.add(expand(k, u, cur.pmin[u]));
        nx.pmin.resize(nx.size(), 1e300); nx.pmax.resize(nx.size(), -1e300);
        for (const Trans& e : tmp) {
          const double inT = lim + margin - nx.lb[e.child];
          if (cur.pmin[u] + e.g >= inT) { bk.add(e.h); continue; }  // in the tail for every past
          nx.pmin[e.child] = std::min(nx.pmin[e.child], cur.pmin[u] + e.g);
          nx.pmax[e.child] = std::max(nx.pmax[e.child], std::min(cur.pmax[u] + e.g, inT));
          cur.tr.push_back(e);
        }
        work += tmp.size();
        cur.bulk[u] = bk.val();
        cur.tb.push_back(cur.tr.size());
        if (cur.tr.size() + ntrans > max_transitions) throw std::runtime_error("memory limit");
      }
      ntrans += cur.tr.size();
      disclog.push_back({cur.size(), cur.tr.size()});
#ifdef RXC_TRACE
      std::fprintf(stderr, "discover stage %d: nodes %d, next nodes %d, transitions %zu, t=%.3f\n", k, cur.size(), nx.size(),
                   cur.tr.size(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
#endif
      nx.pmin.resize(nx.size(), 1e300); nx.pmax.resize(nx.size(), -1e300);
    }
    // EXPERIMENT: compose the half stages of the columns of compose_mask (last first)
    if (compose_mask) {
      for (int s = nst - 2; s >= 0; --s)
        if (s0[s] == 0 && s1[s] < r && s + 1 < nst && sc[s + 1] == sc[s] && ((compose_mask >> sc[s]) & 1)) compose_cut(s);
      ntrans = 0;
      for (int k = 0; k < kend; ++k) ntrans += S[k].tr.size();
      if (ntrans > max_transitions) throw std::runtime_error("memory limit");
    }
  }
  double tcompose = 0;
  int ncomposed = 0;
  void compose_cut(int s) {
    const double t1 = secs();
    Stage& top = S[s];
    const Stage& mid = S[s + 1];
    const Stage& nx = S[s + 2];
    std::vector<Trans> ntr;
    std::vector<size_t> ntb(1, 0);
    std::vector<double> nbulk(top.size(), 0.0);
    std::vector<Trans> buf;
    for (int u = 0; u < top.size(); ++u) {
      if (!(top.pmin[u] <= top.pmax[u])) { ntb.push_back(ntr.size()); continue; }
      Neu bk;
      bk.add(top.bulk[u]);
      buf.clear();
      for (size_t q = top.tb[u]; q < top.tb[u + 1]; ++q) {
        const Trans& e1 = top.tr[q];
        const int m = e1.child;
        bk.add(e1.h * mid.bulk[m]);
        for (size_t q2 = mid.tb[m]; q2 < mid.tb[m + 1]; ++q2) {
          const Trans& e2 = mid.tr[q2];
          const double g = e1.g + e2.g, h = e1.h * e2.h;
          if (top.pmin[u] + g >= lim + margin - nx.lb[e2.child]) { bk.add(h); continue; }
          buf.push_back({e2.child, g, h});
        }
      }
      std::sort(buf.begin(), buf.end(), [](const Trans& a, const Trans& b) {
        return a.child != b.child ? a.child < b.child : a.g < b.g;
      });
      const size_t start = ntr.size();
      for (const Trans& e : buf) {
        if (ntr.size() > start && e.child == ntr.back().child && e.g - ntr.back().g <= eps) ntr.back().h += e.h;
        else ntr.push_back(e);
      }
      nbulk[u] = bk.val();
      ntb.push_back(ntr.size());
      if ((u & 255) == 0) tick();
    }
    top.tr.swap(ntr); top.tb.swap(ntb); top.bulk.swap(nbulk);
    S.erase(S.begin() + s + 1);
    sc.erase(sc.begin() + s + 1); s0.erase(s0.begin() + s + 1); s1.erase(s1.begin() + s + 1);
    s1[s] = r;
    --nst;
    kend = close2 ? c - 2 : nst;
    tcompose += secs() - t1;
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

  // EXPERIMENT: estimated time of a step from a sample of the nodes (random order, until a budget of
  // entries made; the totals are scaled by the transitions visited)
  inline static double est_budget = est_budget_knob;
  double eW = 0, eE = 0, eT = 0;  // work, entries, transitions (or paths) of the last estimate
  // EXPERIMENT: work of a step from a uniform sample of its transitions (or of its top transitions for
  // the composed paths): an unbiased estimate, where a prefix of the transitions of a node is not
  inline static int est_uniform = 20000;
  double uw_backward(int b, const std::vector<std::vector<Ent>>& F, bool comp) {
    const Stage& t = S[comp ? b - 2 : b - 1];
    const Stage* mid = comp ? &S[b - 1] : nullptr;
    const size_t T = t.tr.size();
    if (T == 0) return 0;
    const size_t stride = std::max<size_t>(1, T / est_uniform);
    double w = 0, ns = 0, tot = 0;
    for (int u = 0; u < t.size(); ++u) {
      if (!(t.pmin[u] <= t.pmax[u])) continue;
      tot += double(t.tb[u + 1] - t.tb[u]);
      const double inT = lim + margin - t.pmin[u], outT = lim - margin - t.pmax[u];
      size_t q = (t.tb[u] + stride - 1) / stride * stride;
      for (; q < t.tb[u + 1]; q += stride) {
        const Trans& e1 = t.tr[q];
        ns += 1;
        auto one = [&](int v, double gg) {
          const auto& B = F[v];
          const size_t hi = std::lower_bound(B.begin(), B.end(), Ent{inT - gg, -1e300}) - B.begin();
          const size_t lo = std::lower_bound(B.begin(), B.begin() + hi, Ent{outT - gg, -1e300}) - B.begin();
          w += double(hi - lo) + 1;
        };
        if (!comp) one(e1.child, e1.g);
        else for (size_t q2 = mid->tb[e1.child]; q2 < mid->tb[e1.child + 1]; ++q2) one(mid->tr[q2].child, e1.g + mid->tr[q2].g);
      }
    }
    return ns > 0 ? w * tot / ns : 0.0;
  }
  double uw_forward(int a, const std::vector<std::vector<Ent>>& L, bool comp) {
    const Stage& s = S[a];
    const Stage* mid = comp ? &S[a + 1] : nullptr;
    const Stage& nx = S[comp ? a + 2 : a + 1];
    const size_t T = s.tr.size();
    if (T == 0) return 0;
    const size_t stride = std::max<size_t>(1, T / est_uniform);
    double w = 0, ns = 0, tot = 0;
    for (int u = 0; u < (int)L.size(); ++u) {
      const auto& A = L[u];
      if (A.empty()) continue;
      tot += double(s.tb[u + 1] - s.tb[u]);
      size_t q = (s.tb[u] + stride - 1) / stride * stride;
      for (; q < s.tb[u + 1]; q += stride) {
        const Trans& e1 = s.tr[q];
        ns += 1;
        auto one = [&](int v, double gg) {
          w += double(std::lower_bound(A.begin(), A.end(), Ent{lim + margin - gg - nx.lb[v], -1e300}) - A.begin()) + 1;
        };
        if (!comp) one(e1.child, e1.g);
        else for (size_t q2 = mid->tb[e1.child]; q2 < mid->tb[e1.child + 1]; ++q2) one(mid->tr[q2].child, e1.g + mid->tr[q2].g);
      }
    }
    return ns > 0 ? w * tot / ns : 0.0;
  }
  // backward step over a whole cut column (stages b - 2 and b - 1) with its paths composed
  double est_backward_comp(int b, const std::vector<std::vector<Ent>>& F) {
    const double t_start = secs();
    const Stage& t = S[b - 2];
    const Stage& mid = S[b - 1];
    const int n = t.size();
    double paths = 0;
    for (int u = 0; u < n; ++u)
      if (t.pmin[u] <= t.pmax[u])
        for (size_t q = t.tb[u]; q < t.tb[u + 1]; ++q) { const int m = t.tr[q].child; paths += double(mid.tb[m + 1] - mid.tb[m]); }
    double work = 0, ent = 0, paths_s = 0;
    Acc& acc = W[0].acc;
    std::vector<Ent> out;
    int ns = 0;
    for (long long i = 0; i < n && (work < est_budget || (ns < est_min_nodes && work < 3 * est_budget)); ++i) {
      const int u = (int)((i * 2654435761LL) % n);
      if (!(t.pmin[u] <= t.pmax[u])) continue;
      ++ns;
      const double inT = lim + margin - t.pmin[u], outT = lim - margin - t.pmax[u];
      for (size_t q = t.tb[u]; q < t.tb[u + 1] && (work < est_budget || (ns <= est_min_nodes && work < 3 * est_budget)); ++q) {
        const Trans& e1 = t.tr[q];
        const int m = e1.child;
        for (size_t q2 = mid.tb[m]; q2 < mid.tb[m + 1]; ++q2) {
          const Trans& e2 = mid.tr[q2];
          const double gg = e1.g + e2.g, hh = e1.h * e2.h;
          const auto& B = F[e2.child];
          const size_t hi = std::lower_bound(B.begin(), B.end(), Ent{inT - gg, -1e300}) - B.begin();
          const size_t lo = std::lower_bound(B.begin(), B.begin() + hi, Ent{outT - gg, -1e300}) - B.begin();
          for (size_t z = lo; z < hi; ++z) acc.add(B[z].first + gg, B[z].second * hh);
          work += double(hi - lo) + 1;
          paths_s += 1;
        }
      }
      acc.take(out, eps);
      ent += out.size();
    }
    const double sc2 = paths_s > 0 ? paths / paths_s : 0.0;
    eW = uw_backward(b, F, true); eE = ent * sc2; eT = paths;
    const double tm = kAB * eW + kE * eE + kTB * paths;
    if (est_log) std::fprintf(stderr, "est B%d (composed): work %.3g ent %.3g paths %.3g -> %.3g s [est took %.3g s]\n", b - 2, eW, eE, paths, tm, secs() - t_start);
    return tm;
  }
  // forward step over a whole cut column (stages a and a + 1) with its paths composed
  double est_forward_comp(int a, const std::vector<std::vector<Ent>>& L) {
    const double t_start = secs();
    const Stage& s = S[a];
    const Stage& mid = S[a + 1];
    const Stage& nx = S[a + 2];
    const int nm = mid.size(), n2 = nx.size();
    // top transitions into each mid node (from pasts that are listed)
    std::vector<size_t> ibm(nm + 1, 0);
    for (int u = 0; u < (int)L.size(); ++u)
      if (!L[u].empty())
        for (size_t q = s.tb[u]; q < s.tb[u + 1]; ++q) ++ibm[s.tr[q].child + 1];
    for (int m = 0; m < nm; ++m) ibm[m + 1] += ibm[m];
    std::vector<size_t> itm(ibm[nm]);
    std::vector<int> parm(itm.size());
    {
      std::vector<size_t> pos(ibm.begin(), ibm.end() - 1);
      for (int u = 0; u < (int)L.size(); ++u)
        if (!L[u].empty())
          for (size_t q = s.tb[u]; q < s.tb[u + 1]; ++q) { const size_t pp = pos[s.tr[q].child]++; itm[pp] = q; parm[pp] = u; }
    }
    // bottom transitions into each child (from mid nodes that are reached)
    std::vector<size_t> ibv(n2 + 1, 0);
    double paths = 0;
    for (int m = 0; m < nm && m < (int)mid.tb.size() - 1; ++m) {
      if (ibm[m] == ibm[m + 1]) continue;
      paths += double(ibm[m + 1] - ibm[m]) * double(mid.tb[m + 1] - mid.tb[m]);
      for (size_t q = mid.tb[m]; q < mid.tb[m + 1]; ++q) ++ibv[mid.tr[q].child + 1];
    }
    for (int v = 0; v < n2; ++v) ibv[v + 1] += ibv[v];
    std::vector<size_t> itv(ibv[n2]);
    std::vector<int> parv(itv.size());
    {
      std::vector<size_t> pos(ibv.begin(), ibv.end() - 1);
      for (int m = 0; m < nm && m < (int)mid.tb.size() - 1; ++m) {
        if (ibm[m] == ibm[m + 1]) continue;
        for (size_t q = mid.tb[m]; q < mid.tb[m + 1]; ++q) { const size_t pp = pos[mid.tr[q].child]++; itv[pp] = q; parv[pp] = m; }
      }
    }
    double work = 0, ent = 0, paths_s = 0;
    Acc& acc = W[0].acc;
    std::vector<Ent> out;
    int ns = 0;
    for (long long i = 0; i < n2 && (work < est_budget || (ns < est_min_nodes && work < 3 * est_budget)); ++i) {
      const int v = (int)((i * 2654435761LL) % n2);
      if (ibv[v] == ibv[v + 1]) continue;
      ++ns;
      for (size_t p2 = ibv[v]; p2 < ibv[v + 1] && (work < est_budget || (ns <= est_min_nodes && work < 3 * est_budget)); ++p2) {
        const Trans& e2 = mid.tr[itv[p2]];
        const int m = parv[p2];
        for (size_t p1 = ibm[m]; p1 < ibm[m + 1]; ++p1) {
          const Trans& e1 = s.tr[itm[p1]];
          const auto& A = L[parm[p1]];
          const double gg = e1.g + e2.g, hh = e1.h * e2.h;
          const size_t hi = std::lower_bound(A.begin(), A.end(), Ent{lim + margin - gg - nx.lb[v], -1e300}) - A.begin();
          for (size_t z = 0; z < hi; ++z) acc.add(A[z].first + gg, A[z].second * hh);
          work += double(hi) + 1;
          paths_s += 1;
        }
      }
      acc.take(out, eps);
      ent += out.size();
    }
    const double sc2 = paths_s > 0 ? paths / paths_s : 0.0;
    eW = uw_forward(a, L, true); eE = ent * sc2; eT = paths;
    const double tm = kA * eW + kE * eE + kTF * paths;
    if (est_log) std::fprintf(stderr, "est F%d (composed): work %.3g ent %.3g paths %.3g -> %.3g s [est took %.3g s]\n", a + 2, eW, eE, paths, tm, secs() - t_start);
    return tm;
  }
  inline static int est_min_nodes = 16;
  double est_backward(int b, const std::vector<std::vector<Ent>>& F, const std::vector<double>& Fin) {
    const double t_start = secs();
    const Stage& t = S[b - 1];
    const int n = t.size();
    double trans = 0;
    for (int u = 0; u < n; ++u)
      if (t.pmin[u] <= t.pmax[u]) trans += double(t.tb[u + 1] - t.tb[u]);
    double work = 0, ent = 0, trans_s = 0;
    Acc& acc = W[0].acc;
    std::vector<Ent> out;
    int ns = 0;
    for (long long i = 0; i < n && (work < est_budget || (ns < est_min_nodes && work < 3 * est_budget)); ++i) {
      const int u = (int)((i * 2654435761LL) % n);
      if (!(t.pmin[u] <= t.pmax[u])) continue;
      ++ns;
      const double inT = lim + margin - t.pmin[u], outT = lim - margin - t.pmax[u];
      for (size_t q = t.tb[u]; q < t.tb[u + 1] && (work < est_budget || (ns <= est_min_nodes && work < 3 * est_budget)); ++q) {
        trans_s += 1;
        const Trans& e = t.tr[q];
        const auto& B = F[e.child];
        const size_t hi = std::lower_bound(B.begin(), B.end(), Ent{inT - e.g, -1e300}) - B.begin();
        const size_t lo = std::lower_bound(B.begin(), B.begin() + hi, Ent{outT - e.g, -1e300}) - B.begin();
        for (size_t z = lo; z < hi; ++z) acc.add(B[z].first + e.g, B[z].second * e.h);
        work += double(hi - lo) + 1;
      }
      acc.take(out, eps);
      ent += out.size();
    }
    (void)Fin;
    const double sc = trans_s > 0 ? trans / trans_s : 0.0;
    eW = uw_backward(b, F, false); eE = ent * sc; eT = trans;
    const double tm = kAB * eW + kE * eE + kTB * trans;
    if (est_log) std::fprintf(stderr, "est B%d: work %.3g ent %.3g trans %.3g (sampled %.2g%%) -> %.3g s [est took %.3g s]\n", b - 1, eW, eE, trans, 100 / std::max(sc, 1.0), tm, secs() - t_start);
    return tm;
  }
  double est_forward(int a, const std::vector<std::vector<Ent>>& L) {
    const double t_start = secs();
    const Stage& s = S[a];
    const Stage& s1 = S[a + 1];
    const int n1 = s1.size();
    double trans = 0;
    std::vector<size_t> ib(n1 + 1, 0);
    for (int u = 0; u < (int)L.size(); ++u)
      if (!L[u].empty())
        for (size_t q = s.tb[u]; q < s.tb[u + 1]; ++q) ++ib[s.tr[q].child + 1];
    for (int v = 0; v < n1; ++v) ib[v + 1] += ib[v];
    std::vector<size_t> it(ib[n1]);
    std::vector<int> par(it.size());
    {
      std::vector<size_t> pos(ib.begin(), ib.end() - 1);
      for (int u = 0; u < (int)L.size(); ++u)
        if (!L[u].empty())
          for (size_t q = s.tb[u]; q < s.tb[u + 1]; ++q) { const size_t p = pos[s.tr[q].child]++; it[p] = q; par[p] = u; }
    }
    trans = double(it.size());
    double work = 0, ent = 0, trans_s = 0;
    Acc& acc = W[0].acc;
    std::vector<Ent> out;
    int ns = 0;
    for (long long i = 0; i < n1 && (work < est_budget || (ns < est_min_nodes && work < 3 * est_budget)); ++i) {
      const int v = (int)((i * 2654435761LL) % n1);
      if (ib[v] == ib[v + 1]) continue;
      ++ns;
      for (size_t p = ib[v]; p < ib[v + 1] && (work < est_budget || (ns <= est_min_nodes && work < 3 * est_budget)); ++p) {
        trans_s += 1;
        const Trans& e = s.tr[it[p]];
        const auto& A = L[par[p]];
        const size_t hi = std::lower_bound(A.begin(), A.end(), Ent{lim + margin - e.g - s1.lb[v], -1e300}) - A.begin();
        for (size_t z = 0; z < hi; ++z) acc.add(A[z].first + e.g, A[z].second * e.h);
        work += double(hi) + 1;
      }
      acc.take(out, eps);
      ent += out.size();
    }
    const double sc = trans_s > 0 ? trans / trans_s : 0.0;
    eW = uw_forward(a, L, false); eE = ent * sc; eT = trans;
    const double tm = kA * eW + kE * eE + kTF * trans;
    if (est_log) std::fprintf(stderr, "est F%d: work %.3g ent %.3g trans %.3g (sampled %.2g%%) -> %.3g s [est took %.3g s]\n", a + 1, eW, eE, trans, 100 / std::max(sc, 1.0), tm, secs() - t_start);
    return tm;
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
        cost += std::lower_bound(A.begin(), A.end(), Ent{lim + margin - e.g - s1.lb[e.child], -1e300}) - A.begin();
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
  // Row r - 3 (rows3): only the interval of the values with a completion
  // below the threshold is listed; the other values go to the tail as two
  // tails of the draw. Rows before it (r > 3; not used, the closed form is
  // for 3 columns): a listing goes out from the mode and stops when the rest
  // of the mass is below 1e-18 of the sum found, or below 1e-300 of the mass
  // listed (geometric bound). From one value to the next, rem changes by 1
  // and a, b by a few units, so the two tails are changed from the last ones
  // (tail_update.hpp): O(1) terms per value.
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
    if (i == r - 3) return rows3(i, pop, rem, thr, d);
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
  // Row r - 3 (the row before the last two), with no stop of the listing by
  // probability. F(x) = phi2(i, x) + min_y psi(y), with psi of the last two
  // rows for the total rem - x, is convex in x (a minimum over y of a sum of
  // convex functions of x, y and x + y). So the values x with a completion
  // below thr are an interval [a, b]; every completion of the other values is
  // in the tail, and their mass is two tails of the draw (or 1 - listed).
  int q_hx = -1, q_hy = -1, q_hxa = -1, q_hxb = -1;
  double rows3(int i, int pop, int rem, double thr, const Draw& d) {
    const int pop2 = pop - q_rho[i];
    auto F = [&](int x) {
      const Draw d2(lf.data(), pop2, q_rho[i + 1], rem - x);
      auto psi = [&](int y) { return phi2(i + 1, y) + phi2(i + 2, rem - x - y); };
      ++work;
      const int m = argmin(psi, d2.lo, d2.hi, q_hy >= 0 ? q_hy : d2.mode);
      q_hy = m;
      return phi2(i, x) + psi(m);
    };
    const int m = argmin(F, d.lo, d.hi, q_hx >= 0 ? q_hx : d.mode);
    q_hx = m;
    if (F(m) >= thr) return 1.0;
    const int xa = down_end(F, d.lo, m, thr, q_hxa >= 0 ? q_hxa : m);
    const int xb = up_end(F, m, d.hi, thr, q_hxb >= 0 ? q_hxb : m);
    q_hxa = xa; q_hxb = xb;
    const int a = std::max(xa + 1, d.lo), b = std::min(xb - 1, d.hi);
    Neu acc;
    double kept = 0;
    for (int x = a; x <= b; ++x) {
      const double t = std::exp(d.lh(x));
      kept += t;
      acc.add(t * rows2(i + 1, pop2, rem - x, thr - phi2(i, x)));
    }
    acc.add(d.outside(a, b, kept));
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

  // The memory budget of the lists (kMaxEntries).
  static void check_entries(const std::vector<std::vector<Ent>>& L, const std::vector<std::vector<Ent>>& F) {
    double ne = 0;
    for (const auto& v : L) ne += v.size();
    for (const auto& v : F) ne += v.size();
    if (ne > kMaxEntries) throw std::runtime_error("memory limit");
  }

  double tdisc = 0;
  double solve() {
    discover();
    tdisc = secs();
    W.assign(std::max(1, threads), Worker());
    for (auto& w : W) w.acc.init(eps);
    Neu tail;
    int a = 0, b = nst;
    std::vector<std::vector<Ent>> L(1, std::vector<Ent>{{0.0, 1.0}});
    std::vector<std::vector<Ent>> F(S[nst].size(), std::vector<Ent>{{0.0, 1.0}});
    std::vector<double> Fin(S[nst].size(), 0.0);
    std::vector<std::vector<double>> Fsuf(S[nst].size(), std::vector<double>{1.0, 0.0});
    double costA = -1, costB = -1;
    bool compF = false, compB = false;
    bool fused = false;
    if (close2) b = kend;
    while (a < b) {
      bool fwd;
      const long long w0 = wsum();
      if (join_at >= 0 && !close2) fwd = fuse_mode ? !(b > join_at) : a < join_at;
      else if (step_rule == 1 && !close2) {
        if (costA < 0) costA = est_forward(a, L);
        if (costB < 0) costB = est_backward(b, F, Fin);
        fwd = costA <= costB;
      } else if (step_rule == 2 && !close2) {
        // the cost of crossing the next column on each side: for a cut column, the cheaper of
        // two half steps and one step over the composed paths (the second half step is estimated
        // with its work scaled from the composed one: W2 = Wc E1 / W1)
        if (costA < 0) {
          costA = est_forward(a, L);
          compF = false;
          const bool cutF = a + 2 <= b && s0[a] == 0 && s1[a] < r && sc[a + 1] == sc[a];
          if (cutF) {
            const double W1 = eW, E1 = eE;
            const double cc = est_forward_comp(a, L);
            const double Wc = eW, Ec = eE, Pc = eT;
            const double T2 = double(S[a + 1].tr.size());
            const double half = costA + kA * (W1 > 0 ? Wc * E1 / W1 : 0.0) + kE * Ec + kTF * T2;
            const double comp = cc + kS * Pc;
            if (est_log) std::fprintf(stderr, "  forward column: half %.3g s, composed %.3g s\n", half, comp);
            if (comp < half) { compF = true; costA = comp; } else costA = half;
          }
        }
        if (costB < 0) {
          costB = est_backward(b, F, Fin);
          compB = false;
          const bool cutB = b - 2 >= a && s0[b - 2] == 0 && s1[b - 2] < r && sc[b - 1] == sc[b - 2];
          if (cutB) {
            const double W1 = eW, E1 = eE;
            const double cc = est_backward_comp(b, F);
            const double Wc = eW, Ec = eE, Pc = eT;
            double T2 = 0;
            const Stage& t2 = S[b - 2];
            for (int u = 0; u < t2.size(); ++u) if (t2.pmin[u] <= t2.pmax[u]) T2 += double(t2.tb[u + 1] - t2.tb[u]);
            const double half = costB + kAB * (W1 > 0 ? Wc * E1 / W1 : 0.0) + kE * Ec + kTB * T2;
            const double comp = cc + kS * Pc;
            if (est_log) std::fprintf(stderr, "  backward column: half %.3g s, composed %.3g s\n", half, comp);
            if (comp < half) { compB = true; costB = comp; } else costB = half;
          }
        }
        fwd = costA <= costB;
        if (fwd && compF) { compose_cut(a); --b; costB = -1; compF = false; ++ncomposed; }
        if (!fwd && compB) { compose_cut(b - 2); --b; costA = -1; compB = false; ++ncomposed; }
      } else {
        if (costA < 0) costA = close2 ? 0.0 : cost_forward(a, L);
        if (costB < 0) costB = close2 ? 1.0 : cost_backward(b, F);
        fwd = costA <= costB;
      }
      if (fwd) {  // forward step a -> a + 1: each child sums over its parents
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
        const bool fuseF = fuse_mode && !close2 && a + 1 == b;
        std::vector<double> nKept(fuseF ? nx.size() : 0, 0.0), nMass(fuseF ? nx.size() : 0, 0.0);
        pfor(nx.size(), (int)W.size(), [&](int wi, int v) {
          Worker& w = W[wi];
          const double ta0 = prof_now();
          for (size_t p = ib[v]; p < ib[v + 1]; ++p) {
            const Trans& e = cur.tr[it[p]];
            const auto& A = L[par[p]];
            const size_t hi = std::lower_bound(A.begin(), A.end(), Ent{lim + margin - e.g - nx.lb[v], -1e300}) - A.begin();
            if (hi < A.size()) w.tail.add(e.h * Ls[par[p]][hi]);
            for (size_t q = 0; q < hi; ++q) w.acc.add(A[q].first + e.g, A[q].second * e.h);
            tick_work(w, hi + 1);
          }
          prof_add += prof_now() - ta0;
          if (fuseF) {  // join at once: for each entry (T, m), the backward mass with T_B >= lim - T
            const double tf0 = prof_now();
            const auto& B = F[v];
            const double fin = Fin[v];
            Neu sj; double nk = 0, ms = 0;
            w.acc.drain([&](const Ent& e) {
              const size_t idx = std::lower_bound(B.begin(), B.end(), Ent{lim - e.first, -1e300}) - B.begin();
              sj.add(e.second * (fin + (B.empty() ? 0.0 : Fsuf[v][idx])));
              nk += 1; ms += e.second;
            });
            w.tail.add(sj.val());
            nKept[v] = nk; nMass[v] = ms;
            prof_fjoin += prof_now() - tf0;
          } else w.acc.take(nxL[v], eps);
        });
        if (fuseF) {
          double ne = 0, ms = 0; for (size_t v = 0; v < nKept.size(); ++v) { ne += nKept[v]; ms += nMass[v]; }
          ++a;
          steplog.push_back({'F', a, ne, double(wsum() - w0), secs(), ms});
          fused = true;
          break;
        }
        L.swap(nxL);
        ++a;
        costA = -1;
        { double ne = 0, ms = 0; for (auto& v : L) { ne += v.size(); for (auto& e : v) ms += e.second; } steplog.push_back({'F', a, ne, double(wsum() - w0), secs(), ms}); }
        check_entries(L, F);
#ifdef RXC_TRACE
        { size_t ne = 0; for (auto& v : L) ne += v.size();
          std::fprintf(stderr, "forward to %d: entries %zu t=%.3f\n", a, ne, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); }
#endif
      } else {  // backward step b -> b - 1
        const Stage& cur = S[b - 1];
        std::vector<std::vector<Ent>> nF(cur.size());
        std::vector<double> nFin(cur.size(), 0.0);
        const bool fuseB = fuse_mode && !close2 && a + 1 == b;
        std::vector<std::vector<double>> Lsuf;  // suffix sums of the forward lists at the join stage
        std::vector<double> nKept(fuseB ? cur.size() : 0, 0.0), nMass(fuseB ? cur.size() : 0, 0.0);
        if (fuseB) {
          Lsuf.assign(cur.size(), {});
          for (int u = 0; u < cur.size() && u < (int)L.size(); ++u) {
            Lsuf[u].assign(L[u].size() + 1, 0.0);
            for (size_t q = L[u].size(); q-- > 0;) Lsuf[u][q] = Lsuf[u][q + 1] + L[u][q].second;
          }
        }
        pfor(cur.size(), (int)W.size(), [&](int wi, int u) {
          if (!(cur.pmin[u] <= cur.pmax[u])) return;
          Worker& w = W[wi];
          const double inT = lim + margin - cur.pmin[u], outT = lim - margin - cur.pmax[u];
          Neu in;
          in.add(cur.bulk[u]);
          const double ta0 = prof_now();
          for (size_t t = cur.tb[u]; t < cur.tb[u + 1]; ++t) {
            const Trans& e = cur.tr[t];
            const auto& B = F[e.child];
            const size_t hi = std::lower_bound(B.begin(), B.end(), Ent{inT - e.g, -1e300}) - B.begin();
            const size_t lo = std::lower_bound(B.begin(), B.begin() + hi, Ent{outT - e.g, -1e300}) - B.begin();
            in.add(e.h * (Fin[e.child] + Fsuf[e.child][hi]));
            for (size_t q = lo; q < hi; ++q) w.acc.add(B[q].first + e.g, B[q].second * e.h);
            tick_work(w, hi - lo + 1);
          }
          prof_add += prof_now() - ta0;
          if (fuseB) {  // join at once: sum over A of m_A (Fin + B mass with T_B >= lim - T_A), read from the B side
            const double tf0 = prof_now();
            const double fin = in.val();
            const bool hasA = u < (int)L.size() && !L[u].empty();
            Neu sj; double nk = 0, ms = 0;
            if (hasA) sj.add(fin * Lsuf[u][0]);
            const auto& A = hasA ? L[u] : L[0];
            w.acc.drain([&](const Ent& e) {
              if (hasA) {
                const size_t idx = std::lower_bound(A.begin(), A.end(), Ent{lim - e.first, -1e300}) - A.begin();
                sj.add(e.second * Lsuf[u][idx]);
              }
              nk += 1; ms += e.second;
            });
            w.tail.add(sj.val());
            nKept[u] = nk; nMass[u] = ms;
            prof_fjoin += prof_now() - tf0;
          } else w.acc.take(nF[u], eps);
          nFin[u] = in.val();
        });
        if (fuseB) {
          double ne = 0, ms = 0; for (size_t u = 0; u < nKept.size(); ++u) { ne += nKept[u]; ms += nMass[u]; }
          --b;
          steplog.push_back({'B', b, ne, double(wsum() - w0), secs(), ms});
          fused = true;
          break;
        }
        F.swap(nF); Fin.swap(nFin);
        check_entries(L, F);
        const double ts0 = prof_now();
        Fsuf.assign(F.size(), {});
        for (size_t u = 0; u < F.size(); ++u) {
          Fsuf[u].assign(F[u].size() + 1, 0.0);
          for (size_t q = F[u].size(); q-- > 0;) Fsuf[u][q] = Fsuf[u][q + 1] + F[u][q].second;
        }
        prof_suf += prof_now() - ts0;
        --b;
        costB = -1;
        { double ne = 0, ms = 0; for (auto& v : F) { ne += v.size(); for (auto& e : v) ms += e.second; } steplog.push_back({'B', b, ne, double(wsum() - w0), secs(), ms}); }
#ifdef RXC_TRACE
        { size_t ne = 0; for (auto& v : F) ne += v.size();
          std::fprintf(stderr, "backward to %d: entries %zu t=%.3f\n", b, ne, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); }
#endif
      }
    }
    if (close2) {  // each forward entry at stage c - 2: closed form of the rest
      q_ha.assign(1, -1); q_hb.assign(1, -1); q_hm.assign(1, -1);
      q_hx = q_hy = q_hxa = q_hxb = -1;
      for (int u = 0; u < (int)std::min(L.size(), (size_t)S[a].size()); ++u) {
        Neu s;
        for (const auto& e : L[u]) s.add(e.second * last2(u, e.first));
        tail.add(s.val());
        if ((u & 63) == 0) tick();
      }
      for (auto& w : W) { tail.add(w.tail.s); tail.add(w.tail.c); work += w.work; }
      return tail.val();
    }
    if (fused) {
      for (auto& w : W) { tail.add(w.tail.s); tail.add(w.tail.c); work += w.work; }
      return tail.val();
    }
    // join at stage a == b: for each forward entry, the backward mass with T_B >= lim - T_A
    const double tj0 = prof_now();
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
    prof_join += prof_now() - tj0;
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
//   llr  : log x! >= x log x - x gives log P(x) <= A + N - sum x log x, and a
//          table of the tail has sum x log x >= lim: p <= M exp(A + N - lim).
// Returns log of the bound (can be > 0: no information).
// Arguments: R, C (> 0), N, A, kind (TableStat; a bool gives prob or chisq),
// lpobs = log P(x_obs) ("prob"), and lim (the threshold of T).
inline double log_bound(const std::vector<int>& R, const std::vector<int>& C, int N, double A, int kind,
                        double lpobs, double lim) {
  const bool chisq = kind == kChisq;
  const int r = (int)R.size(), c = (int)C.size();
  int i0 = 0, j0 = 0;  // the largest row and column follow from the others
  for (int i = 1; i < r; ++i) if (R[i] > R[i0]) i0 = i;
  for (int j = 1; j < c; ++j) if (C[j] > C[j0]) j0 = j;
  double logM = 0;
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < c; ++j)
      if (i != i0 && j != j0) logM += std::log(std::min(R[i], C[j]) + 1.0);
  if (kind == kLlr) return logM + A + N - lim + 1e-9 * (std::fabs(A) + N + std::fabs(lim) + 1);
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
// table_rxc.
// kind: TableStat (a bool gives prob or chisq).
inline bool setup_net(const std::vector<std::vector<int>>& table, int kind, int threads, long long total, Net& P,
                      double& statistic) {
  namespace d = detail_rxc;
  const bool chisq = kind == kChisq;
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
  const bool tr = (ri.size() > cj.size()) != (flip_option == 1);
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
  if (!col_perm.empty() && (int)col_perm.size() == c) { std::vector<int> o2(c); for (int b = 0; b < c; ++b) o2[b] = co[col_perm[b]]; co = o2; }

  P.chisq = chisq; P.kind = kind; P.r = r; P.c = c; P.threads = threads;
  for (int a : ro) P.R.push_back(R[a]);
  for (int b : co) P.C.push_back(C[b]);
  P.N = (int)total;
  P.lf.assign(P.N + 2, 0.0);
  {  // log k! = sum of log j (compensated sum: error near 1e-16 sqrt(k) log k,
     // below the rounding of the stored value; faster than lgamma)
    d::Neu s;
    for (int k = 2; k <= P.N + 1; ++k) { s.add(std::log(double(k))); P.lf[k] = s.val(); }
  }
  if (kind == kLlr) {
    P.gsup.resize(P.N + 2);
    for (int k = 0; k <= P.N + 1; ++k) P.gsup[k] = xlogx(k);
  } else {
    P.gsup = P.lf;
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
      for (int v = 0; v <= mx; ++v) P.g[i][k][v] = chisq ? (v - e) * (v - e) / e : P.gsup[v];
      Tobs += P.g[i][k][y[ro[i]][co[k]]];
    }
  // G = 2 (T - Tmin_const): the constant of the margins
  double gconst = xlogx(P.N);
  for (int v : P.R) gconst -= xlogx(v);
  for (int v : P.C) gconst -= xlogx(v);
  const double Gobs = 2 * (Tobs + gconst);
  const double tau = chisq ? 1e-8 * std::max(std::fabs(Tobs), 1.0)
                   : kind == kLlr ? 1e-8 * std::max(Gobs / 2, 1.0) + 1e-13 * std::fabs(Tobs)
                                  : 1e-7;
  P.lim = Tobs - tau;
  // merge margin: below tau. For "prob" at large N, |Tobs| = sum log x! is
  // above 1e6, and 1e-13 |Tobs| alone would be larger than tau = 1e-7. It is
  // not below 1e-15 |Tobs| (about 5 units of the last place of T: the values
  // of the lists are at most about |Tobs|, so T / eps fits in the int64 key of
  // Acc, and a smaller eps would be below the rounding errors of T).
  const double aT = std::max(1.0, std::fabs(Tobs));
  P.eps = std::min(1e-13 * aT, std::max(1e-3 * tau, 1e-15 * aT));
  // safety margin of the bound tests (rounding of the bounds and of the sums)
  P.margin = 1e-11 * (std::fabs(Tobs) + P.N * std::log(P.N + 1.0) + 1);
  P.close2 = c <= d::close2_max_c;
  P.sc.clear(); P.s0.clear(); P.s1.clear();
  for (int k = 0; k < c; ++k) {
    bool cut = !P.close2 && r >= 2 && ((split_option == 1 && c % 2 == 1 && k == (c - 1) / 2) || split_option == 2 || split_option == 3 + k);
    if (cut_mask >= 0) cut = !P.close2 && r >= 2 && ((cut_mask >> k) & 1);
    if (cut_mask == -2) cut = !P.close2 && r >= 4 && k < c - 1;  // EXPERIMENT: auto
    const int hh = cut_h > 0 && cut_h < r ? cut_h : r / 2;
    if (cut) {
      P.sc.push_back(k); P.s0.push_back(0); P.s1.push_back(hh);
      P.sc.push_back(k); P.s0.push_back(hh); P.s1.push_back(r);
    } else {
      P.sc.push_back(k); P.s0.push_back(0); P.s1.push_back(r);
    }
  }
  P.nst = (int)P.sc.size();
  P.Ssum.assign(c + 1, 0);
  for (int k = c - 1; k >= 0; --k) P.Ssum[k] = P.Ssum[k + 1] + P.C[k];
  P.kend = P.close2 ? c - 2 : P.nst;
  double lconst = -P.lf[P.N];
  for (int v : P.R) lconst += P.lf[v];
  for (int v : P.C) lconst += P.lf[v];
  statistic = chisq ? Tobs : kind == kLlr ? std::max(0.0, Gobs) : Tobs - lconst;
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

}  // namespace detail_rxc

// Exact conditional test of independence for an r x c table given both
// margins. stat: "prob" (Fisher-Freeman-Halton; statistic = -log P(x |
// margins)), "chisq" (Pearson X^2) or "llr" (G). threads >= 1 (the list steps
// use the threads; the discovery and the bounds use one thread). When the exact
// search stops (see "Time limit" above), the result is a certified interval
// (exact = false, p_lower <= p <= p_upper, pvalue = p_upper; note: the reason
// and the bounds used).
// Rows and columns with zero total are dropped; a table that then has fewer
// than 2 rows or columns gives p = 1.
namespace detail_rxc {
// Called when the exact search stops at its memory limit, with the time left
// for it (0: no limit). Returns true and sets the result if it found the exact
// p-value (table_2xk: the last-level bypass, which needs no memory).
using MemoryFallback = std::function<bool(double, TestResult&)>;
}  // namespace detail_rxc

inline TestResult table_rxc_with(const std::vector<std::vector<int>>& table, const std::string& stat, int threads,
                                 double max_seconds, const detail_rxc::MemoryFallback& fallback);

inline TestResult table_rxc(const std::vector<std::vector<int>>& table, const std::string& stat = "prob",
                            int threads = 1, double max_seconds = 0) {
  return table_rxc_with(table, stat, threads, max_seconds, nullptr);
}

inline TestResult table_rxc_with(const std::vector<std::vector<int>>& table, const std::string& stat, int threads,
                                 double max_seconds, const detail_rxc::MemoryFallback& fallback) {
  namespace d = detail_rxc;
  namespace b = detail_rxcb;
  const int kind = d::table_stat(stat);
  if (threads < 1) throw std::invalid_argument("table_test: threads must be >= 1");
  check_max_seconds(max_seconds);
  if (!std::isfinite(max_seconds)) max_seconds = 0;
  if (table.size() < 2) throw std::invalid_argument("table_test: need at least 2 rows");
  const size_t c0 = table[0].size();
  if (c0 < 2) throw std::invalid_argument("table_test: need at least 2 columns");
  long long total = 0;
  for (auto& row : table) {
    if (row.size() != c0) throw std::invalid_argument("table_test: rows have different lengths");
    for (int v : row) {
      if (v < 0) throw std::invalid_argument("table_test: counts must be >= 0");
      total += v;
    }
  }
  if (total > 100000000LL) throw std::invalid_argument("table_test: the total count must be at most 1e8");

  d::Net P;
  double statistic = 0;
  if (!d::setup_net(table, kind, threads, total, P, statistic)) return exact_result(0.0, 1.0, 0, "trivial");
  const std::string method = P.close2 ? "bypass" : "mitm";
  const bool timed = max_seconds > 0;
  const auto start = std::chrono::steady_clock::now();
  auto at = [&](double frac) {
    return start + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                       std::chrono::duration<double>(frac * max_seconds));
  };
  b::Prob bp = d::bounds_problem(P);
  const b::Options opt;
  b::Bounds bd;
  b::Plan plan;
  const double fourier_max = 0.8 * max_seconds;
  auto young = [&]() {  // Young's bound, and the lattice of the Fourier method
    bp.has_deadline = timed;
    bp.deadline = at(0.1);
    b::young_bounds(bp, bd);
    bp.deadline = at(1.0);
    plan = b::fourier_plan(bp, bd, opt, timed ? fourier_max : b::kInf);
  };
  P.t0 = start;
  std::string stop;
  long long probe_work = 0;
  if (timed) {
    // A short exact search first: most tables end in less than 1 s, and then
    // they need no bound. Only a search that does not end in time computes
    // Young's bound and the plan of the Fourier method, and starts again.
    P.maxsec = std::min(1.0, 0.1 * max_seconds);
    try {
      const double p = std::min(1.0, std::max(0.0, P.solve()));
      return exact_result(statistic, p, P.work, method);
    } catch (const std::runtime_error& e) {
      stop = e.what();
      if (stop != "time limit" && stop != "memory limit") throw;
    } catch (const std::bad_alloc&) {
      stop = "memory limit";
    }
    probe_work = P.work;
    std::vector<d::Stage>().swap(P.S);
    if (stop == "time limit") {  // a new search, with the time that is left
      d::Net Q;
      d::setup_net(table, kind, threads, total, Q, statistic);
      P = std::move(Q);
      P.t0 = start;
      stop.clear();
    }
    young();
    const double since = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    P.maxsec = bd.hi < d::kFarBelow ? std::min(max_seconds, since + 1.0)
                                    : max_seconds - (plan.ok ? std::min(fourier_max, 1000 * plan.seconds) : 0.0);
  }
  if (stop.empty()) {  // no stop at the memory limit in the short search
    try {
      const double p = std::min(1.0, std::max(0.0, P.solve()));
      return exact_result(statistic, p, probe_work + P.work + bp.work, method);
    } catch (const std::runtime_error& e) {
      stop = e.what();
      if (stop != "time limit" && stop != "memory limit") throw;
    } catch (const std::bad_alloc&) {
      stop = "memory limit";
    }
    std::vector<d::Stage>().swap(P.S);  // the memory of the search
  }
  if (stop == "memory limit" && fallback) {
    const double since = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    const double left = max_seconds - since;
    TestResult fr;
    if ((!timed || left > 0) && fallback(timed ? 0.5 * left : 0.0, fr)) return fr;
  }
  if (!timed) young();
  if (plan.ok) b::fourier_bounds(bp, plan, opt, bd);
  const std::string how = bd.how_hi == "fourier" || bd.how_lo == "fourier" ? "fourier" : "chernoff";
  return bounds_result(statistic, std::min(bd.lo, bd.hi), bd.hi, probe_work + P.work + bp.work, how,
                       stop + " of the exact search; " + bd.how() + (plan.too_large ? "; lattice too large" : ""));
}

}  // namespace exactcounts
