// Exact conditional test for r x c contingency tables (both margins fixed),
// by meet in the middle over the columns. Header-only, C++17.
//
//   TestResult table_rxc_old(table, stat = "prob", threads = 1, max_seconds = 0);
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
// Meet in the middle. The columns are split into two groups A and B. The
// join key is the vector a of the row sums of the A columns. Given a, the A
// part and the B part are independent tables with margins (a, C_A) and
// (R - a, C_B):
//   P(x) = pi(a) P_A(x_A | a) P_B(x_B | R - a),
//   pi(a) = prod C(R_i, a_i) / C(N, N_A)   (multivariate hypergeometric).
// For each key a, the B tables and the A tables are listed and sorted by T
// (radix sort), with prefix and suffix sums of the B probabilities; one
// linear merge then gives, for each A table, the B mass with
// T_A + T_B >= T_obs - tau.
//
// Listing. A table is a chain of univariate hypergeometric draws (one draw
// per cell, column by column; the last row and the last column of a group are
// forced). So each partial table (node) has a known mass: the sum of the
// probabilities of all its completions. A node is not expanded when all its
// completions are in the tail {T >= T_obs - tau}; its full mass goes to the
// p-value. The test for this:
//   prob : (joint mass of the node) * (max probability of the other half)
//          < P_obs e^tau. Every completion then has a smaller probability.
//          The max probability of each half (given the key) is found first
//          by branch and bound (a node's mass bounds every table below it);
//          if pi(a) max_A max_B < P_obs e^tau, the whole key is in the tail.
//   chisq: (partial T) + (lower bound of T on the rest) >= T_obs - tau.
//          Lower bound: each row alone, with the column constraints removed:
//          min sum_j (x_ij - e_ij)^2/e_ij subject to sum_j x_ij = rho_i is
//          (rho_i - E_i)^2 / E_i, E_i = sum of e_ij over the free cells.
// The mass of the draws that are not expanded is summed directly from the
// hypergeometric terms (or as 1 - kept mass when the kept mass is < 1/2), so
// no mass is dropped and there is no truncation parameter. The tails of the
// direct sums stop when the rest is < 1e-18 of the sum (geometric bound,
// valid because the hypergeometric distribution is log-concave).
//
// Orientation and split: a rough cost model is evaluated for the table and
// its transpose; for each, all splits of the columns are tried (c <= 22) or a
// greedy balanced split is used (c > 22).
#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <exception>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "exactcounts/result.hpp"

namespace exactcounts {
namespace detail_rxc_old {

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

struct Problem {
  bool chisq = false;
  int r = 0, c = 0, N = 0;
  std::vector<double> lf;                      // lf[k] = log k!
  std::vector<int> R, C;
  std::vector<std::vector<std::vector<double>>> g;  // g[i][j][x]
  std::vector<int> colsA, colsB;               // last column of each group is forced
  double lim = 0;                              // tail: T >= lim
  double thr = 0;                              // prob: tail <=> log P(x) <= thr

  double lC(int n, int k) const { return lf[n] - lf[k] - lf[n - k]; }

  void init(bool chisq_, const std::vector<int>& R_, const std::vector<int>& C_) {
    chisq = chisq_; R = R_; C = C_; r = (int)R.size(); c = (int)C.size(); N = 0;
    for (int v : R) N += v;
    lf.assign(N + 2, 0.0);
    for (int k = 1; k <= N + 1; ++k) lf[k] = std::lgamma(k + 1.0);
    g.assign(r, std::vector<std::vector<double>>(c));
    for (int i = 0; i < r; ++i)
      for (int j = 0; j < c; ++j) {
        int m = std::min(R[i], C[j]);
        g[i][j].resize(m + 1);
        double e = double(R[i]) * C[j] / N;
        for (int x = 0; x <= m; ++x) g[i][j][x] = chisq ? (x - e) * (x - e) / e : lf[x];
      }
  }
  // chisq lower bound for row i: rho items over free cells of total size S
  double f(int i, int rho, int S) const {
    if (S == 0) return 0.0;
    double E = double(R[i]) * S / N;
    return (rho - E) * (rho - E) / E;
  }
};

// One hypergeometric draw: x successes in `draws` draws from a population of
// `pop` with `succ` successes. Calls keep(x) on a unimodal score to find the
// interval I of expanded values, visit(x, lh) on each value of I, and returns
// the mass (relative to the node) of the values outside I.
struct Draw {
  const double* lf;
  int lo, hi, mode, succ, pop, draws;
  double base;
  Draw(const double* lf_, int pop_, int succ_, int draws_)
      : lf(lf_), succ(succ_), pop(pop_), draws(draws_) {
    lo = std::max(0, draws - (pop - succ)); hi = std::min(succ, draws);
    base = -lC(pop, draws);
    mode = (int)((double(draws) + 1) * (succ + 1) / (pop + 2));
    mode = std::min(hi, std::max(lo, mode));
  }
  double lC(int n, int k) const { return lf[n] - lf[k] - lf[n - k]; }
  double lh(int x) const { return lC(succ, x) + lC(pop - succ, draws - x) + base; }
  // sum of h(x) for x from `from` stepping by `step` up to `to` (inclusive)
  double tail(int from, int to, int step) const {
    double acc = 0, prev = -1;
    for (int x = from; step > 0 ? x <= to : x >= to; x += step) {
      double t = std::exp(lh(x));
      acc += t;
      bool past = step > 0 ? x > mode : x < mode;
      if (past && prev > 0) {
        double q = t / prev;
        if (q < 1 && t * q / (1 - q) < 1e-18 * acc) break;
      }
      prev = t;
    }
    return acc;
  }
  // score(x): unimodal, larger is better; keep(score) says if x is expanded.
  template <class Score, class Keep, class Visit>
  double run(Score score, Keep keep, Visit visit, bool score_is_lh) const {
    int x0 = mode;
    if (!score_is_lh) {  // walk uphill to the maximum of the score
      double s0 = score(x0);
      if (x0 + 1 <= hi && score(x0 + 1) > s0) {
        while (x0 + 1 <= hi) { double s1 = score(x0 + 1); if (s1 > s0) { s0 = s1; ++x0; } else break; }
      } else {
        while (x0 - 1 >= lo) { double s1 = score(x0 - 1); if (s1 > s0) { s0 = s1; --x0; } else break; }
      }
    }
    if (!keep(score(x0))) return 1.0;
    int a = x0, b = x0;
    while (a - 1 >= lo && keep(score(a - 1))) --a;
    while (b + 1 <= hi && keep(score(b + 1))) ++b;
    double kept = 0;
    for (int x = a; x <= b; ++x) { double l = lh(x); kept += std::exp(l); visit(x, l); }
    if (a == lo && b == hi) return 0.0;
    if (kept < 0.5) return std::max(0.0, 1.0 - kept);
    double out = 0;
    if (a > lo) out += tail(a - 1, lo, -1);
    if (b < hi) out += tail(b + 1, hi, +1);
    return out;
  }
};

// Lists the tables of one group given its row sums rho. Subtrees that are all
// in the tail add their joint mass to `coll`; the other tables go to out(T, lm)
// (lm = log joint mass, the key mass included).
struct Lister {
  const Problem& P;
  const std::vector<int>& cols;
  std::vector<int> S;   // S[jj] = sum of C over cols[jj..]
  double other = 0;     // chisq: min T of the other half; prob: log max P of the other half
  Neu coll;             // joint mass of the collapsed subtrees
  long long nodes = 0;
  std::vector<int> rho;
  double best = 0;
  Lister(const Problem& P_, const std::vector<int>& cols_) : P(P_), cols(cols_) {
    S.assign(cols.size() + 1, 0);
    for (int k = (int)cols.size() - 1; k >= 0; --k) S[k] = S[k + 1] + P.C[cols[k]];
  }

  // log of the max conditional probability of a table (branch and bound:
  // the mass of a node bounds every table below it).
  double maxlog() {
    best = -1e300;
    mcol(0, 0.0);
    return best;
  }
  void mcol(int jj, double lm) {
    if (jj + 1 == (int)cols.size()) { best = std::max(best, lm); return; }
    int pop = 0;
    for (int i = 0; i < P.r; ++i) pop += rho[i];
    mcell(jj, 0, P.C[cols[jj]], pop, lm);
  }
  void mcell(int jj, int i, int rem, int pop, double lm) {
    const int succ = rho[i];
    if (i == P.r - 1) { rho[i] -= rem; mcol(jj + 1, lm); rho[i] += rem; return; }
    Draw d(P.lf.data(), pop, succ, rem);
    for (int x = d.mode; x <= d.hi; ++x) {
      const double l = lm + d.lh(x);
      if (l <= best) break;
      rho[i] -= x; mcell(jj, i + 1, rem - x, pop - succ, l); rho[i] += x;
    }
    for (int x = d.mode - 1; x >= d.lo; --x) {
      const double l = lm + d.lh(x);
      if (l <= best) break;
      rho[i] -= x; mcell(jj, i + 1, rem - x, pop - succ, l); rho[i] += x;
    }
  }

  template <class Out>
  void col(int jj, double T, double lm, Out& out) {
    const int j = cols[jj];
    if (jj + 1 == (int)cols.size()) {
      for (int i = 0; i < P.r; ++i) T += P.g[i][j][rho[i]];
      out(T, lm);
      return;
    }
    double F = 0;
    if (P.chisq) for (int i = 0; i < P.r; ++i) F += P.f(i, rho[i], S[jj]);
    cell(jj, 0, P.C[j], S[jj], T, F, lm, out);
  }

  // F = chisq lower bound of the free cells (rows >= i of column jj use S[jj])
  template <class Out>
  void cell(int jj, int i, int rem, int pop, double T, double F, double lm, Out& out) {
    ++nodes;
    const int j = cols[jj];
    const int succ = rho[i];
    if (i == P.r - 1) {  // last row: forced, rem <= rho[i]
      rho[i] -= rem;
      col(jj + 1, T + P.g[i][j][rem], lm, out);
      rho[i] += rem;
      return;
    }
    Draw d(P.lf.data(), pop, succ, rem);
    if (d.lo == d.hi) {
      const int x = d.lo;
      rho[i] -= x;
      cell(jj, i + 1, rem - x, pop - succ, T + P.g[i][j][x],
           P.chisq ? F - P.f(i, succ, S[jj]) + P.f(i, succ - x, S[jj + 1]) : 0.0, lm, out);
      rho[i] += x;
      return;
    }
    auto visit = [&](int x, double l) {
      rho[i] -= x;
      cell(jj, i + 1, rem - x, pop - succ, T + P.g[i][j][x],
           P.chisq ? F - P.f(i, succ, S[jj]) + P.f(i, succ - x, S[jj + 1]) : 0.0, lm + l, out);
      rho[i] += x;
    };
    double outm;
    if (P.chisq) {
      const double Fi = F - P.f(i, succ, S[jj]);
      const double lim = P.lim - T - Fi - other;
      auto score = [&](int x) { return -(P.g[i][j][x] + P.f(i, succ - x, S[jj + 1])); };
      outm = d.run(score, [&](double s) { return -s < lim; }, visit, false);
    } else {
      const double lim = P.thr - lm - other;
      outm = d.run([&](int x) { return d.lh(x); }, [&](double s) { return s >= lim; }, visit, true);
    }
    if (outm > 0) coll.add(std::exp(lm) * outm);
  }
};

// Lists the keys a (row sums of the A columns).
struct KeyLister {
  const Problem& P;
  int SA, SB;
  Neu coll;
  std::vector<int> a;
  KeyLister(const Problem& P_, int SA_) : P(P_), SA(SA_), SB(P_.N - SA_), a(P_.r) {}
  double kb(int i, int x) const { return P.f(i, x, SA) + P.f(i, P.R[i] - x, SB); }
  template <class Out>
  void go(int i, int rem, int pop, double B, double lm, Out& out) {
    if (i == P.r - 1) { a[i] = rem; out(a, lm); return; }
    Draw d(P.lf.data(), pop, P.R[i], rem);
    auto visit = [&](int x, double l) {
      a[i] = x;
      go(i + 1, rem - x, pop - P.R[i], P.chisq ? B + kb(i, x) : 0.0, lm + l, out);
    };
    double outm;
    if (P.chisq) {
      const double lim = P.lim - B;
      outm = d.run([&](int x) { return -kb(i, x); }, [&](double s) { return -s < lim; }, visit, false);
    } else {
      const double lim = P.thr - lm;
      outm = d.run([&](int x) { return d.lh(x); }, [&](double s) { return s >= lim; }, visit, true);
    }
    if (outm > 0) coll.add(std::exp(lm) * outm);
  }
};

// Buffers of the radix sort (one set per thread).
struct SortBuf {
  std::vector<std::pair<double, double>> tmp;
  std::vector<std::uint32_t> q, q2, cnt;
};

// Sorts (T, p) pairs by T: radix sort (2 passes of 16 bits) on T scaled to
// 32 bits (a monotone map), then insertion sort to order equal keys exactly.
inline void sortT(std::vector<std::pair<double, double>>& v, SortBuf& sb) {
  const size_t n = v.size();
  if (n < 1024) {
    std::sort(v.begin(), v.end(), [](const std::pair<double, double>& x,
                                     const std::pair<double, double>& y) { return x.first < y.first; });
    return;
  }
  double lo = v[0].first, hi = v[0].first;
  for (auto& e : v) { lo = std::min(lo, e.first); hi = std::max(hi, e.first); }
  if (!(hi > lo)) return;
  const double sc = 4294967295.0 / (hi - lo) * (1 - 1e-12);
  auto& tmp = sb.tmp; auto& q = sb.q; auto& q2 = sb.q2; auto& cnt = sb.cnt;
  tmp.resize(n); q.resize(n); q2.resize(n); cnt.resize(1 << 16);
  for (size_t k = 0; k < n; ++k) q[k] = (std::uint32_t)((v[k].first - lo) * sc);
  for (int pass = 0; pass < 2; ++pass) {
    const int sh = 16 * pass;
    std::fill(cnt.begin(), cnt.end(), 0u);
    for (size_t k = 0; k < n; ++k) ++cnt[(q[k] >> sh) & 0xffff];
    std::uint32_t s = 0;
    for (auto& c : cnt) { std::uint32_t t = c; c = s; s += t; }
    for (size_t k = 0; k < n; ++k) {
      std::uint32_t d = cnt[(q[k] >> sh) & 0xffff]++;
      tmp[d] = v[k]; q2[d] = q[k];
    }
    v.swap(tmp); q.swap(q2);
  }
  for (size_t k = 1; k < n; ++k)  // keys in order up to equal scaled values
    if (v[k].first < v[k - 1].first) {
      auto e = v[k]; size_t m = k;
      while (m > 0 && v[m - 1].first > e.first) { v[m] = v[m - 1]; --m; }
      v[m] = e;
    }
}

// Work on the keys of one thread.
struct Worker {
  const Problem& P;
  int SA;
  Lister LA, LB;
  Neu sge, slt;
  long long leaves = 0;
  std::vector<std::pair<double, double>> B, Al;
  SortBuf sb;
  std::vector<double> cum, suf;
  Worker(const Problem& P_, int SA_) : P(P_), SA(SA_), LA(P_, P_.colsA), LB(P_, P_.colsB) {
    LA.rho.resize(P.r); LB.rho.resize(P.r);
  }
  void key(const std::vector<int>& a, double lpi) {
    // B list, collapsed with the lower bound of the A half
    B.clear();
    for (int i = 0; i < P.r; ++i) LB.rho[i] = P.R[i] - a[i];
    LB.other = 0.0;
    if (P.chisq) {
      for (int i = 0; i < P.r; ++i) LB.other += P.f(i, a[i], SA);
    } else {  // log max probability of each half; the key is in the tail if pi pAmax pBmax < P_obs
      LA.rho = a;
      const double lA = LA.maxlog(), lB = LB.maxlog();
      if (lpi + lA + lB < P.thr) { sge.add(std::exp(lpi)); return; }
      LB.other = lA;
    }
    LB.coll = Neu();
    auto pushB = [&](double T, double lm) { B.push_back({T, std::exp(lm - lpi)}); };
    LB.col(0, 0.0, lpi, pushB);
    const double pi = std::exp(lpi);
    const double binf = LB.coll.val() / pi;  // conditional mass of B in the tail for all A
    if (B.empty()) { sge.add(pi * binf); slt.add(pi * (1.0 - binf)); return; }
    sortT(B, sb);
    const size_t m = B.size();
    leaves += m;
    cum.assign(m + 1, 0.0); suf.assign(m + 1, 0.0);
    for (size_t k = 0; k < m; ++k) cum[k + 1] = cum[k] + B[k].second;
    suf[m] = binf;
    for (size_t k = m; k-- > 0;) suf[k] = suf[k + 1] + B[k].second;
    double pBmax = 0;
    for (auto& e : B) pBmax = std::max(pBmax, e.second);
    LA.other = P.chisq ? B[0].first : std::log(pBmax);
    LA.coll = Neu();
    double sl = 0, sg = 0;
    // A list, sorted, then merged with the B list: for T_A increasing, the
    // index of the first B with T_B >= lim - T_A decreases.
    Al.clear();
    auto visitA = [&](double T, double lm) { Al.push_back({T, std::exp(lm - lpi)}); };
    LA.rho = a;
    LA.col(0, 0.0, lpi, visitA);
    leaves += Al.size();
    sortT(Al, sb);
    size_t idx = m;
    for (auto& e : Al) {
      const double v = P.lim - e.first;
      while (idx > 0 && B[idx - 1].first >= v) --idx;
      sl += e.second * cum[idx]; sg += e.second * suf[idx];
    }
    sge.add(pi * sg + LA.coll.val()); slt.add(pi * sl);
  }
};

struct RunResult { double sge, slt; long long nodes; };

// threads: number of threads; maxsec > 0: throw std::runtime_error("time
// limit") when not all keys are done after maxsec seconds.
inline RunResult run(const Problem& P, int threads, double maxsec) {
  using clock = std::chrono::steady_clock;
  const auto t0 = clock::now();
  int SA = 0;
  for (int j : P.colsA) SA += P.C[j];
  KeyLister K(P, SA);
  std::vector<std::vector<int>> keys; std::vector<double> lpis;
  auto onkey = [&](const std::vector<int>& a, double lpi) { keys.push_back(a); lpis.push_back(lpi); };
  K.go(0, SA, P.N, 0.0, 0.0, onkey);
  if (threads > (int)keys.size()) threads = std::max<int>(1, (int)keys.size());
  std::atomic<size_t> next(0), done(0);
  std::atomic<bool> stop(false);
  std::vector<std::unique_ptr<Worker>> W;
  for (int t = 0; t < threads; ++t) W.emplace_back(new Worker(P, SA));
  auto work = [&](Worker* w) {
    for (;;) {
      if (stop) return;
      size_t k = next++;
      if (k >= keys.size()) return;
      w->key(keys[k], lpis[k]);
      ++done;
      if (maxsec > 0 && std::chrono::duration<double>(clock::now() - t0).count() > maxsec) stop = true;
    }
  };
  if (threads > 1) {
    std::vector<std::exception_ptr> err(threads);
    auto guarded = [&](int t) {
      try { work(W[t].get()); } catch (...) { err[t] = std::current_exception(); stop = true; }
    };
    std::vector<std::thread> th;
    for (int t = 1; t < threads; ++t) th.emplace_back(guarded, t);
    guarded(0);
    for (auto& x : th) x.join();
    for (auto& e : err) if (e) std::rethrow_exception(e);
  } else {
    work(W[0].get());
  }
  if (done.load() < keys.size()) throw std::runtime_error("time limit");
  Neu sge, slt; long long nodes = 0;
  sge.add(K.coll.val());
  for (auto& w : W) {
    sge.add(w->sge.s); sge.add(w->sge.c); slt.add(w->slt.s); slt.add(w->slt.c);
    nodes += w->LA.nodes + w->LB.nodes + w->leaves;
  }
  return {sge.val(), slt.val(), nodes};
}

// Rough log of the number of likely values of a cell.
inline double cellw(double var) { return std::log(1.0 + 8.0 * std::sqrt(var)); }

// Chooses the split by a rough cost model:
// log cost = log #keys + max(log #A tables per key, log #B tables per key).
// All splits for c <= 22; a greedy balanced split for c > 22.
inline double plan(const std::vector<int>& R, const std::vector<int>& C,
                   std::vector<int>& A, std::vector<int>& Bv) {
  const int r = (int)R.size(), c = (int)C.size();
  double N = 0; for (int v : R) N += v;
  const double den = N * N * std::max(N - 1, 1.0);
  std::vector<double> w(c);
  for (int j = 0; j < c; ++j) {
    std::vector<double> cw;
    for (int i = 0; i < r; ++i) cw.push_back(cellw(double(R[i]) * C[j] * (N - R[i]) * (N - C[j]) / den));
    std::sort(cw.begin(), cw.end());
    for (int i = 0; i + 1 < r; ++i) w[j] += cw[i];
  }
  std::vector<char> inA(c, 0);
  auto cost = [&]() {
    double sA = 0, sB = 0, mA = 0, mB = 0, NA = 0;
    for (int j = 0; j < c; ++j) {
      if (inA[j]) { sA += w[j]; mA = std::max(mA, w[j]); NA += C[j]; }
      else { sB += w[j]; mB = std::max(mB, w[j]); }
    }
    std::vector<double> kw;
    for (int i = 0; i < r; ++i) kw.push_back(cellw(double(R[i]) * NA * (N - R[i]) * (N - NA) / den));
    std::sort(kw.begin(), kw.end());
    double key = 0; for (int i = 0; i + 1 < r; ++i) key += kw[i];
    return key + std::max(sA - mA, sB - mB) + 0.01 * (sA - mA + sB - mB);
  };
  double best = 1e300;
  std::vector<char> bestA(c, 0);
  if (c <= 22) {
    const unsigned full = 1u << c;
    for (unsigned m = 1; m + 1 < full; ++m) {
      if (!(m & 1)) continue;  // symmetry: column 0 in A
      for (int j = 0; j < c; ++j) inA[j] = (char)(m >> j & 1);
      const double cs = cost();
      if (cs < best) { best = cs; bestA = inA; }
    }
  } else {  // greedy: widest columns first, each to the lighter group
    std::vector<int> ord(c);
    for (int j = 0; j < c; ++j) ord[j] = j;
    std::sort(ord.begin(), ord.end(), [&](int x, int y) { return w[x] > w[y]; });
    double sA = 0, sB = 0;
    for (int j : ord) {
      if (sA <= sB) { inA[j] = 1; sA += w[j]; } else { inA[j] = 0; sB += w[j]; }
    }
    best = cost(); bestA = inA;
  }
  A.clear(); Bv.clear();
  for (int j = 0; j < c; ++j) (bestA[j] ? A : Bv).push_back(j);
  // widest column last in each group (it is forced); B is the smaller list
  auto lastwide = [&](std::vector<int>& G) {
    auto it = std::max_element(G.begin(), G.end(), [&](int x, int y) { return w[x] < w[y]; });
    std::iter_swap(it, G.end() - 1);
  };
  lastwide(A); lastwide(Bv);
  double sA = 0, sB = 0;
  for (int j : A) sA += w[j];
  for (int j : Bv) sB += w[j];
  if (sA - w[A.back()] < sB - w[Bv.back()]) std::swap(A, Bv);
  return best;
}

inline void margins(const std::vector<std::vector<int>>& t, std::vector<int>& R, std::vector<int>& C) {
  R.assign(t.size(), 0); C.assign(t[0].size(), 0);
  for (size_t i = 0; i < t.size(); ++i)
    for (size_t j = 0; j < t[0].size(); ++j) { R[i] += t[i][j]; C[j] += t[i][j]; }
}

}  // namespace detail_rxc_old

// Exact conditional test of independence for an r x c table given both
// margins. stat: "prob" (Fisher-Freeman-Halton; statistic = -log P(x |
// margins)) or "chisq" (Pearson X^2). threads >= 1. max_seconds > 0: throw
// std::runtime_error("time limit") when the computation takes longer.
// Rows and columns with zero total are dropped; a table that then has fewer
// than 2 rows or columns gives p = 1.
inline TestResult table_rxc_old(const std::vector<std::vector<int>>& table,
                            const std::string& stat = "prob", int threads = 1,
                            double max_seconds = 0) {
  namespace d = detail_rxc_old;
  const std::string method = "rxc-mitm";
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

  // drop empty rows and columns
  std::vector<size_t> ri, cj;
  for (size_t i = 0; i < table.size(); ++i) {
    long long s = 0; for (int v : table[i]) s += v;
    if (s) ri.push_back(i);
  }
  for (size_t j = 0; j < c0; ++j) {
    long long s = 0; for (auto& row : table) s += row[j];
    if (s) cj.push_back(j);
  }
  const int r = (int)ri.size(), c = (int)cj.size();
  if (r < 2 || c < 2) return exact_result(0.0, 1.0, 0, method);
  std::vector<std::vector<int>> y(r, std::vector<int>(c)), yt(c, std::vector<int>(r));
  for (int a = 0; a < r; ++a)
    for (int b = 0; b < c; ++b) yt[b][a] = y[a][b] = table[ri[a]][cj[b]];

  // orientation: try both, keep the cheaper plan
  std::vector<int> R1, C1, R2, C2, A1, B1, A2, B2;
  d::margins(y, R1, C1); d::margins(yt, R2, C2);
  const double c1 = d::plan(R1, C1, A1, B1);
  const double c2 = d::plan(R2, C2, A2, B2);
  const bool tr = c2 < c1;
  const std::vector<std::vector<int>>& t = tr ? yt : y;

  d::Problem P;
  P.init(chisq, tr ? R2 : R1, tr ? C2 : C1);
  P.colsA = tr ? A2 : A1; P.colsB = tr ? B2 : B1;
  double Tobs = 0;
  for (int i = 0; i < P.r; ++i) for (int j = 0; j < P.c; ++j) Tobs += P.g[i][j][t[i][j]];
  const double tau = chisq ? 1e-8 * std::max(std::fabs(Tobs), 1.0) : 1e-7;
  P.lim = Tobs - tau;
  double lconst = -P.lf[P.N];
  for (int v : P.R) lconst += P.lf[v];
  for (int v : P.C) lconst += P.lf[v];
  P.thr = lconst - P.lim - 1e-9;  // margin against rounding of the chain masses
  const d::RunResult res = d::run(P, threads, max_seconds);
  const double statistic = chisq ? Tobs : Tobs - lconst;
  const double p = std::min(1.0, std::max(0.0, res.sge));
  return exact_result(statistic, p, res.nodes, method);
}

}  // namespace exactcounts
