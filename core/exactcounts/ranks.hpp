// Exact Mann-Whitney U / Wilcoxon rank-sum test with ties (header-only, C++17).
//
// Input: counts of each sample at each distinct value (values in increasing
// order). Given the column totals c_i, the counts x of sample 1 are
// multivariate hypergeometric (the permutation distribution with ties).
// W2 = 2 * rank sum of sample 1 = sum_i S_i x_i, S_i = 2 * midrank of value i
// (an integer). Two-sided p-value = min(1, 2 * smaller one-sided p-value),
// as SciPy and as R wilcox.test(exact = TRUE).
//
// Two methods; a cost model chooses one per case.
// 1. Listing (good for few levels): a one-sided tail is the mass of
//    {G(x) < lim}, G = sgn * W2 (linear), by meet in the middle over the
//    2 x k table (same groups and listing as table2k.hpp). The listing is
//    restricted to {log P(x) >= -Lgap}: the dropped mass is at most
//    prod(c_i + 1) exp(-Lgap), and Lgap is chosen so this bound is <= 1e-25.
//    Work grows fast with k.
// 2. DP (good for many levels): DP over the levels with state (j, s) =
//    (number of sample-1 items so far, partial score sum), in true
//    probabilities (each level is a hypergeometric step). Entries below
//    tau are dropped and their mass is counted: the error of each tail is
//    at most the dropped mass, made <= 1e-25. Meet in the middle: one DP
//    pass from the first level, one from the last, joined on j with prefix
//    sums over s. Work about N^3 for any k (N = total count), against N^4
//    for the shift algorithm of R wilcox.test.
// The cost model: estimated DP work (Gaussian model of the state set) and
// estimated listing steps (lattice points in a ball). The listing runs
// only when it looks cheaper, and it stops (then the DP runs) when it uses
// more steps than the DP time.
//
// The listing method is ported from prototypes/rank_ties/mwu.cpp.
#pragma once
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "result.hpp"
#include "table2k.hpp"

namespace exactcounts {
namespace detail_ranks {

using detail_table2k::add_comp;
using detail_table2k::at_or_inf;
using detail_table2k::Groups;
using detail_table2k::LogFact;

// Cost model (measured on one core): about 0.18 ns per unit of dp_cost and
// 20 to 80 ns per listing step (more for large k and N: sorts and searches).
// The step budget uses 150 ns per step, so that a stopped listing costs at
// most about half of the DP time.
constexpr double kNsPerDp = 0.18, kNsPerStep = 30, kNsPerStepMax = 150;

struct RankSum : Groups {
  LogFact lc;
  std::vector<double> S;          // integer scores (2 * midrank), same order as c
  double sgn = 1, Lcut = 0;       // G = sgn * W2; listing keeps -sum lchoose < Lcut
  mutable std::int64_t budget = INT64_MAX;  // calls of list() left; < 0: stopped
  std::vector<std::vector<double>> FL, FP;  // group minima of G and of -sum lchoose

  explicit RankSum(int N_) : lc(N_) {}

  void init(const std::vector<int>& cc, const std::vector<double>& SS, int n1_, double Lgap) {
    setup(cc, n1_);
    S = SS;
    Lcut = Lgap - lc(N, n1);  // log P >= -Lgap  <=>  -sum lchoose < Lgap - lchoose(N, n1)
    FP = greedy_min(neg_lchoose(lc));
  }
  void setSign(double s) {
    sgn = s;
    FL.assign(k, {});
    for (int i = 0; i < k; ++i) {  // greedy: fill smallest sgn*S first
      const int R = std::min(cap[i], n1);
      std::vector<int> ord;
      for (int j = start[i]; j <= i; ++j) ord.push_back(j);
      std::sort(ord.begin(), ord.end(), [&](int p, int q) { return sgn * S[p] < sgn * S[q]; });
      FL[i].resize(R + 1);
      FL[i][0] = 0;
      int r = 0;
      double cur = 0;
      for (int j : ord)
        for (int t = 0; t < c[j] && r < R; ++t) {
          cur += sgn * S[j];
          FL[i][++r] = cur;
        }
    }
  }
  double fP(int i, int r) const { return at_or_inf(FP, i, r); }
  double fL(int i, int r) const { return at_or_inf(FL, i, r); }

  // Points of the group ending at i with sum M, G < limG, -sum lchoose < limP:
  // out(G, sum lchoose).
  template <class Out>
  void list(int i, int M, double pG, double pC, double limG, double limP, Out& out) const {
    if (--budget < 0) return;
    if (i == start[i]) {
      if (M > c[i]) return;
      const double G = pG + sgn * S[i] * M, C = pC + lc(c[i], M);
      if (G < limG && -C < limP) out(G, C);
      return;
    }
    const int slo = std::max(0, M - cap[i - 1]), shi = std::min(c[i], M);
    if (slo > shi) return;
    auto phiP = [&](int s) { return -pC - lc(c[i], s) + fP(i - 1, M - s); };
    auto okL = [&](int s) { return pG + sgn * S[i] * s + fL(i - 1, M - s) < limG; };
    int s0 = (int)std::lround(double(M) * c[i] / cap[i]);
    s0 = std::min(shi, std::max(slo, s0));
    while (s0 + 1 <= shi && phiP(s0 + 1) < phiP(s0)) ++s0;
    while (s0 - 1 >= slo && phiP(s0 - 1) < phiP(s0)) --s0;
    for (int s = s0; s <= shi && phiP(s) < limP; ++s)
      if (okL(s)) list(i - 1, M - s, pG + sgn * S[i] * s, pC + lc(c[i], s), limG, limP, out);
    for (int s = s0 - 1; s >= slo && phiP(s) < limP; --s)
      if (okL(s)) list(i - 1, M - s, pG + sgn * S[i] * s, pC + lc(c[i], s), limG, limP, out);
  }

  // P(G < lim) restricted to the high-probability region. If m2 is given,
  // also P(G < lim - 1) in *m2.
  double mass(double lim, std::int64_t& points, double* m2 = nullptr) const {
    const int CA = cap[a - 1], CB = cap[k - 1];
    const double lN = lc(N, n1);
    std::vector<std::pair<double, double>> B;
    std::vector<double> cum;
    double total = 0, comp = 0, total2 = 0;
    for (int r = std::max(0, n1 - CB); r <= std::min(CA, n1) && budget >= 0; ++r) {
      const int rb = n1 - r;
      const double pa = fP(a - 1, r), pb = fP(k - 1, rb), la = fL(a - 1, r), lb = fL(k - 1, rb);
      if (!(pa + pb < Lcut) || !(la + lb < lim)) continue;
      const double lA = lc(CA, r), lB = lc(CB, rb);
      B.clear();
      auto pushB = [&](double G, double C) { B.push_back({G, std::exp(C - lB)}); };
      list(k - 1, rb, 0.0, 0.0, lim - la, Lcut - pa, pushB);
      if (B.empty()) continue;
      std::sort(B.begin(), B.end(), [](const auto& p, const auto& q) { return p.first < q.first; });
      cum.assign(B.size() + 1, 0.0);
      for (size_t j = 0; j < B.size(); ++j) cum[j + 1] = cum[j] + B[j].second;
      double sA = 0, sA2 = 0;
      std::int64_t nA = 0;
      auto visitA = [&](double G, double C) {
        ++nA;
        const double wA = std::exp(C - lA);
        const size_t idx = std::lower_bound(B.begin(), B.end(), lim - G,
                                            [](const auto& p, double x) { return p.first < x; }) -
                           B.begin();
        sA += wA * cum[idx];
        if (m2) {  // also {G < lim - 1}
          const size_t i2 = std::lower_bound(B.begin(), B.begin() + idx, lim - 1 - G,
                                             [](const auto& p, double x) { return p.first < x; }) -
                            B.begin();
          sA2 += wA * cum[i2];
        }
      };
      list(a - 1, r, 0.0, 0.0, lim - lb, Lcut - pb, visitA);
      points += nA + (std::int64_t)B.size();
      total2 += std::exp(lA + lB - lN) * sA2;
      add_comp(total, comp, std::exp(lA + lB - lN) * sA);
    }
    if (m2) *m2 = total2;
    return total + comp;
  }

  // P(W2 >= w) if upper, else P(W2 <= w); uses the complement when the tail
  // holds the mean.
  double tail(double w, bool upper, double mean, std::int64_t& points) {
    const bool cmp = upper ? (w <= mean) : (w >= mean);
    if (!cmp) {
      setSign(upper ? -1 : 1);
      return mass(upper ? -w + 0.5 : w + 0.5, points);
    }
    // complement: upper -> 1 - P(W2 <= w - 1); lower -> 1 - P(W2 >= w + 1)
    setSign(upper ? 1 : -1);
    const double m = mass(upper ? (w - 1) + 0.5 : -(w + 1) + 0.5, points);
    return std::max(0.0, 1.0 - m);
  }
};

// ---------------------------------------------------------------- DP method
// State after a run of levels: (j, s) = (number of sample-1 items in the
// run, sum of their scores). Row j holds P(J = j, S = lo[j] + t) at index t,
// under H0 (true probabilities, not scaled).
struct Rows {
  int j0 = 0;  // row r is j = j0 + r
  std::vector<std::int64_t> lo;
  std::vector<std::vector<double>> v;
};

// DP over the levels in the given order. Transition of level i from row j:
// x_i ~ hypergeometric (c_i items of the R items left, n1 - j to take), so
// the rows stay true probabilities. An entry or a transition with mass < tau
// is dropped and its mass is added to drop (the descendants of a dropped
// mass have the same total mass, so the error of any tail is <= drop).
inline Rows dp_pass(const LogFact& lc, const std::vector<int>& c, const std::vector<std::int64_t>& T,
                    int n1, int N, double tau, double& drop, std::int64_t& work) {
  Rows cur;
  cur.lo = {0};
  cur.v = {{1.0}};
  int R = N;
  struct Move {
    int r, x;
    double w;
  };
  std::vector<Move> mv;
  for (size_t i = 0; i < c.size(); ++i) {
    const int ci = c[i];
    const std::int64_t Ti = T[i];
    mv.clear();
    int jlo = INT_MAX, jhi = INT_MIN;
    for (int r = 0; r < (int)cur.v.size(); ++r) {
      const auto& row = cur.v[r];
      if (row.empty()) continue;
      const int j = cur.j0 + r, need = n1 - j;
      double mass = 0;
      for (double e : row) mass += e;
      const int xlo = std::max(0, need - (R - ci)), xhi = std::min(ci, need);
      const double lden = lc(R, need);
      for (int x = xlo; x <= xhi; ++x) {
        const double w = std::exp(lc(ci, x) + lc(R - ci, need - x) - lden);
        if (w * mass < tau) {
          drop += w * mass;
          continue;
        }
        mv.push_back({r, x, w});
        jlo = std::min(jlo, j + x);
        jhi = std::max(jhi, j + x);
      }
    }
    Rows nx;
    if (mv.empty()) {  // all mass dropped
      cur = nx;
      break;
    }
    nx.j0 = jlo;
    const int nr = jhi - jlo + 1;
    std::vector<std::int64_t> hi(nr, INT64_MIN);
    nx.lo.assign(nr, INT64_MAX);
    for (const Move& m : mv) {
      const int t = cur.j0 + m.r + m.x - jlo;
      const std::int64_t a = cur.lo[m.r] + Ti * m.x;
      nx.lo[t] = std::min(nx.lo[t], a);
      hi[t] = std::max(hi[t], a + (std::int64_t)cur.v[m.r].size());
    }
    nx.v.resize(nr);
    for (int t = 0; t < nr; ++t)
      if (hi[t] > nx.lo[t]) nx.v[t].assign(hi[t] - nx.lo[t], 0.0);
    // multiply-adds, target row by target row and in blocks of the row (the
    // block stays in the L1 cache)
    std::stable_sort(mv.begin(), mv.end(), [&](const Move& p, const Move& q) {
      return p.r + p.x < q.r + q.x;
    });
    constexpr std::int64_t BLK = 2048;
    for (size_t m0 = 0; m0 < mv.size();) {
      size_t m1 = m0;
      while (m1 < mv.size() && mv[m1].r + mv[m1].x == mv[m0].r + mv[m0].x) ++m1;
      const int t = cur.j0 + mv[m0].r + mv[m0].x - jlo;
      double* row = nx.v[t].data();
      const std::int64_t Lt = (std::int64_t)nx.v[t].size();
      for (std::int64_t b0 = 0; b0 < Lt; b0 += BLK) {
        const std::int64_t b1 = std::min(Lt, b0 + BLK);
        // two sources at a time on their common range: fewer loads and
        // stores of the target
        size_t q = m0;
        auto span = [&](const Move& m, std::int64_t& off, std::int64_t& u0, std::int64_t& u1) {
          off = cur.lo[m.r] + Ti * m.x - nx.lo[t];  // source index u -> row index off + u
          u0 = std::max<std::int64_t>(b0, off);
          u1 = std::min<std::int64_t>(b1, off + (std::int64_t)cur.v[m.r].size());
        };
        auto one = [&](const Move& m, std::int64_t off, std::int64_t u0, std::int64_t u1) {
          if (u0 >= u1) return;
          const double* sp = cur.v[m.r].data() + (u0 - off);
          double* dp = row + u0;
          const double w = m.w;
          for (std::int64_t u = 0; u < u1 - u0; ++u) dp[u] += w * sp[u];
          work += u1 - u0;
        };
        for (; q + 1 < m1; q += 2) {
          std::int64_t oa, a0, a1, ob, c0, c1;
          span(mv[q], oa, a0, a1);
          span(mv[q + 1], ob, c0, c1);
          const std::int64_t i0 = std::max(a0, c0), i1 = std::min(a1, c1);
          if (i0 >= i1) {
            one(mv[q], oa, a0, a1);
            one(mv[q + 1], ob, c0, c1);
            continue;
          }
          one(mv[q], oa, a0, i0);
          one(mv[q], oa, i1, a1);
          one(mv[q + 1], ob, c0, i0);
          one(mv[q + 1], ob, i1, c1);
          const double* pa = cur.v[mv[q].r].data() + (i0 - oa);
          const double* pb = cur.v[mv[q + 1].r].data() + (i0 - ob);
          double* dp = row + i0;
          const double wa = mv[q].w, wb = mv[q + 1].w;
          for (std::int64_t u = 0; u < i1 - i0; ++u) dp[u] += wa * pa[u] + wb * pb[u];
          work += 2 * (i1 - i0);
        }
        if (q < m1) {
          std::int64_t o, u0, u1;
          span(mv[q], o, u0, u1);
          one(mv[q], o, u0, u1);
        }
      }
      m0 = m1;
    }
    // trim the small entries at the two ends of each row
    for (int t = 0; t < nr; ++t) {
      auto& row = nx.v[t];
      size_t b = 0, e = row.size();
      while (b < e && row[b] < tau) drop += row[b++];
      while (e > b && row[e - 1] < tau) drop += row[--e];
      if (b == e) {
        std::vector<double>().swap(row);
        continue;
      }
      if (b > 0 || e < row.size()) {
        row.erase(row.begin() + e, row.end());
        row.erase(row.begin(), row.begin() + b);
        nx.lo[t] += (std::int64_t)b;
      }
    }
    cur = std::move(nx);
    R -= ci;
  }
  return cur;
}

// Estimated work (multiply-adds and row entries) of dp_pass over the levels
// [b, e) in the order given by step (+1 or -1). Gaussian model of the rows:
// P(J = j, S = s) >= tau on an ellipse with half-axes lam sd(J) and
// lam sd(S | J). Per level: (states before) x (values of x_i) for the
// transitions, plus the states after (allocation and trim).
inline double dp_cost(const std::vector<int>& c, const std::vector<std::int64_t>& T, int n1, int N,
                      int b, int e, int step) {
  const double lam = 12.5, pN = double(n1) / N, f = double(N - n1) / std::max(N - 1, 1);
  double C = 0, s1 = 0, s2 = 0, cost = 0;
  auto states = [&]() {  // states after a run of C items
    const double q = C / N, sdJ = std::sqrt(n1 * q * (1 - q) * f);
    double sdS = 0;
    if (C > 1) {
      const double m = s1 / C, V = std::max(0.0, s2 / C - m * m), j = pN * C;
      sdS = std::sqrt(std::max(0.0, j * (C - j) / (C - 1) * V));
    }
    return 3.1416 * (lam * sdJ + 1) * (lam * sdS + 1);
  };
  for (int i = (step > 0 ? b : e - 1); step > 0 ? i < e : i >= b; i += step) {
    const double R = N - C, sdX = std::sqrt(std::max(0.0, (n1 - pN * C) * (c[i] / R) * (1 - c[i] / R)));
    cost += states() * std::min(c[i] + 1.0, 2 * lam * sdX + 1);
    C += c[i];
    s1 += double(c[i]) * T[i];
    s2 += double(c[i]) * T[i] * double(T[i]);
    cost += states();
  }
  return cost;
}

struct Tails {
  double lower = 0, upper = 0;  // P(W2 <= w), P(W2 >= w)
  double drop = 0;              // bound on the error of each tail
  std::int64_t work = 0;
};

// P(W2 <= w) and P(W2 >= w) by meet in the middle on two DP passes: forward
// over the levels [0, a), backward over [a, k). With J = count in [0, a),
// the two runs are independent given J, so
//   P(W2 <= w) = sum_j sum_s F(j, s) P_B(S' <= w - s | J' = n1 - j)
//              = sum_j sum_s F(j, s) cumB_{n1-j}(w - s) / P(J = j).
// c, S in value order (S = integer scores).
inline Tails dp_tails(const std::vector<int>& c, const std::vector<double>& S, int n1, double w) {
  const int k = (int)c.size();
  int N = 0;
  for (int v : c) N += v;
  // centered scores keep the sums small
  std::vector<std::int64_t> T(k);
  for (int i = 0; i < k; ++i) T[i] = (std::int64_t)std::llround(S[i]) - (N + 1);
  const std::int64_t wt = (std::int64_t)std::llround(w) - (std::int64_t)(N + 1) * n1;
  // split: smallest estimated total work
  int a = 1;
  double best = 1e300;
  for (int t = 1; t < k; ++t) {
    const double cst = dp_cost(c, T, n1, N, 0, t, 1) + dp_cost(c, T, n1, N, t, k, -1);
    if (cst < best) {
      best = cst;
      a = t;
    }
  }
  LogFact lc(N);
  Tails res;
  std::vector<int> cA(c.begin(), c.begin() + a), cB(c.rbegin(), c.rend() - a);
  std::vector<std::int64_t> TA(T.begin(), T.begin() + a), TB(T.rbegin(), T.rend() - a);
  // Dropped mass <= 1e-25: tau = 1e-33 is enough up to about 1e8 dropped
  // entries; if not, run again with a smaller tau.
  Rows F, B;
  for (double tau = 1e-33;; tau *= 1e-6) {
    res.drop = 0;
    F = dp_pass(lc, cA, TA, n1, N, tau, res.drop, res.work);
    B = dp_pass(lc, cB, TB, n1, N, tau, res.drop, res.work);
    if (res.drop <= 1e-25 || tau < 1e-280) break;
  }
  int CA = 0;
  for (int v : cA) CA += v;
  const int CB = N - CA;
  const double lN = lc(N, n1);
  std::vector<double> cum, suf;
  double lo = 0, loc = 0, up = 0, upc = 0;
  for (int r = 0; r < (int)F.v.size(); ++r) {
    const auto& fr = F.v[r];
    const int j = F.j0 + r, rb = n1 - j - B.j0;
    if (fr.empty() || rb < 0 || rb >= (int)B.v.size() || B.v[rb].empty()) continue;
    const auto& br = B.v[rb];
    const std::int64_t Lb = (std::int64_t)br.size(), lb = B.lo[rb], lf = F.lo[r];
    cum.assign(Lb + 1, 0.0);
    suf.assign(Lb + 1, 0.0);
    for (std::int64_t u = 0; u < Lb; ++u) cum[u + 1] = cum[u] + br[u];
    for (std::int64_t u = Lb; u-- > 0;) suf[u] = suf[u + 1] + br[u];
    double sl = 0, su = 0;
    for (std::int64_t t = 0; t < (std::int64_t)fr.size(); ++t) {
      // s' <= wt - s  <=>  index u <= wt - s - lb
      const std::int64_t d = wt - (lf + t) - lb;
      sl += fr[t] * cum[std::clamp<std::int64_t>(d + 1, 0, Lb)];
      su += fr[t] * suf[std::clamp<std::int64_t>(d, 0, Lb)];
    }
    res.work += (std::int64_t)fr.size() + Lb;
    const double ih = std::exp(lN - lc(CA, j) - lc(CB, n1 - j));
    add_comp(lo, loc, sl * ih);
    add_comp(up, upc, su * ih);
  }
  res.lower = std::min(1.0, lo + loc);
  res.upper = std::min(1.0, up + upc);
  return res;
}

// Estimated listing steps of the listing method: in each group of
// columns, the lattice points in the ball {log P >= -Lgap} of a Gaussian
// model with sd(x_i) from the hypergeometric law. It is high by a factor
// 2 to 20 (measured): the ball is cut by 0 <= x_i <= c_i.
inline double mitm_steps(const std::vector<int>& cs, int n1) {
  const int k = (int)cs.size();
  int N = 0;
  for (int v : cs) N += v;
  const double f = double(n1) * (N - n1) / (double(N) * N);
  std::vector<double> sd(k);
  double lgap = 25 * std::log(10.0), lpmax = -(k - 1) / 2.0 * std::log(2 * 3.141592653589793);
  for (int i = 0; i < k; ++i) {
    sd[i] = std::sqrt(std::max(1e-12, f * cs[i] * double(N - cs[i]) / std::max(N - 1, 1)));
    lgap += std::log(cs[i] + 1.0);
    if (i < k - 1) lpmax -= std::log(sd[i]);
  }
  const double r = std::sqrt(std::max(1.0, 2 * (lgap + lpmax)));
  const int a = (k + 1) / 2;
  double tot = 0;
  for (int g = 0; g < 2; ++g) {
    const int b = g ? a : 0, e = g ? k : a, m = e - b;
    double lv = m / 2.0 * std::log(3.141592653589793) - std::lgamma(m / 2.0 + 1) + m * std::log(r);
    for (int i = b; i < e; ++i) lv += std::log(sd[i]);
    tot += std::exp(std::min(lv, 700.0));
  }
  return tot;
}

// Listing method (meet in the middle over the 2 x k table) for the p-value
// of the given alternative. Stops after `budget` listing steps: then
// returns false.
inline bool mitm_pvalue(const std::vector<int>& cs, const std::vector<double>& Ss, int n1, double W2,
                        double E2, int alt, std::int64_t budget, double& pv, std::int64_t& pts,
                        std::int64_t* steps = nullptr) {
  int N = 0;
  double lpts = 0;
  for (int v : cs) {
    N += v;
    lpts += std::log(v + 1.0);
  }
  const double Lgap = lpts + 25 * std::log(10.0);
  RankSum t(N);
  t.init(cs, Ss, n1, Lgap);
  t.budget = budget;
  if (alt > 0) {
    pv = t.tail(W2, true, E2, pts);
  } else if (alt < 0) {
    pv = t.tail(W2, false, E2, pts);
  } else {
    // one listing of the observed side gives both one-sided p-values
    const bool up = W2 >= E2;
    double m2 = 0;
    t.setSign(up ? -1 : 1);
    const double m1 = t.mass(up ? -W2 + 0.5 : W2 + 0.5, pts, &m2);  // P(obs side incl. W2), m2 excl.
    pv = std::min(1.0, 2 * std::min(m1, std::max(0.0, 1 - m2)));
  }
  if (steps) *steps = budget - t.budget;
  return t.budget >= 0;
}

// p-value of the alternative (alt: +1 greater, -1 less, 0 two-sided) from
// the two tails.
inline double tails_pvalue(const Tails& t, int alt) {
  if (alt > 0) return t.upper;
  if (alt < 0) return t.lower;
  return std::min(1.0, 2 * std::min(t.lower, t.upper));
}

// method: "auto" (cost model), "dp" or "mitm" (to test each method).
inline TestResult rank_sum_impl(const std::vector<int>& x, const std::vector<int>& y,
                                const std::string& alternative, const std::string& method) {
  namespace d = detail_ranks;
  if (alternative != "two-sided" && alternative != "greater" && alternative != "less")
    throw std::invalid_argument("alternative must be \"two-sided\", \"greater\" or \"less\"");
  if (method != "auto" && method != "dp" && method != "mitm")
    throw std::invalid_argument("method must be \"auto\", \"dp\" or \"mitm\"");
  const int alt = alternative == "greater" ? 1 : alternative == "less" ? -1 : 0;
  detail_table2k::check_counts(x, y);
  // midrank scores in value order, drop empty columns
  std::vector<int> c, xs;
  std::vector<double> S;
  int n1 = 0, N = 0;
  for (size_t j = 0; j < x.size(); ++j) {
    const int t = x[j] + y[j];
    if (!t) continue;
    S.push_back(2.0 * N + t + 1);  // 2 * midrank
    c.push_back(t);
    xs.push_back(x[j]);
    n1 += x[j];
    N += t;
  }
  double W2 = 0;
  for (size_t j = 0; j < c.size(); ++j) W2 += S[j] * xs[j];
  const double U1 = W2 / 2 - n1 * (n1 + 1) / 2.0, E2 = double(n1) * (N + 1);
  if (c.size() <= 1) return exact_result(U1, 1.0, 0, "mitm-ranksum");
  // DP work estimate (centered scores)
  const int k = (int)c.size();
  std::vector<std::int64_t> T(k);
  for (int i = 0; i < k; ++i) T[i] = (std::int64_t)std::llround(S[i]) - (N + 1);
  double dpc = 1e300;
  for (int t = 1; t < k; ++t)
    dpc = std::min(dpc, d::dp_cost(c, T, n1, N, 0, t, 1) + d::dp_cost(c, T, n1, N, t, k, -1));
  if (method != "dp") {
    // listing method: sort by total decreasing (better groups)
    std::vector<int> o(c.size());
    std::iota(o.begin(), o.end(), 0);
    std::stable_sort(o.begin(), o.end(), [&](int p, int q) { return c[p] > c[q]; });
    std::vector<int> cs;
    std::vector<double> Ss;
    for (int j : o) {
      cs.push_back(c[j]);
      Ss.push_back(S[j]);
    }
    // Use the listing when its estimated time (high by 2 to 20) is at most
    // 4 times the DP time; stop it when it costs more than the DP would.
    const double tdp = d::kNsPerDp * dpc;
    const bool try_list = method == "mitm" || 0.5 * d::kNsPerStep * d::mitm_steps(cs, n1) <= 4 * tdp;
    const std::int64_t budget =
        method == "mitm" ? INT64_MAX : (std::int64_t)std::min(9e18, 1e5 + tdp / d::kNsPerStepMax);
    double pv = 1;
    std::int64_t pts = 0;
    if (try_list && (d::mitm_pvalue(cs, Ss, n1, W2, E2, alt, budget, pv, pts) || method == "mitm"))
      return exact_result(U1, pv, pts, "mitm-ranksum");
  }
  const d::Tails t = d::dp_tails(c, S, n1, W2);
  return exact_result(U1, d::tails_pvalue(t, alt), t.work, "dp-ranksum");
}
}  // namespace detail_ranks

// Exact Mann-Whitney / Wilcoxon rank-sum test with ties. x[j], y[j] = counts
// of sample 1 and sample 2 at the j-th distinct value (increasing order).
// alternative = "two-sided", "greater" (sample 1 stochastically greater:
// P(U >= U_obs)) or "less" (P(U <= U_obs)). statistic = U of sample 1 with
// mid-ranks (as scipy.stats.mannwhitneyu).
inline TestResult rank_sum_ties(const std::vector<int>& x, const std::vector<int>& y,
                                const std::string& alternative = "two-sided") {
  return detail_ranks::rank_sum_impl(x, y, alternative, "auto");
}

}  // namespace exactcounts
