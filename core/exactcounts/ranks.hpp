// Exact Mann-Whitney U / Wilcoxon rank-sum test with ties (header-only, C++17).
//
// Input: counts of each sample at each distinct value (values in increasing
// order). Given the column totals c_i, the counts x of sample 1 are
// multivariate hypergeometric (the permutation distribution with ties).
// W2 = 2 * rank sum of sample 1 = sum_i S_i x_i, S_i = 2 * midrank of value i
// (an integer). Two-sided p-value = min(1, 2 * smaller one-sided p-value),
// as SciPy and as R wilcox.test(exact = TRUE).
//
// Two methods:
// 1. At most kMaxListLevels levels: listing by meet in the middle. A
//    one-sided tail is the mass of {G(x) < lim}, G = sgn * W2 (linear), over
//    the 2 x k table (same groups and listing as table2k.hpp). The listing is
//    restricted to {log P(x) >= -Lgap}: the dropped mass is at most
//    prod(c_i + 1) exp(-Lgap), and Lgap is chosen so this bound is <= 1e-25.
//    Work grows fast with k.
// 2. More levels: dynamic programming over the levels with state (j, s) =
//    (number of sample-1 items so far, partial score sum), in true
//    probabilities (each level is a hypergeometric step). The states with a
//    known result are counted and removed; the states below tau are dropped
//    and their mass is counted: the error of each tail is at most the dropped
//    mass, made <= 1e-25. Work about N^3 for any k (N = total count), against
//    N^4 for the shift algorithm of R wilcox.test.
// The limit of 6 levels is measured (experiments/bench/review4, "choice").
//
// Limits (max_seconds, memory): the listing has half of the time and at most
// kMaxListPoints points of one group; when it stops, the dynamic programming
// has the time that is left. The dynamic programming keeps at most
// kMaxStates states; when it stops (time or memory), the states that are not
// decided give certified bounds: each tail is in [decided mass, decided mass
// + mass of the other states + dropped mass].
// The result names the method as the paper does: "mitm" or "dp".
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

constexpr int kMaxListLevels = 6;  // listing up to 6 levels, dynamic programming above
constexpr std::size_t kMaxListPoints = std::size_t(1) << 24;  // points of B (16 bytes + 8)
constexpr double kMaxStates = 2e8;  // states of one step of the dynamic programming (8 bytes;
                                    // two steps in memory: about 3 GB)

struct ListStop {};  // the listing reached its time limit or its memory budget

struct RankSum : Groups {
  LogFact lc;
  std::vector<double> S;          // integer scores (2 * midrank), same order as c
  double sgn = 1, Lcut = 0;       // G = sgn * W2; listing keeps -sum lchoose < Lcut
  const Deadline* dl = nullptr;   // throws ListStop when passed
  mutable std::int64_t ticks = 0;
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
    if (i == start[i]) {
      if ((++ticks & 4095) == 0) {
        check_interrupt();
        if (dl && dl->passed()) throw ListStop();
      }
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
    for (int r = std::max(0, n1 - CB); r <= std::min(CA, n1); ++r) {
      const int rb = n1 - r;
      const double pa = fP(a - 1, r), pb = fP(k - 1, rb), la = fL(a - 1, r), lb = fL(k - 1, rb);
      if (!(pa + pb < Lcut) || !(la + lb < lim)) continue;
      const double lA = lc(CA, r), lB = lc(CB, rb);
      B.clear();
      auto pushB = [&](double G, double C) {
        if (B.size() >= kMaxListPoints) throw ListStop();
        B.push_back({G, std::exp(C - lB)});
      };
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

struct Tails {
  double lower = 0, upper = 0;  // P(W2 <= w), P(W2 >= w)
  double drop = 0;              // bound on the error of each tail
  std::int64_t work = 0, states = 0;  // multiply-adds, states kept (diagnostic)
  // stopped (time or memory): the mass of the states not decided, which can
  // go to either tail; then lower <= P(W2 <= w) <= lower + rest + drop.
  bool stopped = false;
  double rest = 0;
  std::string why;
};

// One pass over the levels, in value order. Transition of level i from row
// j: x_i ~ hypergeometric (c_i items of the R items left, n1 - j to take),
// so the rows stay true probabilities. Two prunings:
// - decided states: if every completion of (j, s) gives W2 < w, or every one
//   gives W2 > w, the mass of the state is added to below or above, and the
//   state is removed. The sum of the r items left is between the sums of the
//   r smallest and of the r largest scores of the levels left. After the
//   last level, only the state with W2 = w is left.
// - negligible states: an entry at an end of a row or a transition with mass
//   < tau is dropped and its mass is added to drop (the descendants of a
//   dropped mass have the same total mass, so the error of each tail is
//   <= drop).
// c, T: totals and scores of the levels; w: observed statistic.
inline Tails dp_pass(const LogFact& lc, const std::vector<int>& c, const std::vector<std::int64_t>& T,
                     int n1, int N, std::int64_t w, double tau, const Deadline* dl = nullptr) {
  Tails res;
  double& drop = res.drop;
  std::int64_t& work = res.work;
  double below = 0, belowc = 0, above = 0, abovec = 0;
  std::vector<std::int64_t> G(N + 1, 0);  // G[m] = sum of the m smallest scores of the N items
  for (int i = 0, m = 0; i < (int)c.size(); ++i)
    for (int t = 0; t < c[i]; ++t, ++m) G[m + 1] = G[m] + T[i];
  Rows cur;
  cur.lo = {0};
  cur.v = {{1.0}};
  int R = N;
  struct Move {
    int r, x;
    double w;
  };
  std::vector<Move> mv;
  // a stop: the states of cur are not decided
  auto stop = [&](const char* why) {
    double rest = 0;
    for (const auto& row : cur.v)
      for (double e : row) rest += e;
    res.lower = std::min(1.0, below + belowc);
    res.upper = std::min(1.0, above + abovec);
    res.rest = rest * (1 + 1e-12);
    res.stopped = true;
    res.why = why;
    return res;
  };
  for (size_t i = 0; i < c.size(); ++i) {
    const int ci = c[i];
    const std::int64_t Ti = T[i];
    if (dl ? dl->passed() : (check_interrupt(), false)) return stop("time limit");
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
        const double px = std::exp(lc(ci, x) + lc(R - ci, need - x) - lden);
        if (px * mass < tau) {
          drop += px * mass;
          continue;
        }
        mv.push_back({r, x, px});
        jlo = std::min(jlo, j + x);
        jhi = std::max(jhi, j + x);
      }
    }
    Rows nx;
    if (mv.empty()) {  // every state is decided or dropped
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
    {
      double cells = 0;
      for (int t = 0; t < nr; ++t)
        if (hi[t] > nx.lo[t]) cells += double(hi[t] - nx.lo[t]);
      if (cells > kMaxStates) return stop("memory limit");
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
      if (dl ? dl->passed() : (check_interrupt(), false)) return stop("time limit");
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
    R -= ci;
    // prune the two ends of each row: decided states, then negligible ones
    for (int t = 0; t < nr; ++t) {
      auto& row = nx.v[t];
      size_t b = 0, e = row.size();
      const int left = n1 - (jlo + t);  // items still to take, from the R last ones
      const std::int64_t least = G[N - R + left] - G[N - R], most = G[N] - G[N - left];
      double lo = 0, up = 0;
      while (b < e && nx.lo[t] + (std::int64_t)b + most < w) lo += row[b++];
      while (e > b && nx.lo[t] + (std::int64_t)e - 1 + least > w) up += row[--e];
      add_comp(below, belowc, lo);
      add_comp(above, abovec, up);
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
      res.states += (std::int64_t)row.size();
    }
    cur = std::move(nx);
  }
  double equal = 0;  // the states left have W2 = w
  for (const auto& row : cur.v)
    for (double e : row) equal += e;
  res.lower = std::min(1.0, below + belowc + equal);
  res.upper = std::min(1.0, above + abovec + equal);
  return res;
}

// P(W2 <= w) and P(W2 >= w) by dynamic programming. c, T: totals and
// centered integer scores of the levels, in value order; w: centered statistic. Dropped mass <= 1e-25: tau = 1e-33 is enough up to
// about 1e8 dropped entries; if not, run again with a smaller tau.
inline Tails dp_tails(const std::vector<int>& c, const std::vector<std::int64_t>& T, int n1, int N,
                      std::int64_t w, const Deadline* dl = nullptr) {
  const LogFact lc(N);
  std::int64_t work = 0;
  for (double tau = 1e-33;; tau *= 1e-6) {
    Tails t = dp_pass(lc, c, T, n1, N, w, tau, dl);
    work += t.work;
    if (t.stopped || t.drop <= 1e-25 || tau < 1e-280) {
      t.work = work;
      return t;
    }
  }
}

// Listing method (meet in the middle over the 2 x k table): p-value of the
// given alternative.
inline double mitm_pvalue(const std::vector<int>& cs, const std::vector<double>& Ss, int n1, double W2,
                          double E2, int alt, std::int64_t& pts, const Deadline* dl = nullptr) {
  int N = 0;
  double lpts = 0;
  for (int v : cs) {
    N += v;
    lpts += std::log(v + 1.0);
  }
  const double Lgap = lpts + 25 * std::log(10.0);
  RankSum t(N);
  t.dl = dl;
  t.init(cs, Ss, n1, Lgap);
  if (alt != 0) return t.tail(W2, alt > 0, E2, pts);
  // one listing of the observed side gives both one-sided p-values
  const bool up = W2 >= E2;
  double m2 = 0;
  t.setSign(up ? -1 : 1);
  const double m1 = t.mass(up ? -W2 + 0.5 : W2 + 0.5, pts, &m2);  // P(obs side incl. W2), m2 excl.
  return std::min(1.0, 2 * std::min(m1, std::max(0.0, 1 - m2)));
}

// p-value of the alternative (alt: +1 greater, -1 less, 0 two-sided) from
// the two tails.
inline double tails_pvalue(const Tails& t, int alt) {
  if (alt > 0) return t.upper;
  if (alt < 0) return t.lower;
  return std::min(1.0, 2 * std::min(t.lower, t.upper));
}

// method: "auto" (by the number of levels), "dp" or "mitm" (to test each method).
// max_seconds: 0 or infinite for no limit.
inline TestResult rank_sum_impl(const std::vector<int>& x, const std::vector<int>& y,
                                const std::string& alternative, const std::string& method,
                                double max_seconds = 0) {
  namespace d = detail_ranks;
  if (alternative != "two-sided" && alternative != "greater" && alternative != "less")
    throw std::invalid_argument("alternative must be 'two-sided', 'greater' or 'less'");
  if (method != "auto" && method != "dp" && method != "mitm")
    throw std::invalid_argument("method must be 'auto', 'dp' or 'mitm'");
  check_max_seconds(max_seconds);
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
  if (c.size() <= 1) return exact_result(U1, 1.0, 0, "trivial");
  const int k = (int)c.size();
  const Deadline all(max_seconds);
  std::string why;
  if (method == "mitm" || (method == "auto" && k <= d::kMaxListLevels)) {
    // sort by total decreasing (better groups)
    std::vector<int> o(k);
    std::iota(o.begin(), o.end(), 0);
    std::stable_sort(o.begin(), o.end(), [&](int p, int q) { return c[p] > c[q]; });
    std::vector<int> cs;
    std::vector<double> Ss;
    for (int j : o) {
      cs.push_back(c[j]);
      Ss.push_back(S[j]);
    }
    std::int64_t pts = 0;
    const Deadline half(method == "mitm" ? max_seconds : 0.5 * max_seconds);
    try {
      const double pv = d::mitm_pvalue(cs, Ss, n1, W2, E2, alt, pts, half.active ? &half : nullptr);
      return exact_result(U1, pv, pts, "mitm");
    } catch (const d::ListStop&) {
      if (method == "mitm")
        throw TimeLimit("mann_whitney_test: method 'mitm' did not end within max_seconds or its "
                        "memory budget; use method = 'auto' or 'dp'");
      why = half.active && half.passed() ? "time limit of the listing; " : "memory limit of the listing; ";
    }
  }
  // scores centered at N + 1 keep the sums small
  std::vector<std::int64_t> T(k);
  for (int i = 0; i < k; ++i) T[i] = (std::int64_t)std::llround(S[i]) - (N + 1);
  const std::int64_t w = (std::int64_t)std::llround(W2) - (std::int64_t)(N + 1) * n1;
  const d::Tails t = d::dp_tails(c, T, n1, N, w, all.active ? &all : nullptr);
  if (!t.stopped) return exact_result(U1, d::tails_pvalue(t, alt), t.work, "dp");
  // certified bounds from the states that are decided
  d::Tails hi = t;
  hi.lower = std::min(1.0, t.lower + t.rest + t.drop);
  hi.upper = std::min(1.0, t.upper + t.rest + t.drop);
  return bounds_result(U1, d::tails_pvalue(t, alt), d::tails_pvalue(hi, alt), t.work, "dp", why + t.why);
}
}  // namespace detail_ranks

// Exact Mann-Whitney / Wilcoxon rank-sum test with ties. x[j], y[j] = counts
// of the two groups at the j-th distinct value (increasing order); a 2 x k
// table with ordered columns. alternative = "two-sided", "greater" (the first
// row stochastically greater: P(U >= U_obs)) or "less" (P(U <= U_obs)).
// statistic = U of the first row with mid-ranks (as scipy.stats.mannwhitneyu).
// max_seconds: see rank_sum_impl; when the time or the memory is not enough,
// the result has certified bounds (exact = false).
inline TestResult rank_sum_ties(const std::vector<int>& x, const std::vector<int>& y,
                                const std::string& alternative = "two-sided", double max_seconds = 0) {
  return detail_ranks::rank_sum_impl(x, y, alternative, "auto", max_seconds);
}

}  // namespace exactcounts
