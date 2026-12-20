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
//    mass. tau = 1e-25 / D, with D a bound on the number of dropped steps and
//    states, so the dropped mass is at most 1e-25 after one pass. Work
//    O(N^3 log N) for any k (N = total count), against N^4 for the shift
//    algorithm of R wilcox.test.
// The limit of 6 levels is measured (benchmarks/implementation_choices, "choice").
//
// Limits (max_seconds, max_memory_gb, default 1 GB): the listing has half of
// the time and at most max_memory_gb / 24 bytes points of one group; when it
// stops, the dynamic programming has the time that is left. The dynamic
// programming keeps at most max_memory_gb / 16 bytes states in each of the two
// steps that are in memory together; when it stops (time or memory), the states
// that are not decided give certified bounds: each tail is in [decided mass,
// decided mass + mass of the other states + dropped mass].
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
constexpr double kDefaultMemoryGb = 1.0;  // max_memory_gb of mann_whitney_test

// Points of one group that the listing keeps within max_memory_gb (16 bytes + 8 each).
inline std::size_t list_max_points(double max_memory_gb) {
  if (std::isinf(max_memory_gb)) return SIZE_MAX;
  return (std::size_t)std::max(1.0, max_memory_gb * 1e9 / 24);
}
// States of the dynamic programming within max_memory_gb: the two steps in memory together,
// 8 bytes each (half of the budget for each step).
inline double dp_max_cells(double max_memory_gb) {
  return std::isinf(max_memory_gb) ? INFINITY : max_memory_gb * 1e9 / 8;
}

struct ListStop {};  // the listing reached its time limit or its memory budget

struct RankSum : Groups {
  LogFact lc;
  std::vector<double> S;          // integer scores (2 * midrank), same order as c
  double sgn = 1, Lcut = 0;       // G = sgn * W2; listing keeps -sum lchoose < Lcut
  const Deadline* dl = nullptr;   // throws ListStop when passed
  std::size_t max_points = SIZE_MAX;  // points of one group (memory budget): throws ListStop
  mutable std::int64_t ticks = 0;
  std::vector<std::vector<double>> FL, FP;  // group minima of G and of -sum lchoose
  // E[j][s] = C(c_j, s) q^s (1 - q)^(c_j - s), q = n1 / N (binomial, <= 1):
  // P(x) = prod_j E[j][x_j] / K, K = C(N, n1) q^n1 (1 - q)^(N - n1)
  std::vector<std::vector<double>> E;
  double lK = 0;

  explicit RankSum(int N_) : lc(N_) {}

  void init(const std::vector<int>& cc, const std::vector<double>& SS, int n1_, double Lgap) {
    setup(cc, n1_);
    S = SS;
    Lcut = Lgap - lc(N, n1);  // log P >= -Lgap  <=>  -sum lchoose < Lgap - lchoose(N, n1)
    FP = greedy_min(neg_lchoose(lc));
    const double lq = std::log(double(n1) / N), lq1 = std::log(double(N - n1) / N);
    E.assign(k, {});
    for (int j = 0; j < k; ++j)
      for (int s = 0; s <= c[j]; ++s) E[j].push_back(std::exp(lc(c[j], s) + s * lq + (c[j] - s) * lq1));
    lK = lc(N, n1) + n1 * lq + (N - n1) * lq1;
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
  // out(G, sum lchoose, prod E).
  template <class Out>
  void list(int i, int M, double pG, double pC, double pW, double limG, double limP, Out& out) const {
    if (i == start[i]) {
      if ((++ticks & 4095) == 0) {
        check_interrupt();
        if (dl && dl->passed()) throw ListStop();
      }
      if (M > c[i]) return;
      const double G = pG + sgn * S[i] * M, C = pC + lc(c[i], M);
      if (G < limG && -C < limP) out(G, C, pW * E[i][M]);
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
    auto next = [&](int s) {
      list(i - 1, M - s, pG + sgn * S[i] * s, pC + lc(c[i], s), pW * E[i][s], limG, limP, out);
    };
    for (int s = s0; s <= shi && phiP(s) < limP; ++s)
      if (okL(s)) next(s);
    for (int s = s0 - 1; s >= slo && phiP(s) < limP; --s)
      if (okL(s)) next(s);
  }

  // P(G < lim) restricted to the high-probability region. If m2 is given,
  // also P(G < lim - 1) in *m2.
  double mass(double lim, std::int64_t& points, double* m2 = nullptr) const {
    const int CA = cap[a - 1], CB = cap[k - 1];
    std::vector<std::pair<double, double>> B;
    std::vector<double> g, cum;
    std::vector<int> bk;
    double total = 0, comp = 0, total2 = 0;
    for (int r = std::max(0, n1 - CB); r <= std::min(CA, n1); ++r) {
      const int rb = n1 - r;
      const double pa = fP(a - 1, r), pb = fP(k - 1, rb), la = fL(a - 1, r), lb = fL(k - 1, rb);
      if (!(pa + pb < Lcut) || !(la + lb < lim)) continue;
      B.clear();
      auto pushB = [&](double G, double, double W) {
        if (B.size() >= max_points) throw ListStop();
        B.push_back({G, W});
      };
      list(k - 1, rb, 0.0, 0.0, 1.0, lim - la, Lcut - pa, pushB);
      if (B.empty()) continue;
      const std::int64_t nB = (std::int64_t)B.size();
      std::sort(B.begin(), B.end(), [](const auto& p, const auto& q) { return p.first < q.first; });
      // G is an integer: one entry per value of G (g, cum), and a table of
      // buckets of width wb over the values: P(G_B < v) without a search
      // over all of B
      g.clear();
      cum.assign(1, 0.0);
      for (const auto& p : B) {
        if (g.empty() || p.first != g.back()) {
          g.push_back(p.first);
          cum.push_back(cum.back());
        }
        cum.back() += p.second;
      }
      const double g0 = g.front();
      const std::int64_t nG = (std::int64_t)g.size(), wb = (std::int64_t)(g.back() - g0) / nG + 1;
      bk.assign((std::size_t)nG + 1, 0);
      for (std::int64_t b = 1, i = 0; b <= nG; ++b) {  // bk[b] = first entry with g >= g0 + b wb
        while (i < nG && g[i] < g0 + double(b * wb)) ++i;
        bk[b] = (int)i;
      }
      double sA = 0, sA2 = 0;
      std::int64_t nA = 0;
      auto visitA = [&](double G, double, double wA) {
        ++nA;
        const double v = lim - G + 0.5;  // an integer: the first entry with g >= v
        std::int64_t idx;
        if (v <= g0) {
          idx = 0;
        } else if (v > g.back()) {
          idx = nG;
        } else {
          const std::int64_t b = (std::int64_t)(v - g0) / wb;
          idx = bk[b];
          while (g[idx] < v) ++idx;
        }
        sA += wA * cum[idx];
        if (m2)  // also {G < lim - 1}: one value of G less
          sA2 += wA * cum[idx > 0 && g[idx - 1] == v - 1 ? idx - 1 : idx];
      };
      list(a - 1, r, 0.0, 0.0, 1.0, lim - lb, Lcut - pb, visitA);
      points += nA + nB;
      total2 += sA2;
      add_comp(total, comp, sA);
    }
    if (m2) *m2 = total2 * std::exp(-lK);
    return (total + comp) * std::exp(-lK);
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
// run, sum of their scores). Row r (j = j0 + r) holds P(J = j, S = lo[r] + t)
// at index t, under H0 (true probabilities, not scaled). All the rows are in
// one buffer: row r is buf[b[r]] .. buf[e[r] - 1].
struct Rows {
  int j0 = 0;
  std::vector<std::int64_t> lo;
  std::vector<std::size_t> b, e;
  std::vector<double> buf;
  int rows() const { return (int)lo.size(); }
  std::int64_t len(int r) const { return (std::int64_t)(e[r] - b[r]); }
  double* row(int r) { return buf.data() + b[r]; }
  const double* row(int r) const { return buf.data() + b[r]; }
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

// Sum of a row: 8 partial sums (no chain of dependent additions).
inline double row_sum(const double* v, std::int64_t n) {
  double p[8] = {0, 0, 0, 0, 0, 0, 0, 0};
  const std::int64_t n8 = n - n % 8;
  for (std::int64_t u = 0; u < n8; u += 8)
    for (int z = 0; z < 8; ++z) p[z] += v[u + z];
  double s = ((p[0] + p[1]) + (p[2] + p[3])) + ((p[4] + p[5]) + (p[6] + p[7]));
  for (std::int64_t u = n8; u < n; ++u) s += v[u];
  return s;
}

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
                     int n1, int N, std::int64_t w, double tau, const Deadline* dl = nullptr,
                     double max_cells = dp_max_cells(kDefaultMemoryGb)) {
  Tails res;
  double& drop = res.drop;
  std::int64_t& work = res.work;
  double below = 0, belowc = 0, above = 0, abovec = 0;
  std::vector<std::int64_t> G(N + 1, 0);  // G[m] = sum of the m smallest scores of the N items
  for (int i = 0, m = 0; i < (int)c.size(); ++i)
    for (int t = 0; t < c[i]; ++t, ++m) G[m + 1] = G[m] + T[i];
  Rows cur, nx;  // the two buffers are used again at each level
  cur.lo = {0};
  cur.b = {0};
  cur.e = {1};
  cur.buf = {1.0};
  int R = N;
  struct Move {
    int r, x;
    double w;
  };
  std::vector<Move> mv;
  // a stop: the states of cur are not decided
  auto stop = [&](const char* why) {
    double rest = 0;
    for (int r = 0; r < cur.rows(); ++r) rest += row_sum(cur.row(r), cur.len(r));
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
    for (int r = 0; r < cur.rows(); ++r) {
      if (!cur.len(r)) continue;
      const int j = cur.j0 + r, need = n1 - j;
      const double mass = row_sum(cur.row(r), cur.len(r));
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
    if (mv.empty()) {  // every state is decided or dropped
      cur.lo.clear();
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
      hi[t] = std::max(hi[t], a + cur.len(m.r));
    }
    {
      double cells = 0;
      for (int t = 0; t < nr; ++t)
        if (hi[t] > nx.lo[t]) cells += double(hi[t] - nx.lo[t]);
      // the two steps are in memory together: each one has half of the budget
      if (cells > max_cells / 2) return stop("memory limit (max_memory_gb)");
    }
    nx.b.resize(nr);
    nx.e.resize(nr);
    std::size_t tot = 0;
    for (int t = 0; t < nr; ++t) {
      nx.b[t] = tot;
      if (hi[t] > nx.lo[t]) tot += (std::size_t)(hi[t] - nx.lo[t]);
      nx.e[t] = tot;
    }
    if (tot > nx.buf.capacity()) {
      // A freed buffer can stay in the memory of the process (macOS), so the
      // buffers grow by doubling up to 64 MB, and then take their half of the
      // budget at once. Only the cells that are written use physical memory.
      constexpr double kSmall = 8e6;  // cells
      double want = std::max((double)tot, 2.0 * (double)nx.buf.capacity());
      if (want > kSmall && std::isfinite(max_cells)) want = std::max((double)tot, max_cells / 2);
      std::vector<double>().swap(nx.buf);
      nx.buf.reserve((std::size_t)want);
    }
    nx.buf.assign(tot, 0.0);
    // multiply-adds, target row by target row, in blocks of sigma = s - Ti j
    // (j: row). A move keeps sigma: in one block, all the target rows read
    // the same part of the source rows, which stays in the cache.
    std::stable_sort(mv.begin(), mv.end(), [&](const Move& p, const Move& q) {
      return p.r + p.x < q.r + q.x;
    });
    std::int64_t smin = INT64_MAX, smax = INT64_MIN;  // range of sigma
    for (int t = 0; t < nr; ++t)
      if (nx.len(t)) {
        smin = std::min(smin, nx.lo[t] - Ti * (jlo + t));
        smax = std::max(smax, nx.lo[t] - Ti * (jlo + t) + nx.len(t));
      }
    constexpr std::int64_t BLK = 4096;
    for (std::int64_t S0 = smin; S0 < smax; S0 += BLK) {
      if (dl ? dl->passed() : (check_interrupt(), false)) return stop("time limit");
      for (size_t m0 = 0, m1; m0 < mv.size(); m0 = m1) {
        m1 = m0;
        while (m1 < mv.size() && mv[m1].r + mv[m1].x == mv[m0].r + mv[m0].x) ++m1;
        const int t = cur.j0 + mv[m0].r + mv[m0].x - jlo;
        double* row = nx.row(t);
        const std::int64_t sg = nx.lo[t] - Ti * (jlo + t);  // sigma of index 0 of the row
        const std::int64_t b0 = std::max<std::int64_t>(0, S0 - sg);
        const std::int64_t b1 = std::min(nx.len(t), S0 + BLK - sg);
        if (b0 >= b1) continue;
        // two sources at a time on their common range: fewer loads and
        // stores of the target
        size_t q = m0;
        auto span = [&](const Move& m, std::int64_t& off, std::int64_t& u0, std::int64_t& u1) {
          off = cur.lo[m.r] + Ti * m.x - nx.lo[t];  // source index u -> row index off + u
          u0 = std::max<std::int64_t>(b0, off);
          u1 = std::min(b1, off + cur.len(m.r));
        };
        auto one = [&](const Move& m, std::int64_t off, std::int64_t u0, std::int64_t u1) {
          if (u0 >= u1) return;
          const double* sp = cur.row(m.r) + (u0 - off);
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
          const double* pa = cur.row(mv[q].r) + (i0 - oa);
          const double* pb = cur.row(mv[q + 1].r) + (i0 - ob);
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
    }
    R -= ci;
    // prune the two ends of each row: decided states, then negligible ones
    for (int t = 0; t < nr; ++t) {
      const double* row = nx.row(t);
      std::int64_t b = 0, e = nx.len(t);
      const int left = n1 - (jlo + t);  // items still to take, from the R last ones
      const std::int64_t least = G[N - R + left] - G[N - R], most = G[N] - G[N - left];
      double lo = 0, up = 0;
      while (b < e && nx.lo[t] + b + most < w) lo += row[b++];
      while (e > b && nx.lo[t] + e - 1 + least > w) up += row[--e];
      add_comp(below, belowc, lo);
      add_comp(above, abovec, up);
      while (b < e && row[b] < tau) drop += row[b++];
      while (e > b && row[e - 1] < tau) drop += row[--e];
      nx.e[t] = nx.b[t] + e;
      nx.b[t] += b;
      nx.lo[t] += b;
      res.states += e - b;
    }
    std::swap(cur, nx);
  }
  double equal = 0;  // the states left have W2 = w
  for (int r = 0; r < cur.rows(); ++r) equal += row_sum(cur.row(r), cur.len(r));
  res.lower = std::min(1.0, below + belowc + equal);
  res.upper = std::min(1.0, above + abovec + equal);
  return res;
}

// P(W2 <= w) and P(W2 >= w) by dynamic programming, with an error of at most
// 1e-25 for each tail. c, T: totals and centered integer scores of the
// levels, in value order; w: centered statistic.
// A pass drops steps and end entries of probability below tau, and each one
// at most once. At each level there are at most (n1 + 1)(c_i + 1) steps and
// (n1 + 1)(2 n1 N + 1) entries (the scores of j items have a sum in an
// interval of at most 2jN + 1 integers). So there are at most D drops, and
// tau = 1e-25 / D makes the dropped mass at most 1e-25 in one pass. Since
// log(1/tau) = log(1e25) + O(log N), the pass costs O(N^3 log N) (paper,
// Proposition prop:rankdp). The loop runs a second pass only if a rounding
// error puts the dropped mass above 1e-25.
inline double dp_tau(const std::vector<int>& c, int n1, int N) {
  const double levels = (double)c.size(), rows = n1 + 1.0;
  const double D = levels * rows * (2.0 * n1 * N + 1) + rows * (N + levels);
  return 1e-25 / D;
}

inline Tails dp_tails(const std::vector<int>& c, const std::vector<std::int64_t>& T, int n1, int N,
                      std::int64_t w, const Deadline* dl = nullptr,
                      double max_cells = dp_max_cells(kDefaultMemoryGb)) {
  const LogFact lc(N);
  std::int64_t work = 0;
  for (double tau = dp_tau(c, n1, N);; tau *= 1e-6) {
    Tails t = dp_pass(lc, c, T, n1, N, w, tau, dl, max_cells);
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
                          double E2, int alt, std::int64_t& pts, const Deadline* dl = nullptr,
                          std::size_t max_points = list_max_points(kDefaultMemoryGb)) {
  int N = 0;
  double lpts = 0;
  for (int v : cs) {
    N += v;
    lpts += std::log(v + 1.0);
  }
  const double Lgap = lpts + 25 * std::log(10.0);
  RankSum t(N);
  t.dl = dl;
  t.max_points = max_points;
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
// max_seconds: 0 or infinite for no limit. max_memory_gb: memory budget of
// the listing and of the dynamic programming, in GB (infinite: no limit).
inline TestResult rank_sum_impl(const std::vector<int>& x, const std::vector<int>& y,
                                const std::string& alternative, const std::string& method,
                                double max_seconds = 0, double max_memory_gb = kDefaultMemoryGb) {
  namespace d = detail_ranks;
  if (alternative != "two-sided" && alternative != "greater" && alternative != "less")
    throw std::invalid_argument("alternative must be 'two-sided', 'greater' or 'less'");
  if (method != "auto" && method != "dp" && method != "mitm")
    throw std::invalid_argument("method must be 'auto', 'dp' or 'mitm'");
  check_max_seconds(max_seconds);
  if (!(max_memory_gb > 0)) throw std::invalid_argument("max_memory_gb must be > 0 (infinite: no limit)");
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
      const double pv = d::mitm_pvalue(cs, Ss, n1, W2, E2, alt, pts, half.active ? &half : nullptr,
                                       d::list_max_points(max_memory_gb));
      return exact_result(U1, pv, pts, "mitm");
    } catch (const d::ListStop&) {
      if (method == "mitm")
        throw TimeLimit("mann_whitney_test: method 'mitm' did not end within max_seconds or "
                        "max_memory_gb; use method = 'auto' or 'dp'");
      why = half.active && half.passed() ? "time limit of the listing; " : "memory limit of the listing (max_memory_gb); ";
    }
  }
  // scores centered at N + 1 keep the sums small
  std::vector<std::int64_t> T(k);
  for (int i = 0; i < k; ++i) T[i] = (std::int64_t)std::llround(S[i]) - (N + 1);
  const std::int64_t w = (std::int64_t)std::llround(W2) - (std::int64_t)(N + 1) * n1;
  const d::Tails t = d::dp_tails(c, T, n1, N, w, all.active ? &all : nullptr, d::dp_max_cells(max_memory_gb));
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
// max_seconds, max_memory_gb: see rank_sum_impl; when the time or the memory is
// not enough, the result has certified bounds (exact = false).
inline TestResult rank_sum_ties(const std::vector<int>& x, const std::vector<int>& y,
                                const std::string& alternative = "two-sided", double max_seconds = 0,
                                double max_memory_gb = detail_ranks::kDefaultMemoryGb) {
  return detail_ranks::rank_sum_impl(x, y, alternative, "auto", max_seconds, max_memory_gb);
}

}  // namespace exactcounts
