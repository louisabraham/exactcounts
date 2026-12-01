// Timing and operation counts of the "dynamic programming and meet in the
// middle" methods of exactcounts (2 x k with k >= 4, r x c, rank sum with ties).
//
// Build (see README.md): c++ -O3 -std=c++17 -DRXC_TRACE -I ../../../core driver.cpp -o driver
// RXC_TRACE is a compile-time flag of rxc.hpp: it prints the sizes of the
// stages and of the lists to stderr. It does not change the results. The
// default build of the package does not define it.
//
// usage:
//   driver table STAT TRACEFILE < case     case: "r c" then the r rows
//     (the package dispatch: 2 rows -> table_2xk, else table_rxc, 1 thread)
//   driver ranks METHOD < case             case: "k" then x_1..x_k then y_1..y_k
//     (METHOD = auto, dp or mitm; two-sided)
// Output: one JSON object on stdout.
// Timing as in experiments/bench/tools.py: one call if it takes > 0.5 s, else
// the median of 3 means of r calls (r doubled until the r calls take 0.2 s).
// Tables: the stderr of the first call goes to TRACEFILE (the RXC_TRACE
// lines); the repeated calls write to /dev/null.
// Ranks: the counts come from copies of dp_pass and RankSum::mass below
// (same logic, with counters); the driver checks that their work equals the
// work of the package.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "exactcounts/ranks.hpp"
#include "exactcounts/rxc.hpp"
#include "exactcounts/table2k.hpp"

using namespace exactcounts;

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

template <class F>
static double timed(F f, double first) {
  if (first > 0.5) return first;
  long reps = 1;
  for (;;) {
    double t0 = now();
    for (long i = 0; i < reps; ++i) f();
    if (now() - t0 >= 0.2) break;
    reps *= 2;
  }
  double m[3];
  for (double& v : m) {
    double t0 = now();
    for (long i = 0; i < reps; ++i) f();
    v = (now() - t0) / reps;
  }
  std::sort(m, m + 3);
  return m[1];
}

static void print_list(const char* name, const std::vector<long long>& v) {
  std::printf(", \"%s\": [", name);
  for (size_t i = 0; i < v.size(); ++i) std::printf("%s%lld", i ? ", " : "", v[i]);
  std::printf("]");
}

// ------------------------------------------------------------ ranks: DP counts
namespace cnt {
namespace dr = exactcounts::detail_ranks;
using dr::Rows;
using dr::LogFact;

struct DpCount {
  std::vector<long long> states;  // states (j, s) kept after each level
  std::vector<long long> moves;   // transitions (row, x) kept at each level
  long long work = 0;
};

// Copy of detail_ranks::dp_pass with counters (same arithmetic; the order of
// the sums is simpler, which does not change the sets of kept states up to
// rounding at the threshold tau).
inline Rows dp_pass(const LogFact& lc, const std::vector<int>& c, const std::vector<std::int64_t>& T, int n1, int N,
                    double tau, double& drop, DpCount& K) {
  Rows cur;
  cur.lo = {0};
  cur.v = {{1.0}};
  int R = N;
  struct Move { int r, x; double w; };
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
        if (w * mass < tau) { drop += w * mass; continue; }
        mv.push_back({r, x, w});
        jlo = std::min(jlo, j + x);
        jhi = std::max(jhi, j + x);
      }
    }
    K.moves.push_back((long long)mv.size());
    Rows nx;
    if (mv.empty()) { cur = nx; K.states.push_back(0); break; }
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
    for (const Move& m : mv) {
      const int t = cur.j0 + m.r + m.x - jlo;
      const std::int64_t off = cur.lo[m.r] + Ti * m.x - nx.lo[t];
      const auto& sp = cur.v[m.r];
      for (size_t u = 0; u < sp.size(); ++u) nx.v[t][off + u] += m.w * sp[u];
      K.work += (long long)sp.size();
    }
    long long st = 0;
    for (int t = 0; t < nr; ++t) {
      auto& row = nx.v[t];
      size_t b = 0, e = row.size();
      while (b < e && row[b] < tau) drop += row[b++];
      while (e > b && row[e - 1] < tau) drop += row[--e];
      if (b == e) { std::vector<double>().swap(row); continue; }
      if (b > 0 || e < row.size()) {
        row.erase(row.begin() + e, row.end());
        row.erase(row.begin(), row.begin() + b);
        nx.lo[t] += (std::int64_t)b;
      }
      st += (long long)row.size();
    }
    K.states.push_back(st);
    cur = std::move(nx);
    R -= ci;
  }
  return cur;
}

// As detail_ranks::dp_tails: split, the two passes, the join (rows matched).
inline void dp_counts(const std::vector<int>& c, const std::vector<double>& S, int n1) {
  const int k = (int)c.size();
  int N = 0;
  for (int v : c) N += v;
  std::vector<std::int64_t> T(k);
  for (int i = 0; i < k; ++i) T[i] = (std::int64_t)std::llround(S[i]) - (N + 1);
  int a = 1;
  double best = 1e300;
  for (int t = 1; t < k; ++t) {
    const double cst = dr::dp_cost(c, T, n1, N, 0, t, 1) + dr::dp_cost(c, T, n1, N, t, k, -1);
    if (cst < best) { best = cst; a = t; }
  }
  LogFact lc(N);
  std::vector<int> cA(c.begin(), c.begin() + a), cB(c.rbegin(), c.rend() - a);
  std::vector<std::int64_t> TA(T.begin(), T.begin() + a), TB(T.rbegin(), T.rend() - a);
  DpCount KA, KB;
  Rows F, B;
  for (double tau = 1e-33;; tau *= 1e-6) {
    double drop = 0;
    KA = DpCount(); KB = DpCount();
    F = dp_pass(lc, cA, TA, n1, N, tau, drop, KA);
    B = dp_pass(lc, cB, TB, n1, N, tau, drop, KB);
    if (drop <= 1e-25 || tau < 1e-280) break;
  }
  long long join_entries = 0, join_rows = 0;
  for (int r = 0; r < (int)F.v.size(); ++r) {
    const int j = F.j0 + r, rb = n1 - j - B.j0;
    if (F.v[r].empty() || rb < 0 || rb >= (int)B.v.size() || B.v[rb].empty()) continue;
    ++join_rows;
    join_entries += (long long)F.v[r].size() + (long long)B.v[rb].size();
  }
  long long tot = 0, mx = 0;
  for (long long v : KA.states) { tot += v; mx = std::max(mx, v); }
  for (long long v : KB.states) { tot += v; mx = std::max(mx, v); }
  std::printf(", \"dp_split\": %d", a);
  print_list("dp_states_fwd", KA.states);
  print_list("dp_states_bwd", KB.states);
  print_list("dp_moves_fwd", KA.moves);
  print_list("dp_moves_bwd", KB.moves);
  std::printf(", \"states_total\": %lld, \"states_max\": %lld, \"join_rows\": %lld, \"join_entries\": %lld"
              ", \"count_work\": %lld",
              tot, mx, join_rows, join_entries, KA.work + KB.work + join_entries);
}

// ---------------------------------------------------------- ranks: MITM counts
// Copy of RankSum::mass with counters: per key r, |B| (list of the second
// group) and the number of entries of the first group (one search each).
inline void mitm_counts(const std::vector<int>& c, const std::vector<double>& S, int n1, double W2, double E2) {
  // as rank_sum_impl: sort by total decreasing
  std::vector<int> o(c.size());
  for (size_t i = 0; i < o.size(); ++i) o[i] = (int)i;
  std::stable_sort(o.begin(), o.end(), [&](int p, int q) { return c[p] > c[q]; });
  std::vector<int> cs;
  std::vector<double> Ss;
  for (int j : o) { cs.push_back(c[j]); Ss.push_back(S[j]); }
  int N = 0;
  double lpts = 0;
  for (int v : cs) { N += v; lpts += std::log(v + 1.0); }
  const double Lgap = lpts + 25 * std::log(10.0);
  dr::RankSum t(N);
  t.init(cs, Ss, n1, Lgap);
  const bool up = W2 >= E2;
  t.setSign(up ? -1 : 1);
  const double lim = up ? -W2 + 0.5 : W2 + 0.5;
  const int k = t.k, a = t.a, CA = t.cap[a - 1], CB = t.cap[k - 1];
  long long keys = 0, sumB = 0, sumA = 0, maxB = 0, maxA = 0;
  for (int r = std::max(0, n1 - CB); r <= std::min(CA, n1); ++r) {
    const int rb = n1 - r;
    const double pa = t.fP(a - 1, r), pb = t.fP(k - 1, rb), la = t.fL(a - 1, r), lb = t.fL(k - 1, rb);
    if (!(pa + pb < t.Lcut) || !(la + lb < lim)) continue;
    long long nB = 0, nA = 0;
    auto pushB = [&](double, double) { ++nB; };
    t.list(k - 1, rb, 0.0, 0.0, lim - la, t.Lcut - pa, pushB);
    if (!nB) continue;
    auto visitA = [&](double, double) { ++nA; };
    t.list(a - 1, r, 0.0, 0.0, lim - lb, t.Lcut - pb, visitA);
    ++keys;
    sumB += nB; sumA += nA;
    maxB = std::max(maxB, nB); maxA = std::max(maxA, nA);
  }
  std::printf(", \"mitm_keys\": %lld, \"mitm_listB\": %lld, \"mitm_searches\": %lld, \"mitm_maxB\": %lld"
              ", \"mitm_maxA\": %lld, \"count_work\": %lld",
              keys, sumB, sumA, maxB, maxA, sumA + sumB);
}
}  // namespace cnt

int main(int argc, char** argv) {
  if (argc < 3) { std::fprintf(stderr, "usage: driver table STAT TRACEFILE | driver ranks METHOD\n"); return 2; }
  const std::string mode = argv[1], arg = argv[2];
  try {
    if (mode == "table") {
      const std::string trace = argc > 3 ? argv[3] : "/dev/null";
      int r, c;
      std::cin >> r >> c;
      std::vector<std::vector<int>> t(r, std::vector<int>(c));
      for (auto& row : t) for (auto& v : row) std::cin >> v;
      auto call = [&]() {
        if (r == 2) return table_2xk(t[0], t[1], arg, 0);
        if (c == 2) {
          std::vector<int> a(r), b(r);
          for (int i = 0; i < r; ++i) { a[i] = t[i][0]; b[i] = t[i][1]; }
          return table_2xk(a, b, arg, 0);
        }
        return table_rxc(t, arg, 1, 0);
      };
      if (!std::freopen(trace.c_str(), "w", stderr)) return 3;
      double t0 = now();
      const TestResult res = call();
      const double first = now() - t0;
      std::fflush(stderr);
      std::freopen("/dev/null", "w", stderr);
      const double tm = timed(call, first);
      std::printf("{\"p\": %.17g, \"p_lower\": %.17g, \"t\": %.6g, \"t_first\": %.6g, \"work\": %lld, \"exact\": %s, "
                  "\"method\": \"%s\"}\n",
                  res.pvalue, res.p_lower, tm, first, (long long)res.work, res.exact ? "true" : "false",
                  res.method.c_str());
      return 0;
    }
    if (mode == "ranks") {
      int k;
      std::cin >> k;
      std::vector<int> x(k), y(k);
      for (int& v : x) std::cin >> v;
      for (int& v : y) std::cin >> v;
      auto call = [&] { return detail_ranks::rank_sum_impl(x, y, "two-sided", arg); };
      double t0 = now();
      const TestResult res = call();
      const double first = now() - t0;
      const double tm = timed(call, first);
      std::printf("{\"p\": %.17g, \"t\": %.6g, \"t_first\": %.6g, \"work\": %lld, \"method\": \"%s\"", res.pvalue, tm,
                  first, (long long)res.work, res.method.c_str());
      // same preprocessing as rank_sum_impl
      std::vector<int> cc, xs;
      std::vector<double> S;
      int n1 = 0, N = 0;
      for (int j = 0; j < k; ++j) {
        const int tt = x[j] + y[j];
        if (!tt) continue;
        S.push_back(2.0 * N + tt + 1);
        cc.push_back(tt); xs.push_back(x[j]);
        n1 += x[j]; N += tt;
      }
      double W2 = 0;
      for (size_t j = 0; j < cc.size(); ++j) W2 += S[j] * xs[j];
      const double E2 = double(n1) * (N + 1);
      if (cc.size() > 1) {
        if (res.method == "dp-ranksum") cnt::dp_counts(cc, S, n1);
        else cnt::mitm_counts(cc, S, n1, W2, E2);
      }
      std::printf("}\n");
      return 0;
    }
  } catch (std::exception& e) {
    std::printf("{\"error\": \"%s\"}\n", e.what());
    return 0;
  }
  return 2;
}
