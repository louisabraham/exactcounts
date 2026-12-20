// Timing and operation counts of the "dynamic programming and meet in the
// middle" methods of exactcounts (2 x k with k >= 4, r x c, rank sum with ties).
//
// Build (see README.md): c++ -O3 -std=c++17 -DRXC_TRACE -I ../../core driver.cpp -o driver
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
// Timing as in benchmarks/tools.py: one call if it takes > 0.5 s, else
// the median of 3 means of r calls (r doubled until the r calls take 0.2 s).
// Tables: the stderr of the first call goes to TRACEFILE (the RXC_TRACE
// lines); the repeated calls write to /dev/null.
// Ranks: the counts of the dynamic programming come from the core; those of
// the listing come from a copy of RankSum::mass below, with counters.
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

// memory budget of the Mann-Whitney methods here (the default of the library is 1 GB): the
// series stop at about 20 s per call, before this budget
constexpr double kMemoryGb = 16;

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

// ------------------------------------------------------------ ranks: DP counts
namespace cnt {
namespace dr = exactcounts::detail_ranks;

// Dynamic programming: the core counts its states and its multiply-adds.
inline void dp_counts(const std::vector<int>& c, const std::vector<double>& S, int n1, double W2) {
  int N = 0;
  for (int v : c) N += v;
  std::vector<std::int64_t> T;
  for (double v : S) T.push_back((std::int64_t)std::llround(v) - (N + 1));
  const dr::Tails t = dr::dp_tails(c, T, n1, N, (std::int64_t)std::llround(W2) - (std::int64_t)(N + 1) * n1,
                                   nullptr, dr::dp_max_cells(kMemoryGb));
  std::printf(", \"states_total\": %lld, \"count_work\": %lld", (long long)t.states, (long long)t.work);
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
    auto pushB = [&](double, double, double) { ++nB; };
    t.list(k - 1, rb, 0.0, 0.0, 1.0, lim - la, t.Lcut - pa, pushB);
    if (!nB) continue;
    auto visitA = [&](double, double, double) { ++nA; };
    t.list(a - 1, r, 0.0, 0.0, 1.0, lim - lb, t.Lcut - pb, visitA);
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
  // The memory budgets of the library stop the search of large tables (since
  // 2026-12-17); these measurements count the operations of the method itself.
  exactcounts::detail_rxc::max_transitions = 600000000;
  exactcounts::detail_rxc::kMaxNodeBytes = 1.6e10;
  exactcounts::detail_rxc::kMaxEntries = 6e8;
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
      auto call = [&] { return detail_ranks::rank_sum_impl(x, y, "two-sided", arg, 0, kMemoryGb); };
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
        if (res.method == "dp") cnt::dp_counts(cc, S, n1, W2);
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
