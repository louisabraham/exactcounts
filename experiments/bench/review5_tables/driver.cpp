// Two measurements for the review of the methods paper (see README.md).
//
// Build: c++ -O3 -std=c++17 -DRXC_TRACE -I ../../../core driver.cpp -o driver
// RXC_TRACE is a compile-time flag of rxc.hpp: it prints the sizes of the
// stages and of the lists to stderr. It does not change the results.
//
// usage:
//   driver pair STAT METHOD < case
//     case: "2 k" then the two rows. METHOD = bypass (detail_table2k::small_2xk,
//     the last-level bypass, which table_2xk uses for k <= 3) or mitm
//     (table_rxc, which table_2xk uses for k >= 4). Same preparation of the
//     columns as table_2xk (empty columns dropped, sorted by total).
//   driver rxc STAT BOUNDS TRACEFILE MAXSEC < case
//     case: "r c" then the r rows. Meet in the middle (detail_rxc::Net, as
//     table_rxc without a time limit) with detail_rxc::bounds_option = BOUNDS
//     (0 = both bounds, 1 = no lower bound, 2 = no upper bound, 3 = neither).
//     The search stops after MAXSEC s ("time limit") or at the memory limit
//     of rxc.hpp; then status is not "ok". The stderr of the first call
//     (RXC_TRACE lines) goes to TRACEFILE.
// Output: one JSON object on stdout.
// Timing as in experiments/bench/tools.py: one call if it takes > 0.5 s, else
// the median of 3 means of r calls (r doubled until the r calls take 0.2 s).
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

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

static std::vector<std::vector<int>> read_table() {
  int r, c;
  std::cin >> r >> c;
  std::vector<std::vector<int>> t(r, std::vector<int>(c));
  for (auto& row : t)
    for (auto& v : row) std::cin >> v;
  return t;
}

int main(int argc, char** argv) {
  if (argc < 4) {
    std::fprintf(stderr, "usage: driver pair STAT METHOD | driver rxc STAT BOUNDS TRACEFILE MAXSEC\n");
    return 2;
  }
  const std::string mode = argv[1], stat = argv[2];
  try {
    if (mode == "pair") {
      const std::string method = argv[3];
      const auto t = read_table();
      // as table_2xk: drop the empty columns, sort by total (decreasing)
      std::vector<std::pair<int, int>> col;
      for (size_t j = 0; j < t[0].size(); ++j)
        if (t[0][j] + t[1][j] > 0) col.push_back({t[0][j], t[1][j]});
      std::sort(col.begin(), col.end(),
                [](const auto& p, const auto& q) { return p.first + p.second > q.first + q.second; });
      std::vector<int> c, xs;
      std::vector<std::vector<int>> tt(2);
      int n1 = 0;
      for (const auto& p : col) {
        c.push_back(p.first + p.second);
        xs.push_back(p.first);
        n1 += p.first;
        tt[0].push_back(p.first);
        tt[1].push_back(p.second);
      }
      const int kind = detail_rxc::table_stat(stat);
      auto call = [&]() {
        if (method == "bypass") return detail_table2k::small_2xk(c, xs, n1, kind, 0);
        return table_rxc(tt, stat, 1, 0);
      };
      std::freopen("/dev/null", "w", stderr);
      double t0 = now();
      const TestResult res = call();
      const double first = now() - t0;
      const double tm = timed(call, first);
      std::printf("{\"status\": \"ok\", \"p\": %.17g, \"t\": %.6g, \"t_first\": %.6g, \"work\": %lld, \"exact\": %s, "
                  "\"method\": \"%s\"}\n",
                  res.pvalue, tm, first, (long long)res.work, res.exact ? "true" : "false", res.method.c_str());
      return 0;
    }
    if (mode == "rxc") {
      if (argc < 6) return 2;
      detail_rxc::bounds_option = std::stoi(argv[3]);
      const std::string trace = argv[4];
      const double maxsec = std::stod(argv[5]);
      const auto t = read_table();
      const int kind = detail_rxc::table_stat(stat);
      long long total = 0;
      for (auto& row : t)
        for (int v : row) total += v;
      // as table_rxc with max_seconds = 0, plus a time limit of the search
      struct Out { double p = -1; long long work = 0, nodes = 0, ntrans = 0; std::string status = "ok"; };
      auto call = [&]() {
        Out o;
        detail_rxc::Net P;
        double statistic = 0;
        if (!detail_rxc::setup_net(t, kind, 1, total, P, statistic)) { o.p = 1; return o; }
        P.maxsec = maxsec;
        P.t0 = std::chrono::steady_clock::now();
        try {
          o.p = std::min(1.0, std::max(0.0, P.solve()));
        } catch (const std::runtime_error& e) {
          o.status = e.what();
        } catch (const std::bad_alloc&) {
          o.status = "memory limit";
        }
        o.work = P.work;
        o.ntrans = (long long)P.ntrans;
        for (const auto& s : P.S) o.nodes += s.size();
        return o;
      };
      if (!std::freopen(trace.c_str(), "w", stderr)) return 3;
      double t0 = now();
      const Out res = call();
      const double first = now() - t0;
      std::fflush(stderr);
      std::freopen("/dev/null", "w", stderr);
      const double tm = res.status == "ok" ? timed(call, first) : first;
      std::printf("{\"status\": \"%s\", \"p\": %.17g, \"t\": %.6g, \"t_first\": %.6g, \"work\": %lld, "
                  "\"nodes\": %lld, \"ntrans\": %lld, \"bounds\": %d}\n",
                  res.status == "ok" ? "ok" : res.status == "time limit" ? "time limit" : "memory limit", res.p, tm,
                  first, res.work, res.nodes, res.ntrans, detail_rxc::bounds_option);
      return 0;
    }
  } catch (std::exception& e) {
    std::printf("{\"status\": \"error\", \"error\": \"%s\"}\n", e.what());
    return 0;
  }
  return 2;
}
