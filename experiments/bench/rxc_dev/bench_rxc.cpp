// Timing harness for the exact r x c test.
// usage: bench_rxc <method> <stat> <limit_seconds> [threads] < table
// build: c++ -O2 -std=c++17 -I ../../../core -I . bench_rxc.cpp -o bench_rxc
// table on stdin: "r c" then r rows of c counts.
// methods: pub (as the Python dispatcher: table_2xk for 2 rows or 2 columns, else table_rxc),
// rxc (table_rxc of core/; the next argument is the number of threads),
// mitm (the former meet in the middle over the columns, rxc_mitm_old.hpp), 2xk (table_2xk).
// Output: "OK p t work" (t = seconds per call), "BOUND p_upper t work p_lower method", "TIMEOUT" or "ERROR msg".
// Timing: one call; if it takes less than 0.5 s, the call is repeated r times
// (r doubles until the r calls take 0.2 s) and t is the median of 3 means.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "exactcounts/rxc.hpp"
#include "exactcounts/table2k.hpp"
#include "rxc_mitm_old.hpp"

using namespace exactcounts;

int main(int argc, char** argv) {
  if (argc < 4) { std::fprintf(stderr, "usage\n"); return 2; }
  const std::string method = argv[1], stat = argv[2];
  const double limit = std::atof(argv[3]);
  const int threads = argc > 4 ? std::atoi(argv[4]) : 1;
  int r, c;
  std::cin >> r >> c;
  std::vector<std::vector<int>> t(r, std::vector<int>(c));
  for (auto& row : t) for (auto& v : row) std::cin >> v;
  auto call = [&](double lim) {
    if (method == "mitm") return table_rxc_old(t, stat, 1, lim);
    if (method == "rxc") return table_rxc(t, stat, threads, lim);
    if (method == "2xk") return table_2xk(t[0], t[1], stat, lim);
    if (method == "pub") {  // as the Python dispatcher: 2 rows or 2 columns -> table_2xk
      if (r == 2) return table_2xk(t[0], t[1], stat, lim);
      if (c == 2) {
        std::vector<int> a(r), b(r);
        for (int i = 0; i < r; ++i) { a[i] = t[i][0]; b[i] = t[i][1]; }
        return table_2xk(a, b, stat, lim);
      }
      return table_rxc(t, stat, threads, lim);
    }
    throw std::invalid_argument("method");
  };
  using clk = std::chrono::steady_clock;
  try {
    auto t0 = clk::now();
    TestResult res = call(limit);
    double el = std::chrono::duration<double>(clk::now() - t0).count();
    double tm = el;
    if (el < 0.5) {
      long reps = 1;
      for (;;) {
        t0 = clk::now();
        for (long q = 0; q < reps; ++q) call(0);
        if (std::chrono::duration<double>(clk::now() - t0).count() >= 0.2) break;
        reps *= 2;
      }
      std::vector<double> m;
      for (int z = 0; z < 3; ++z) {
        t0 = clk::now();
        for (long q = 0; q < reps; ++q) call(0);
        m.push_back(std::chrono::duration<double>(clk::now() - t0).count() / reps);
      }
      std::sort(m.begin(), m.end());
      tm = m[1];
    }
    if (res.exact) std::printf("OK %.17g %.6g %lld\n", res.pvalue, tm, (long long)res.work);
    else std::printf("BOUND %.17g %.6g %lld %.17g %s\n", res.p_upper, tm, (long long)res.work, res.p_lower, res.method.c_str());
  } catch (std::runtime_error& e) {
    if (std::string(e.what()) == "time limit") { std::printf("TIMEOUT\n"); return 0; }
    std::printf("ERROR %s\n", e.what());
  } catch (std::exception& e) {
    std::printf("ERROR %s\n", e.what());
  }
  return 0;
}
