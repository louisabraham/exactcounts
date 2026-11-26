// Times rank_sum_ties on one case (two-sided, one thread).
// Build: c++ -O3 -std=c++17 -I core experiments/bench/ranks_dev/bench_ranks.cpp -o bench_ranks
// usage: bench_ranks METHOD < case   (METHOD = auto, dp or mitm)
// case: k, then x_1..x_k, then y_1..y_k (white space).
// Output: "p time work method". Time as in tools.py: one call if it takes
// > 0.5 s, else the median of 3 means of r calls (r doubled to 0.2 s).
#include <chrono>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

#include "exactcounts/ranks.hpp"

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

int main(int argc, char** argv) {
  const std::string meth = argc > 1 ? argv[1] : "auto";
  int k;
  std::cin >> k;
  std::vector<int> x(k), y(k);
  for (int& v : x) std::cin >> v;
  for (int& v : y) std::cin >> v;
  auto f = [&] { return exactcounts::detail_ranks::rank_sum_impl(x, y, "two-sided", meth); };
  double t0 = now();
  const auto r = f();
  double t = now() - t0;
  if (t <= 0.5) {
    long reps = 1;
    for (;;) {
      t0 = now();
      for (long i = 0; i < reps; ++i) f();
      if (now() - t0 >= 0.2) break;
      reps *= 2;
    }
    double m[3];
    for (double& v : m) {
      t0 = now();
      for (long i = 0; i < reps; ++i) f();
      v = (now() - t0) / reps;
    }
    std::sort(m, m + 3);
    t = m[1];
  }
  std::printf("%.17g %.6g %lld %s\n", r.pvalue, t, (long long)r.work, r.method.c_str());
}
