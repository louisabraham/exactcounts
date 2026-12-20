// Measurement 3: the Mann-Whitney test (ranks.hpp).
// usage: ranks dp K LEVELS F1
//   The dynamic programming with the drop threshold of the core (1e-33) and
//   with 0 (no drop): states, multiply-adds, time, for N doubled about
//   each two steps. LEVELS: balanced (equal level totals) or skewed (totals
//   proportional to exp(-2.5 i / K)); F1 = n1 / N.
// usage: ranks choice < tables
//   Time of the two methods on each table. A line is "TAG | x_1 ... | y_1 ...".
//   With 7 levels or more, the listing is not run when the larger group of
//   levels has more than 1e7 outcomes (it is then much slower).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "exactcounts/ranks.hpp"

using namespace exactcounts;
namespace dr = exactcounts::detail_ranks;

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
template <class F>
static double timed(F f) {  // median of at least 3 calls (1 when a call takes > 2 s)
  std::vector<double> v;
  double spent = 0;
  while (v.size() < 3 || (v.size() < 200 && spent < 0.05)) {
    const double t0 = now();
    f();
    v.push_back(now() - t0);
    spent += v.back();
    if (v[0] > 2) break;
  }
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

static int run_dp(int k, const std::string& levels, double f1) {
  double last[2] = {0, 0}, prev[2] = {0, 0};
  for (int N : {50, 75, 100, 150, 200, 300, 400, 600, 800, 1000, 1500, 2000, 3000, 4000}) {
    std::vector<double> cum(k + 1, 0);
    for (int i = 0; i < k; ++i) cum[i + 1] = cum[i] + (levels == "balanced" ? 1.0 : std::exp(-2.5 * i / k));
    std::vector<int> c;
    std::vector<std::int64_t> T;  // 2 * midrank - (N + 1)
    int before = 0;
    for (int i = 0; i < k; ++i) {
      const int t = (int)std::lround(N * cum[i + 1] / cum[k]) - before;
      if (!t) continue;
      T.push_back(2 * before + t + 1 - (N + 1));
      c.push_back(t);
      before += t;
    }
    const int n1 = (int)std::lround(f1 * N);
    double v = 0;
    for (size_t i = 0; i < c.size(); ++i) v += double(c[i]) * double(T[i]) * double(T[i]);
    // two-sided p near 1e-3
    const std::int64_t w = std::llround(3.29 * std::sqrt(v / N * n1 * double(N - n1) / (N - 1)));
    const dr::LogFact lc(N);
    for (int nodrop = 0; nodrop < 2; ++nodrop) {
      // no drop: N <= 1000, where every state has a probability > 1e-302 (no underflow)
      if (nodrop && N > 1000) continue;
      if (last[nodrop] > 0 && prev[nodrop] > 0 && last[nodrop] * last[nodrop] / prev[nodrop] > 25) continue;
      dr::Tails t;
      const double t0 = now();
      const double tm = timed([&] { t = dr::dp_pass(lc, c, T, n1, N, w, nodrop ? 0.0 : dr::dp_tau(c, n1, N), nullptr,
                                                  dr::dp_max_cells(64)); });
      prev[nodrop] = last[nodrop];
      last[nodrop] = now() - t0;
      std::printf("{\"k\": %d, \"levels\": \"%s\", \"f1\": %g, \"N\": %d, \"drop\": %s, \"work\": %lld, \"states\": %lld, "
                  "\"t\": %.6g, \"p\": %.17g, \"dropped\": %.3g}\n",
                  k, levels.c_str(), f1, N, nodrop ? "false" : "true", (long long)t.work, (long long)t.states, tm, t.upper,
                  t.drop);
      std::fflush(stdout);
    }
  }
  return 0;
}

static int run_choice() {
  std::string line;
  while (std::getline(std::cin, line)) {
    std::stringstream ss(line);
    std::string tag, part;
    ss >> tag;
    std::getline(ss, part, '|');
    std::vector<int> v[2];
    for (auto& u : v) {
      std::getline(ss, part, '|');
      std::stringstream q(part);
      for (int a; q >> a;) u.push_back(a);
    }
    std::vector<int> c;
    int n1 = 0, N = 0;
    for (size_t j = 0; j < v[0].size(); ++j) {
      if (v[0][j] + v[1][j]) c.push_back(v[0][j] + v[1][j]);
      n1 += v[0][j];
      N += v[0][j] + v[1][j];
    }
    const int k = (int)c.size();
    if (k < 2 || !n1 || n1 == N) continue;
    std::sort(c.rbegin(), c.rend());
    double lpts = 0;  // outcomes of the larger group, from the totals
    for (int i = 0; i < (k + 1) / 2; ++i) lpts += std::log10(c[i] + 1.0);
    const bool list = k <= 6 || lpts < 7;
    double p[2] = {0, 0}, t[2] = {0, 0};
    t[0] = timed([&] { p[0] = dr::rank_sum_impl(v[0], v[1], "two-sided", "dp", 0, 64).pvalue; });
    if (list) t[1] = timed([&] { p[1] = dr::rank_sum_impl(v[0], v[1], "two-sided", "mitm", 0, 64).pvalue; });
    std::printf("{\"tag\": \"%s\", \"k\": %d, \"N\": %d, \"t_dp\": %.6g, \"p\": %.17g", tag.c_str(), k, N, t[0], p[0]);
    if (list) std::printf(", \"t_list\": %.6g, \"p_list\": %.17g", t[1], p[1]);
    std::printf("}\n");
    std::fflush(stdout);
  }
  return 0;
}

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "";
  if (mode == "dp" && argc == 5) return run_dp(std::atoi(argv[2]), argv[3], std::atof(argv[4]));
  if (mode == "choice") return run_choice();
  return 2;
}
