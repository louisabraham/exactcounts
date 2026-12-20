// Measurement 2: merging of the partial tables in the r x c method (rxc.hpp).
// usage: merge R C MARGINS STAT MAX_N
//   MARGINS: equal (N/R and N/C), rows (equal rows, unequal columns) or
//   unequal (rows and columns drawn from unequal shares, all totals distinct;
//   three draws)
//   STAT: chisq or prob
// N = 48, 96, 192, ... up to MAX_N. The observed table: of 20000 null tables
// with these margins, the one whose statistic has rank 50 % (p near 0.5) or
// 99.9 % (p near 1e-3).
// Counted build (-DCOUNTED): one JSON line per table with, for each forward
// and backward step, the states with a list, the pairs before the merge, the
// entries after it, and the partial tables that the entries stand for.
// Plain build (core headers): the p-value only, to check the counted copy.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

#include "exactcounts/rxc.hpp"

using namespace exactcounts;
using Table = std::vector<std::vector<int>>;

static std::vector<int> shares(int N, int k, double ratio, std::mt19937_64& g) {
  // k totals with expected shares proportional to 1, ..., ratio, all distinct
  for (;;) {
    std::vector<double> w(k);
    for (int i = 0; i < k; ++i) w[i] = 1 + (ratio - 1) * i / (k - 1);
    std::discrete_distribution<int> d(w.begin(), w.end());
    std::vector<int> v(k, 0);
    for (int i = 0; i < N; ++i) ++v[d(g)];
    std::vector<int> s = v;
    std::sort(s.begin(), s.end());
    if (s[0] >= 2 && std::adjacent_find(s.begin(), s.end()) == s.end()) return v;
  }
}

int main(int argc, char** argv) {
  if (argc < 6) return 2;
  // The memory budgets of the library stop the search of large tables (since
  // 2026-12-17); these measurements count the operations of the method itself.
  exactcounts::detail_rxc::max_transitions = 600000000;
  exactcounts::detail_rxc::kMaxNodeBytes = 1.6e10;
  exactcounts::detail_rxc::kMaxEntries = 6e8;
  const int r = std::atoi(argv[1]), c = std::atoi(argv[2]), max_n = std::atoi(argv[5]);
  const std::string margins = argv[3], stat = argv[4];
  for (int N = 48; N <= max_n; N *= 2)
    for (int draw = 0; draw < (margins == "equal" ? 1 : 3); ++draw) {
      std::mt19937_64 g(1000 * N + draw);
      const std::vector<int> R = margins == "unequal" ? shares(N, r, 2.5, g) : std::vector<int>(r, N / r);
      const std::vector<int> C = margins == "equal" ? std::vector<int>(c, N / c) : shares(N, c, 2.5, g);
      std::vector<int> row, col;
      for (int i = 0; i < r; ++i) row.insert(row.end(), R[i], i);
      for (int j = 0; j < c; ++j) col.insert(col.end(), C[j], j);
      std::vector<std::pair<double, Table>> null;
      for (int q = 0; q < 20000; ++q) {
        std::shuffle(col.begin(), col.end(), g);
        Table t(r, std::vector<int>(c, 0));
        for (int i = 0; i < N; ++i) ++t[row[i]][col[i]];
        double s = 0;
        for (int i = 0; i < r; ++i)
          for (int j = 0; j < c; ++j) {
            const double e = double(R[i]) * C[j] / N;
            s += stat == "chisq" ? (t[i][j] - e) * (t[i][j] - e) / e : std::lgamma(t[i][j] + 1.0);
          }
        null.push_back({s, t});
      }
      std::sort(null.begin(), null.end());
      for (const double level : {0.5, 1e-3}) {
        const Table& t = null[(size_t)((1 - level) * 20000)].second;
        const auto t0 = std::chrono::steady_clock::now();
#ifdef COUNTED
        merge_steps.clear();
#endif
        const TestResult res = table_rxc(t, stat, 1, 0);
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("{\"r\": %d, \"c\": %d, \"margins\": \"%s\", \"stat\": \"%s\", \"N\": %d, \"draw\": %d, "
                    "\"level\": %g, \"p\": %.17g, \"exact\": %s, \"t\": %.4g",
                    r, c, margins.c_str(), stat.c_str(), N, draw, level, res.pvalue, res.exact ? "true" : "false", sec);
#ifdef COUNTED
        std::printf(", \"steps\": [");
        for (size_t i = 0; i < merge_steps.size(); ++i) {
          const MergeStep& m = merge_steps[i];
          std::printf("%s{\"dir\": \"%s\", \"columns\": %d, \"states\": %lld, \"pairs\": %lld, \"entries\": %lld, "
                      "\"tables\": %.0f}",
                      i ? ", " : "", m.fwd ? "fwd" : "bwd", m.fwd ? m.stage : c - m.stage, m.states, m.pairs,
                      m.entries, m.tables);
        }
        std::printf("]");
#endif
        std::printf("}\n");
        std::fflush(stdout);
      }
    }
}
