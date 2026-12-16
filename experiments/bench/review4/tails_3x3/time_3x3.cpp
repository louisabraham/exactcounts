#include "exactcounts/exactcounts.hpp"
#include <chrono>
#include <cstdio>
#include <random>
int main(int argc, char** argv){
  std::mt19937 g(7);
  for (int N = 1024; N <= std::atoi(argv[1]); N *= 2) {
    // equal samples, column probabilities 1 + c/k; keep the draw of median X2 of 9
    std::vector<std::pair<double,std::vector<std::vector<int>>>> v;
    for (int q = 0; q < 9; ++q) {
      std::vector<std::vector<int>> T(3, std::vector<int>(3, 0));
      std::discrete_distribution<int> D({4.0/3, 5.0/3, 2.0});
      for (int i = 0; i < 3; ++i) for (int t = 0; t < (N + i) / 3; ++t) ++T[i][D(g)];
      double n = 0, X = 0; double R[3] = {}, C[3] = {};
      for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { R[i] += T[i][j]; C[j] += T[i][j]; n += T[i][j]; }
      for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { double e = R[i] * C[j] / n; X += (T[i][j] - e) * (T[i][j] - e) / e; }
      v.push_back({X, T});
    }
    std::sort(v.begin(), v.end());
    double p[2], s[2];
    for (int u = 0; u < 2; ++u) {
      if (u) exactcounts::tail_method_option = exactcounts::TailMethod::Auto; else exactcounts::tail_method_option = exactcounts::TailMethod::Direct;
      auto a = std::chrono::steady_clock::now();
      auto r = exactcounts::table_rxc(v[4].second, "chisq");
      s[u] = std::chrono::duration<double>(std::chrono::steady_clock::now() - a).count();
      p[u] = r.pvalue;
    }
    std::printf("%7d p=%.12f diff=%.1e  direct %.4f s  updated %.4f s  ratio %.1f\n", N, p[0], p[1] - p[0], s[0], s[1], s[0] / s[1]);
    std::fflush(stdout);
  }
}
