// table_rxc with a time limit on one table, as in the dataset protocol
// (table_test(T, "chisq", max_seconds=...)).
// Build: c++ -O3 -std=c++17 -I core benchmarks/table_bounds/note/tools/run_table.cpp -o run_table
// Run:   run_table chisq 60 "r1c1,r1c2,...;r2c1,..."
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include "exactcounts/rxc.hpp"

int main(int argc, char** argv) {
  if (argc < 4) {
    std::fprintf(stderr, "usage: run_table stat max_seconds table\n");
    return 2;
  }
  const std::string stat = argv[1];
  const double ms = std::atof(argv[2]);
  std::vector<std::vector<int>> t;
  std::stringstream ss(argv[3]);
  std::string row;
  while (std::getline(ss, row, ';')) {
    std::vector<int> r;
    std::stringstream rs(row);
    std::string v;
    while (std::getline(rs, v, ',')) r.push_back(std::atoi(v.c_str()));
    t.push_back(r);
  }
  const auto t0 = std::chrono::steady_clock::now();
  const auto res = exactcounts::table_rxc(t, stat, 1, ms);
  const double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::printf("stat %.6g p %.6g lo %.6g hi %.6g exact %d method %s time %.2f\n", res.statistic, res.pvalue,
              res.p_lower, res.p_upper, (int)res.exact, res.method.c_str(), el);
}
