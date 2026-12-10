// The bounds of rxc_bounds.hpp alone (no exact search) on the tables of
// tables.txt (id, table, approximate p), with a time limit per table.
// Build: c++ -O3 -std=c++17 [-DRXCB_TRACE] -I core experiments/bounds/tools/bounds_only.cpp -o bounds_only
// Run (from experiments/bounds/tools): bounds_only seconds [id part] [mode] [nmax]
//   mode 0: Chernoff with Hoelder; 1: also Chernoff on the lattice;
//   2 (default): also the Fourier method. nmax: largest lattice (default 2^25).
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "exactcounts/rxc.hpp"

namespace B = exactcounts::detail_rxcb;

int main(int argc, char** argv) {
  const double secs = argc > 1 ? std::atof(argv[1]) : 60;
  const std::string only = argc > 2 ? argv[2] : "";
  const int mode = argc > 3 ? std::atoi(argv[3]) : 2;
  const long long nmax = argc > 4 ? std::atoll(argv[4]) : (1LL << 25);
  std::ifstream in("tables.txt");
  std::string id, tab;
  double ap;
  while (in >> id >> tab >> ap) {
    if (!only.empty() && id.find(only) == std::string::npos) continue;
    std::vector<std::vector<int>> t;
    std::stringstream ss(tab);
    std::string row;
    while (std::getline(ss, row, ';')) {
      std::vector<int> rr;
      std::stringstream rs(row);
      std::string v;
      while (std::getline(rs, v, ',')) rr.push_back(std::atoi(v.c_str()));
      t.push_back(rr);
    }
    long long tot = 0;
    for (auto& r : t)
      for (int v : r) tot += v;
    exactcounts::detail_rxc::Net N;
    double st = 0, lb = 0;
    exactcounts::detail_rxc::setup_net(t, true, 1, tot, N, st, lb);
    B::Prob P = exactcounts::detail_rxc::bounds_problem(N);
    P.has_deadline = true;
    const auto t0 = std::chrono::steady_clock::now();
    P.deadline = t0 + std::chrono::milliseconds((long long)(secs * 1000));
    B::Options opt;
    opt.lattice = mode >= 1;
    opt.fourier = mode >= 2;
    opt.nmax = nmax;
    const B::Bounds b = B::tail_bounds(P, opt);
    const double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%-28s %dx%d N=%-6lld approx=%-9.3g [%.4g, %.4g] %s  t=%.2f s  log10(old a priori bound)=%.3g\n",
                id.c_str(), N.r, N.c, (long long)N.N, ap, b.lo, b.hi, b.how.c_str(), el, lb / std::log(10.0));
    std::fflush(stdout);
  }
}
