// Checks core/exactcounts/rxc.hpp (table_rxc) against full enumeration.
// Build: c++ -O2 -std=c++17 -Wall -Wextra -I core core/tests/test_rxc.cpp -o /tmp/test_rxc
// Run:   /tmp/test_rxc [number of random tables, default 400]
// Exit code: number of failed checks (0 = all passed).
//
// The enumeration lists every table with the margins of the observed table,
// in long double, and sums P(x) over the tables with T(x) >= T_obs - tau.
// Required: relative error <= 1e-11 (the p-values are also printed for the
// largest error).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "exactcounts/rxc.hpp"
#include "exactcounts/table2k.hpp"

using namespace exactcounts;
using Table = std::vector<std::vector<int>>;

static int failures = 0, checks = 0;
static double max_rel = 0, min_p = 1;

static void check(bool ok, const std::string& what) {
  ++checks;
  if (!ok) {
    ++failures;
    std::printf("FAIL %s\n", what.c_str());
  }
}

static std::string show(const Table& t) {
  std::string s;
  for (auto& row : t) {
    for (int v : row) s += std::to_string(v) + " ";
    s += "| ";
  }
  return s;
}

// p-value by enumeration (long double); -1 when there are more than `limit` tables.
// kind: 0 prob, 1 chisq, 2 llr (G); a bool gives prob or chisq.
static long double enum_p(const Table& t, int kind, long long limit = 3000000) {
  const bool chisq = kind == 1, llr = kind == 2;
  const int r = (int)t.size(), c = (int)t[0].size();
  std::vector<int> R(r, 0), C(c, 0);
  int N = 0;
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < c; ++j) { R[i] += t[i][j]; C[j] += t[i][j]; N += t[i][j]; }
  if (N == 0) return 1;
  auto xlx = [](long double v) { return v > 0 ? v * logl(v) : 0.0L; };
  auto cell = [&](int i, int j, int x) -> long double {
    if (llr) return xlx(x);
    if (!chisq) return lgammal(x + 1.0L);
    if (R[i] == 0 || C[j] == 0) return 0.0L;
    const long double e = (long double)R[i] * C[j] / N;
    return (x - e) * (x - e) / e;
  };
  long double Tobs = 0;
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < c; ++j) Tobs += cell(i, j, t[i][j]);
  long double gconst = xlx(N);  // G = 2 (T + gconst)
  for (int v : R) gconst -= xlx(v);
  for (int v : C) gconst -= xlx(v);
  const long double tau = chisq ? 1e-8L * std::max(fabsl(Tobs), 1.0L)
                        : llr ? 1e-8L * std::max(Tobs + gconst, 1.0L) + 1e-13L * fabsl(Tobs) : 1e-7L;
  long double lconst = -lgammal(N + 1.0L);
  for (int v : R) lconst += lgammal(v + 1.0L);
  for (int v : C) lconst += lgammal(v + 1.0L);
  long double p = 0;
  long long count = 0;
  std::vector<int> rem = R;
  Table x(r, std::vector<int>(c, 0));
  std::function<bool(int, int, int)> go = [&](int j, int i, int left) -> bool {
    if (j == c - 1) {  // last column: forced
      long double T = 0, lp = lconst;
      for (int a = 0; a < r; ++a) {
        x[a][j] = rem[a];
        for (int b = 0; b < c; ++b) { T += cell(a, b, x[a][b]); lp -= lgammal(x[a][b] + 1.0L); }
      }
      if (++count > limit) return false;
      if (T >= Tobs - tau) p += expl(lp);
      return true;
    }
    if (i == r - 1) {
      if (left > rem[i]) return true;
      x[i][j] = left; rem[i] -= left;
      const bool ok = go(j + 1, 0, C[j + 1]);
      rem[i] += left;
      return ok;
    }
    int later = 0;
    for (int a = i + 1; a < r; ++a) later += rem[a];
    for (int v = std::max(0, left - later); v <= std::min(rem[i], left); ++v) {
      x[i][j] = v; rem[i] -= v;
      const bool ok = go(j, i + 1, left - v);
      rem[i] += v;
      if (!ok) return false;
    }
    return true;
  };
  if (!go(0, 0, C[0])) return -1;
  return p;
}

static int kind_of(const char* stat) {
  return std::string(stat) == "chisq" ? 1 : std::string(stat) == "llr" ? 2 : 0;
}

static void compare(const Table& t, const char* stat, const std::string& tag) {
  const long double pe = enum_p(t, kind_of(stat));
  if (pe < 0) return;  // too many tables
  const double p1 = table_rxc(t, stat, 1).pvalue;
  const double p2 = table_rxc(t, stat, 2).pvalue;
  const double rel = std::fabs(p1 - (double)pe) / std::max((double)pe, 1e-300);
  max_rel = std::max(max_rel, rel);
  if (pe > 0) min_p = std::min(min_p, (double)pe);
  char b[400];
  std::snprintf(b, sizeof b, "%s %s enum=%.17Lg got=%.17g rel=%.3g table %s", tag.c_str(), stat, pe, p1, rel,
                show(t).c_str());
  check(rel <= 1e-11 && (pe > 0 || p1 == 0), b);
  check(std::fabs(p2 - p1) <= 1e-13 * std::max(p1, 1e-300), std::string("threads=2 ") + b);
}

int main(int argc, char** argv) {
  const int ncases = argc > 1 ? std::atoi(argv[1]) : 400;
  std::mt19937 rng(12345);

  // 1. random small tables: shapes 2..5 x 2..5, independence or association,
  //    zero rows or columns, ties
  for (int cs = 0; cs < ncases; ++cs) {
    const int r = 2 + rng() % 4, c = 2 + rng() % 4;
    const int n = 2 + rng() % (r * c <= 6 ? 60 : r * c <= 12 ? 25 : 14);
    Table t(r, std::vector<int>(c, 0));
    const int kind = rng() % 5;
    std::vector<double> pr(r), pc(c);
    for (auto& v : pr) v = 0.2 + (rng() % 100) / 50.0;
    for (auto& v : pc) v = 0.2 + (rng() % 100) / 50.0;
    if (kind == 3) pr[rng() % r] = 0;  // a zero row
    if (kind == 4) pc[rng() % c] = 0;  // a zero column
    std::discrete_distribution<int> dr(pr.begin(), pr.end()), dc(pc.begin(), pc.end());
    for (int k = 0; k < n; ++k) {
      const int i = dr(rng);
      int j = dc(rng);
      if (kind == 1 && rng() % 3) j = (i * c / r) % c;  // association: small p
      t[i][j]++;
    }
    if (kind == 2)  // many tables with the same T
      for (int i = 0; i < r; ++i)
        for (int j = 0; j < c; ++j) t[i][j] = (i + j) % 2 ? 2 : 1;
    compare(t, "prob", "random " + std::to_string(r) + "x" + std::to_string(c));
    compare(t, "chisq", "random " + std::to_string(r) + "x" + std::to_string(c));
    compare(t, "llr", "random " + std::to_string(r) + "x" + std::to_string(c));
  }

  // 1b. equal row totals: the two listings of a run of equal rows (run_option)
  //     against enumeration (small tables), and against each other and the
  //     direct tails (3 x 3 tables with N up to 6000)
  for (int cs = 0; cs < ncases / 2; ++cs) {
    const bool big = cs % 10 == 0;
    const int r = 3 + (big ? 0 : rng() % 2), c = r == 4 ? 4 : 3 + (big ? 0 : rng() % 2);
    const int m = big ? 200 + rng() % 1800 : 2 + rng() % (r * c == 9 ? 8 : 4);
    Table t(r, std::vector<int>(c, 0));
    for (int i = 0; i < r; ++i)
      for (int q = 0; q < m; ++q) t[i][rng() % 3 ? rng() % c : 0]++;
    for (const char* stat : {"prob", "chisq"}) {
      double p[3];
      for (int o = 0; o < 3; ++o) {
        detail_rxc::run_option = o;
        p[o] = table_rxc(t, stat).pvalue;
        if (!big) compare(t, stat, "equal rows, option " + std::to_string(o));
      }
      detail_rxc::run_option = 0;
      tail_method_option = TailMethod::Direct;
      const double pd = table_rxc(t, stat).pvalue;
      tail_method_option = TailMethod::Auto;
      for (double v : {p[1], p[2], pd}) {
        ++checks;
        if (!(std::fabs(v - p[0]) <= 1e-9 * p[0])) {
          ++failures;
          std::printf("FAIL equal rows %s: %.17g %.17g %.17g, direct %.17g\n", stat, p[0], p[1], p[2], pd);
        }
      }
    }
  }

  // 2. fixed cases: ties, the mode (p = 1), extreme tables (small p), 2 x k, k x 2
  const std::vector<Table> fixed = {
      {{1, 1}, {1, 1}},
      {{2, 0}, {0, 2}},
      {{3, 3, 3}, {3, 3, 3}, {3, 3, 3}},
      {{5, 0, 0}, {0, 5, 0}, {0, 0, 5}},
      {{10, 0, 0, 0}, {0, 10, 0, 0}, {0, 0, 10, 0}},
      {{1, 2, 3, 4}, {4, 3, 2, 1}},
      {{7, 1}, {1, 7}, {4, 4}, {0, 3}},
      {{12, 0, 1}, {0, 11, 2}, {1, 1, 9}},
      {{4, 4, 4, 4}, {4, 4, 4, 4}, {4, 4, 4, 4}},
      {{6, 0, 0, 0, 0}, {0, 6, 0, 0, 0}, {0, 0, 6, 0, 0}, {1, 1, 1, 1, 1}},
  };
  for (auto& t : fixed) {
    compare(t, "prob", "fixed");
    compare(t, "chisq", "fixed");
  }

  // 2b. table_2xk (k >= 6 uses table_rxc) against enumeration
  for (int cs = 0; cs < ncases / 4; ++cs) {
    const int k = 2 + rng() % 8, n = 4 + rng() % (k <= 4 ? 60 : 24);
    Table t(2, std::vector<int>(k, 0));
    for (int q = 0; q < n; ++q) t[rng() % 2][rng() % k]++;
    for (auto& row : t)  // each sample needs one observation
      if (std::all_of(row.begin(), row.end(), [](int v) { return v == 0; })) row[0] = 1;
    for (const char* stat : {"prob", "chisq", "llr"}) {
      const long double pe = enum_p(t, kind_of(stat));
      if (pe < 0) continue;
      const double p = table_2xk(t[0], t[1], stat).pvalue;
      const double rel = std::fabs(p - (double)pe) / std::max((double)pe, 1e-300);
      max_rel = std::max(max_rel, rel);
      check(rel <= 1e-11, std::string("table_2xk ") + stat + " " + show(t));
    }
  }

  // 2b'. one-sided test of Fisher (2 x 2) against the sum of the hypergeometric law,
  //      and the statistic G of the result
  for (int cs = 0; cs < ncases; ++cs) {
    Table t(2, std::vector<int>(2));
    for (auto& row : t)
      for (auto& v : row) v = rng() % (cs % 4 == 0 ? 200 : 15);
    const int c0 = t[0][0] + t[1][0], c1 = t[0][1] + t[1][1], s = t[0][0] + t[0][1], N = c0 + c1;
    long double less = 0, greater = 0;
    for (int v = std::max(0, s - c1); v <= std::min(c0, s); ++v) {
      const long double lp = lgammal(c0 + 1.0L) - lgammal(v + 1.0L) - lgammal(c0 - v + 1.0L) +
                             lgammal(c1 + 1.0L) - lgammal(s - v + 1.0L) - lgammal(c1 - s + v + 1.0L) -
                             (lgammal(N + 1.0L) - lgammal(s + 1.0L) - lgammal(N - s + 1.0L));
      if (v <= t[0][0]) less += expl(lp);
      if (v >= t[0][0]) greater += expl(lp);
    }
    if (N == 0 || s == 0 || s == N || c0 == 0 || c1 == 0) less = greater = 1;
    const double pl = table_2xk(t[0], t[1], "prob", 0, "less").pvalue;
    const double pg = table_2xk(t[0], t[1], "prob", 0, "greater").pvalue;
    const double rl = std::fabs(pl - (double)less) / (double)less, rg = std::fabs(pg - (double)greater) / (double)greater;
    max_rel = std::max(max_rel, std::max(rl, rg));
    check(rl <= 1e-11 && rg <= 1e-11, "one-sided Fisher " + show(t));
    if (N > 0 && s > 0 && s < N && c0 > 0 && c1 > 0) {
      long double G = 0;
      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
          const long double e = (long double)(i ? N - s : s) * (j ? c1 : c0) / N;
          if (t[i][j] > 0) G += 2 * t[i][j] * logl(t[i][j] / e);
        }
      const double g = table_2xk(t[0], t[1], "llr").statistic;
      check(std::fabs(g - (double)G) <= 1e-9 * std::max(1.0L, G), "statistic G " + show(t));
    }
  }

  // 2c. small p-values (down to 1e-40) against enumeration: r x c and 2 x k
  {
    const std::vector<Table> small = {
        {{30, 0, 0}, {0, 30, 0}, {0, 0, 30}},
        {{25, 2, 1}, {1, 24, 3}, {0, 2, 22}},
        {{40, 3, 0}, {2, 35, 5}, {1, 1, 30}},
        {{20, 0, 1, 0}, {0, 18, 0, 2}, {1, 0, 19, 0}},
        {{60, 2, 0}, {1, 70, 55}},
        {{300, 10}, {12, 280}},
        {{90, 5, 3, 1}, {2, 80, 60, 70}},
        {{40, 1, 2, 30, 0}, {0, 35, 30, 1, 25}},
    };
    for (auto& t : small) {
      for (const char* stat : {"prob", "chisq"}) {
        const long double pe = enum_p(t, std::string(stat) == "chisq", 20000000);
        if (pe < 0) continue;
        const double p = t.size() == 2 ? table_2xk(t[0], t[1], stat).pvalue : table_rxc(t, stat).pvalue;
        const double rel = std::fabs(p - (double)pe) / std::max((double)pe, 1e-300);
        max_rel = std::max(max_rel, rel);
        if (pe > 0) min_p = std::min(min_p, (double)pe);
        char b[300];
        std::snprintf(b, sizeof b, "small p %s enum=%.17Lg got=%.17g %s", stat, pe, p, show(t).c_str());
        check(rel <= 1e-11, b);
      }
    }
  }

  // 2d. 2 x 2 with a large n: R fisher.test gives 6.111927588230799e-75
  {
    const double p = table_2xk({1364, 531}, {2470408, 2342957}, "prob").pvalue;
    check(std::fabs(p - 6.111927588230799e-75) <= 1e-9 * 6.111927588230799e-75, "2 x 2, n = 4815260");
  }

  // 2e. the certified bound of a stopped search (log_bound) is >= p
  for (int cs = 0; cs < ncases; ++cs) {
    const int r = 2 + rng() % 3, c = 2 + rng() % 3, n = 5 + rng() % 60;
    Table t(r, std::vector<int>(c, 0));
    for (int q = 0; q < n; ++q) {
      const int i = rng() % r;
      t[i][(rng() % 3) ? i % c : rng() % c]++;
    }
    std::vector<int> R(r, 0), C(c, 0);
    int N = 0;
    for (int i = 0; i < r; ++i)
      for (int j = 0; j < c; ++j) { R[i] += t[i][j]; C[j] += t[i][j]; N += t[i][j]; }
    if (std::count(R.begin(), R.end(), 0) || std::count(C.begin(), C.end(), 0)) continue;
    for (const char* stat : {"prob", "chisq"}) {
      const bool chisq = std::string(stat) == "chisq";
      double A = -std::lgamma(N + 1.0), Tobs = 0, lp = 0;
      for (int v : R) A += std::lgamma(v + 1.0);
      for (int v : C) A += std::lgamma(v + 1.0);
      lp = A;
      for (int i = 0; i < r; ++i)
        for (int j = 0; j < c; ++j) {
          const double e = double(R[i]) * C[j] / N;
          Tobs += chisq ? (t[i][j] - e) * (t[i][j] - e) / e : 0.0;
          lp -= std::lgamma(t[i][j] + 1.0);
        }
      const double lim = chisq ? Tobs - 1e-8 * std::max(Tobs, 1.0) : 0.0;
      const double lb = detail_rxc::log_bound(R, C, N, A, chisq, lp, lim);
      const double p = table_rxc(t, stat).pvalue;
      check(lb >= std::log(p) - 1e-9, std::string("log_bound >= log p, ") + stat + " " + show(t));
    }
  }

  // 2f. table_rxc when the exact search is stopped at many points (a small
  //     limit of the number of transitions): p_lower <= p <= p_upper, for p
  //     from 1 to below 1e-12
  {
    const size_t limit0 = detail_rxc::max_transitions;
    int stopped = 0, two = 0, fourier = 0;
    double pmin = 1, pmax = 0;
    for (int cs = 0; cs < ncases; ++cs) {
      const int r = 2 + rng() % 3, c = 3 + rng() % 3, n = 8 + rng() % 70, as = rng() % 5;
      Table t(r, std::vector<int>(c, 0));
      for (int q = 0; q < n; ++q) {
        const int i = rng() % r;
        t[i][(int)(rng() % 5) < as ? i % c : rng() % c]++;
      }
      for (const char* stat : {"prob", "chisq"}) {
        const double p = table_rxc(t, stat).pvalue;
        detail_rxc::max_transitions = cs % 3 == 0 ? 0 : cs % 3 == 1 ? 5 : 50;
        const TestResult b = table_rxc(t, stat, 1, cs % 50 == 0 ? 0.0 : 0.02);
        detail_rxc::max_transitions = limit0;
        char msg[400];
        std::snprintf(msg, sizeof msg, "stopped search %s [%.17g, %.17g] p %.17g (%s) %s", stat, b.p_lower, b.p_upper, p,
                      b.note.c_str(), show(t).c_str());
        check(b.p_lower <= p * (1 + 1e-9) && p <= b.p_upper * (1 + 1e-9) && b.p_lower <= b.p_upper &&
                  b.pvalue == b.p_upper, msg);
        if (b.exact) continue;
        ++stopped;
        two += b.p_lower > 0;
        fourier += b.note.find("fourier") != std::string::npos;
        pmin = std::min(pmin, p); pmax = std::max(pmax, p);
      }
    }
    std::printf("stopped searches: %d (p_lower > 0: %d, Fourier method: %d), p from %.3g to %.3g\n", stopped, two,
                fourier, pmin, pmax);
  }

  // 2g. bounds of rxc_bounds.hpp against full enumeration (long double) on
  //     the sorted table of the network: E[e^{sT} 1_G] (Young's inequality),
  //     the characteristic function chi(w) within its error bound (also with
  //     heavy aliasing), and the intervals of the two methods (Young's bound
  //     alone, small lattices, few frequencies)
  {
    namespace B = detail_rxcb;
    int ntab = 0;
    for (int cs = 0; cs < ncases / 2; ++cs) {
      const int r = 2 + rng() % 3, c = 2 + rng() % 3, n = 4 + rng() % 50;
      Table t(r, std::vector<int>(c, 0));
      const int kind = rng() % 3;
      for (int q = 0; q < n; ++q) {
        const int i = rng() % r;
        t[i][kind == 1 && rng() % 2 ? i % c : rng() % c]++;
      }
      for (const char* stat : {"chisq", "prob"}) {
        long long tot = 0;
        for (auto& row : t)
          for (int v : row) tot += v;
        detail_rxc::Net N;
        double statistic = 0;
        if (!detail_rxc::setup_net(t, std::string(stat) == "chisq", 1, tot, N, statistic)) continue;
        B::Prob P = detail_rxc::bounds_problem(N);
        const double Bw = 3 + rng() % 12;  // narrow windows: G matters
        const B::Grid G = B::make_windows(P, Bw);
        // enumeration: p, P(G), E[e^{sT} 1_G] for a few s, chi(w) on G
        const std::vector<double> ss = {-1.0, -0.3, 0.1, 0.3, 0.45};
        const double w = 0.37;
        long double pex = 0, pG = 0, pnotG = 0;
        std::vector<long double> mg(ss.size(), 0.0L);
        long double chr = 0, chi = 0;
        long double lconst = -lgammal(N.N + 1.0L);
        for (int v : N.R) lconst += lgammal(v + 1.0L);
        for (int v : N.C) lconst += lgammal(v + 1.0L);
        std::vector<int> rem = N.R;
        Table x(N.r, std::vector<int>(N.c, 0));
        long long count = 0;
        std::function<bool(int, int, int)> go = [&](int j, int i, int left) -> bool {
          if (j == N.c - 1) {
            long double T = 0, lp = lconst;
            bool inG = true;
            for (int a = 0; a < N.r; ++a) {
              x[a][j] = rem[a];
              for (int b = 0; b < N.c; ++b) {
                T += N.g[a][b][x[a][b]];
                lp -= lgammal(x[a][b] + 1.0L);
                const B::Win& wn = G.at(a, b);
                if (x[a][b] < wn.lo || x[a][b] > wn.hi) inG = false;
              }
            }
            if (++count > 2000000) return false;
            const long double pr = expl(lp);
            if (T >= N.lim) pex += pr;
            if (!inG) pnotG += pr;
            if (inG) {
              pG += pr;
              for (size_t q = 0; q < ss.size(); ++q) mg[q] += expl(lp + ss[q] * T);
              chr += pr * cosl(w * T);
              chi += pr * sinl(w * T);
            }
            return true;
          }
          if (i == N.r - 1) {
            if (left > rem[i]) return true;
            x[i][j] = left; rem[i] -= left;
            const bool ok = go(j + 1, 0, N.C[j + 1]);
            rem[i] += left;
            return ok;
          }
          int later = 0;
          for (int a = i + 1; a < N.r; ++a) later += rem[a];
          for (int v = std::max(0, left - later); v <= std::min(rem[i], left); ++v) {
            x[i][j] = v; rem[i] -= v;
            const bool ok = go(j, i + 1, left - v);
            rem[i] += v;
            if (!ok) return false;
          }
          return true;
        };
        if (!go(0, 0, N.C[0])) continue;
        ++ntab;
        char msg[400];
        std::snprintf(msg, sizeof msg, "%s B=%.0f p=%.6Lg P(G)=%.6Lg eps=%.3g %s", stat, Bw, pex, pG, G.eps,
                      show(t).c_str());
        // the mass of the tables not in G, summed directly (1 - P(G) has the
        // rounding of the whole sum: long double is double on some machines)
        check(pnotG <= G.eps * (1 + 1e-9) + 1e-14, std::string("eps_G >= P(not G): ") + msg);
        for (size_t q = 0; q < ss.size(); ++q) {
          if (mg[q] <= 0) continue;
          const double lm = (double)logl(mg[q]);
          B::Tilt tl;
          B::fit_tilt(P, G, ss[q], tl);
          const double yl = B::young_log(P, G, tl, ss[q]);
          check(yl >= lm - 1e-9 * (std::fabs(lm) + 1), std::string("Young >= E[e^{sT} 1_G]: ") + msg);
        }
        {  // characteristic function on G
          B::Tilt t0;
          B::fit_tilt(P, G, 0.0, t0);
          for (double delta : {1e-6, 0.3, 1.0}) {  // delta 0.3 and 1: small periods, heavy aliasing
            B::Lattice L;
            if (!B::plan_best(P, G, t0, delta, 1 << 16, L)) continue;
            const B::View V{&P, L.rows};
            B::Norms A;
            const B::Factors F0 = B::char_factors(P, G, t0, 0.0, V);
            const B::LatVal r0 = B::lattice_conv(L, G, F0, A, true);
            double ew = 0;
            const double lw0 = B::log_w0(P, t0, &ew);
            const double scale = std::exp(F0.shift - lw0);
            const double v0 = scale * std::exp(ew + 1e-12) * (r0.val.real() + r0.err);
            check(v0 >= (double)pG - 1e-12, std::string("lattice sum for z = 0 >= P(G): ") + msg);
            if (delta < 1e-3) check(v0 <= (double)pG + 0.05, std::string("lattice sum for z = 0 close to P(G): ") + msg);
            const double alias = std::max(0.0, v0 - (1 - G.eps));
            const B::Factors F = B::char_factors(P, G, t0, w, V);
            const B::LatVal r = B::lattice_conv(L, G, F, A, false);
            const std::complex<double> cv = scale * r.val * std::complex<double>(std::cos(F.phase), std::sin(F.phase));
            const double e = scale * std::exp(ew + 1e-12) * r.err + alias + std::abs(cv) * (1e-10 + F.phase_err) + 1e-14;
            const double dist = std::abs(cv - std::complex<double>((double)chr, (double)chi));
            check(dist <= e, std::string("chi(w) within its error bound: ") + msg);
            if (alias < 1e-9) check(dist <= 1e-8, std::string("chi(w) close (no aliasing): ") + msg);
          }
        }
        // the intervals: Young's bound alone, then with the Fourier method
        // (also with a small lattice and few frequencies)
        for (int mode = 0; mode < 3; ++mode) {
          B::Options o;
          o.hmax = mode == 2 ? 8 : 64;
          o.nmax = mode == 2 ? 256 : (1 << 16);
          o.fourier_min = 0;
          B::Bounds bb;
          if (mode == 0) B::young_bounds(P, bb);
          else bb = B::tail_bounds(P, o);
          char m2[500];
          std::snprintf(m2, sizeof m2, "bounds, mode %d [%.10g, %.10g] (%s) %s", mode, bb.lo, bb.hi, bb.how().c_str(), msg);
          check(bb.lo <= (double)pex * (1 + 1e-9) + 1e-300 && (double)pex <= bb.hi * (1 + 1e-9) + 1e-300 &&
                    bb.lo <= bb.hi * (1 + 1e-12) + 1e-300,
                m2);
        }
      }
    }
    std::printf("bounds of rxc_bounds.hpp: %d tables enumerated\n", ntab);
    // Vaaler: S- <= indicator of the arc (1/2 at the ends) <= S+ on a fine grid
    for (int H : {1, 4, 13, 64}) {
      for (double al : {0.0, 0.137, 0.5, 0.91}) {
        const double be = std::min(1.0, al + 0.31 + 0.2 * (H % 3));
        double worst = 0;
        const int ng = 4000;
        for (int k = 0; k < ng; ++k) {
          const double y = (k + 0.5) / ng;
          double sp = be - al + 1.0 / (H + 1), sm = be - al - 1.0 / (H + 1);
          for (int m = 1; m <= H; ++m) {
            const std::complex<double> e = std::exp(std::complex<double>(0, 2 * M_PI * m * y));
            sp += 2 * (B::vaaler_coef(m, H, al, be, true) * e).real();
            sm += 2 * (B::vaaler_coef(m, H, al, be, false) * e).real();
          }
          const double in = (y > al && y < be) ? 1.0 : 0.0;
          worst = std::max(worst, std::max(in - sp, sm - in));
        }
        char msg[200];
        std::snprintf(msg, sizeof msg, "Vaaler S- <= 1_arc <= S+ (H=%d, arc [%g, %g]): worst %.3g", H, al, be, worst);
        check(worst <= 1e-12, msg);
      }
    }
  }

  // 2h. table_rxc with a time limit on tables whose exact search stops:
  //     the certified interval contains the exact p (computed without limit)
  {
    const std::vector<Table> hard = {
        {{20, 14, 9, 5}, {12, 19, 8, 9}, {7, 10, 16, 8}, {4, 9, 7, 13}},
        {{25, 10, 6}, {14, 22, 9}, {9, 11, 18}, {5, 8, 12}},
        {{30, 12, 8, 4, 2}, {11, 20, 9, 7, 3}, {6, 9, 15, 8, 6}},
    };
    for (auto& t : hard)
      for (const char* stat : {"chisq", "prob"}) {
        const TestResult ex = table_rxc(t, stat);
        const TestResult bd = table_rxc(t, stat, 1, 0.02);
        char msg[300];
        std::snprintf(msg, sizeof msg, "table_rxc max_seconds 0.02 %s: exact %.10g in [%.10g, %.10g] (%s) %s", stat,
                      ex.pvalue, bd.p_lower, bd.p_upper, bd.note.c_str(), show(t).c_str());
        check(bd.exact ? std::fabs(bd.pvalue - ex.pvalue) <= 1e-9 * ex.pvalue
                       : (bd.p_lower <= ex.pvalue * (1 + 1e-9) && ex.pvalue <= bd.p_upper * (1 + 1e-9)),
              msg);
      }
  }

  // 3. degenerate tables: one row or one column left after dropping the zeros
  for (const Table& t : std::vector<Table>{{{0, 0, 0}, {1, 2, 3}}, {{0, 4}, {0, 5}, {0, 1}}, {{0, 0}, {0, 0}}}) {
    for (const char* stat : {"prob", "chisq"}) {
      const TestResult res = table_rxc(t, stat);
      check(res.pvalue == 1.0, std::string("degenerate p = 1, ") + stat + " " + show(t));
    }
  }

  // 4. errors and time limit
  auto throws = [](std::function<void()> f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
  };
  check(throws([] { table_rxc({{1, 2}}, "prob"); }), "one row: invalid_argument");
  check(throws([] { table_rxc({{1}, {2}}, "prob"); }), "one column: invalid_argument");
  check(throws([] { table_rxc({{1, 2}, {3}}, "prob"); }), "ragged: invalid_argument");
  check(throws([] { table_rxc({{1, -2}, {3, 4}}, "prob"); }), "negative: invalid_argument");
  check(throws([] { table_rxc({{1, 2}, {3, 4}}, "g"); }), "stat: invalid_argument");
  {
    Table big(6, std::vector<int>(6, 40));
    big[0][0] = 55;
    // time limit: a certified bound, not exact
    const TestResult res = table_rxc(big, "prob", 1, 0.05);
    check(!res.exact && res.p_lower <= res.p_upper && res.pvalue == res.p_upper,
          "6x6 n=1455 with max_seconds = 0.05: bound result");
    check(res.note.find("lattice too large") != std::string::npos,
          "6x6 n=1455: no lattice of the Fourier method fits, got " + res.note);
    // 15 coordinates: the number of points of the lattice is above 2^64
    Table t516(5, std::vector<int>(16));
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 16; ++j) t516[i][j] = 1000 + (7 * i + 3 * j) % 11;
    const TestResult big2 = table_rxc(t516, "chisq", 1, 0.05);
    check(!big2.exact && big2.p_lower <= big2.p_upper && big2.note.find("lattice too large") != std::string::npos,
          "5x16 n=80000: no lattice of the Fourier method fits, got " + big2.note);
  }

  // 5. transpose gives the same p-value
  {
    Table t = {{3, 1, 4, 1, 5}, {9, 2, 6, 5, 3}, {5, 8, 9, 7, 9}};
    Table tt(5, std::vector<int>(3));
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 5; ++j) tt[j][i] = t[i][j];
    for (const char* stat : {"prob", "chisq"}) {
      const double a = table_rxc(t, stat).pvalue, b = table_rxc(tt, stat).pvalue;
      check(std::fabs(a - b) <= 1e-13 * a, std::string("transpose ") + stat);
    }
  }

  std::printf("%d checks, %d failures; max relative error %.3g; smallest p checked %.3g\n", checks, failures, max_rel,
              min_p);
  return failures;
}
