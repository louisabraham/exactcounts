// Checks the certified bounds of the chain (multinomial.hpp, method "chain")
// against exact p-values on random small cases: the bounds must contain the
// exact p-value. Reference: full enumeration when the outcomes are few, else
// the rows and mitm methods when they agree (k <= 6), else mitm.
// Build: c++ -O2 -std=c++17 -Wall -Wextra -I core core/tests/test_gof_chain.cpp -o /tmp/test_gof_chain
// Exit code: number of failed checks (0 = all passed).
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include "exactcounts/multinomial.hpp"

using namespace exactcounts::multinomial;
using Vec = std::vector<double>;
using IVec = std::vector<int>;

static int failures = 0, checks = 0;

static void check(bool ok, const std::string &what) {
  ++checks;
  if (!ok) {
    ++failures;
    std::printf("FAIL %s\n", what.c_str());
  }
}

static double log_count(int n, int k) {  // log C(n + k - 1, k - 1)
  return std::lgamma(n + k + 0.0) - std::lgamma(k + 0.0) - std::lgamma(n + 1.0);
}

// P(T >= T(x) - rtol max(|T(x)|, 1)) by enumeration, with the terms of
// StatTerms (p normalized).
static double enum_pvalue(const Vec &p, const IVec &x, const std::string &stat,
                          double lam, double rtol) {
  const int k = static_cast<int>(p.size());
  int n = 0;
  for (int v : x) n += v;
  StatTerms tt;
  tt.init(stat, p.data(), k, n, lam);
  double tobs = tt.offset;
  for (int i = 0; i < k; ++i) tobs += tt(i, x[i]);
  const double t = tobs - rtol * std::max(std::abs(tobs), 1.0);
  std::vector<long double> lp(k);
  for (int i = 0; i < k; ++i) lp[i] = std::log(static_cast<long double>(p[i]));
  const long double lfn = std::lgamma(static_cast<long double>(n) + 1);
  long double tail = 0;
  IVec y(k, 0);
  std::function<void(int, int, double, long double)> rec = [&](int c, int left, double T,
                                                               long double lpr) {
    if (c == k - 1) {
      const double Tf = T + tt(c, left);
      if (Tf >= t)
        tail += std::exp(lpr + left * lp[c] - std::lgamma(static_cast<long double>(left) + 1));
      return;
    }
    for (int v = 0; v <= left; ++v)
      rec(c + 1, left - v, T + tt(c, v),
          lpr + v * lp[c] - std::lgamma(static_cast<long double>(v) + 1));
  };
  rec(0, n, tt.offset, lfn);
  return static_cast<double>(tail);
}

static bool contains(double lo, double hi, double p) {
  return lo <= p * (1 + 1e-9) && p <= hi * (1 + 1e-9) && lo <= hi;
}

int main() {
  std::mt19937 rng(12345);
  const char *stats[] = {"chisq", "llr", "cressie_read", "prob"};
  const double lams[] = {2.0 / 3.0, -0.5, 2.0, 0.3};
  int n_enum = 0, n_agree = 0, n_skip = 0, n_small = 0, n_tiny_grid = 0;
  int n_lists = 0, n_lists_exact = 0;
  double max_rel_width = 0;
  for (int it = 0; it < 300; ++it) {
    const int k = 3 + static_cast<int>(rng() % 7);  // 3 .. 9
    const int n = 5 + static_cast<int>(rng() % (k <= 5 ? 300 : k <= 7 ? 150 : 100));
    Vec p(k);
    for (double &v : p) v = 0.05 + std::uniform_real_distribution<>(0, 1)(rng);
    if (rng() % 3 == 0) p[rng() % k] *= 0.02;
    double s = 0;
    for (double v : p) s += v;
    for (double &v : p) v /= s;
    // counts from a perturbed p: p-values from about 1 down to 1e-12 and below
    Vec q = p;
    const double strength = 0.25 * (rng() % 6);
    for (double &v : q) v *= std::exp(strength * std::normal_distribution<>(0, 1)(rng));
    std::discrete_distribution<int> dd(q.begin(), q.end());
    IVec x(k, 0);
    for (int i = 0; i < n; ++i) ++x[dd(rng)];
    const std::string stat = stats[rng() % 4];
    const double lam = lams[rng() % 4];
    char what[256];
    std::snprintf(what, sizeof what, "it=%d k=%d n=%d %s lam=%g", it, k, n, stat.c_str(), lam);
    // reference
    double ref;
    if (log_count(n, k) < std::log(3e6)) {
      ref = enum_pvalue(p, x, stat, lam, 1e-8);
      ++n_enum;
    } else {
      const double b = pvalue(p, x, stat, lam, "mitm").pvalue;
      const double a = k <= 6 ? pvalue(p, x, stat, lam, "rows").pvalue : b;
      if (!(std::abs(a - b) <= 1e-9 * std::max(a, b) + 1e-15)) {
        ++n_skip;
        continue;
      }
      ref = b;
      ++n_agree;
    }
    if (ref < 1e-6) ++n_small;
    // chain with its default refinement (time limit 0.03 s)
    const PValueResult r = pvalue(p, x, stat, lam, "chain", 0.0, 1e-8, 0.03);
    check(r.pvalue == r.p_upper && r.method == "chain", std::string(what) + " chain flags");
    if (r.exact) {  // from the lists
      ++n_lists_exact;
      check(r.p_lower == r.p_upper && std::abs(r.pvalue - ref) <= 1e-9 * ref + 1e-300,
            std::string(what) + " chain exact");
    }
    // the lists alone, with few and with many values per state
    for (int B : {3, 40, 20000}) {
      GofChain ch(stabilize_probs(p), x, stat, lam, 1e-8);
      int64_t work = 0;
      Deadline none;
      const exactcounts::detail_ordered::ListOut l = ch.run_lists(B, work, none, 5000000);
      if (l.stopped) continue;
      ++n_lists;
      if (!contains(l.lo * (1 - 1e-10), l.hi * (1 + 1e-10), ref))
        std::printf("  %s lists B=%d: ref %.17g not in [%.17g, %.17g]\n", what, B, ref, l.lo, l.hi);
      check(contains(l.lo * (1 - 1e-10), l.hi * (1 + 1e-10), ref), std::string(what) + " lists");
      if (l.exact)
        check(std::abs(l.hi - ref) <= 1e-9 * ref + 1e-300, std::string(what) + " lists exact");
    }
    if (!contains(r.p_lower, r.p_upper, ref))
      std::printf("  %s: ref %.17g not in [%.17g, %.17g]\n", what, ref, r.p_lower, r.p_upper);
    check(contains(r.p_lower, r.p_upper, ref), std::string(what) + " chain");
    if (ref > 1e-3 && n >= 100)
      max_rel_width = std::max(max_rel_width, (r.p_upper - r.p_lower) / r.p_upper);
    // a tiny grid and a narrow band: wide bounds, still valid
    const int G = 2 + static_cast<int>(rng() % 30);
    const double z = 0.5 + 0.25 * (rng() % 12);
    const ChainResult c = chain_bounds(stabilize_probs(p), x, stat, lam, 1e-8, 0.0, 1e-3, G, z);
    ++n_tiny_grid;
    if (!contains(c.lower, c.upper, ref))
      std::printf("  %s G=%d z=%g: ref %.17g not in [%.17g, %.17g]\n", what, G, z, ref, c.lower,
                  c.upper);
    check(contains(c.lower, c.upper, ref), std::string(what) + " tiny grid");
  }
  // X^2 with a uniform p: the partial sums are on a lattice, so the lists are exact for
  // many cells and a large n (reference: mitm for k <= 8, else the bounds of the bins)
  for (int k : {6, 8, 12}) {
    const int n = k == 6 ? 600 : (k == 8 ? 400 : 300);
    Vec p(k, 1.0 / k);
    IVec x(k, 0);
    std::discrete_distribution<int> dd(p.begin(), p.end());
    for (int i = 0; i < n; ++i) ++x[dd(rng)];
    x[0] += 3 * k;  // a small p-value
    const PValueResult r = pvalue(p, x, "chisq", 2.0 / 3.0, "chain");
    char what[128];
    std::snprintf(what, sizeof what, "uniform X2 k=%d n=%d: chain %.12g", k, n + 3 * k, r.pvalue);
    // the lists are complete (grid = 0) and exact: the rounding bounds of the sums are
    // far below the tolerance of ties (rtol = 1e-8)
    check(r.grid == 0 && r.exact && r.p_lower == r.p_upper, std::string(what) + " lists exact");
    if (k <= 8) {
      const double ref = pvalue(p, x, "chisq", 2.0 / 3.0, "mitm").pvalue;
      check(std::abs(r.pvalue - ref) <= 1e-9 * ref, std::string(what) + " equal to mitm");
      // with rtol = 1e-13 the outcomes tied with the observed statistic are closer to
      // the threshold than the rounding bounds: they are the uncertain part
      const PValueResult u = pvalue(p, x, "chisq", 2.0 / 3.0, "chain", 0.0, 1e-13);
      const double ru = pvalue(p, x, "chisq", 2.0 / 3.0, "mitm", 0.0, 1e-13).pvalue;
      check(u.grid == 0 && !u.exact && contains(u.p_lower, u.p_upper, ru) &&
                u.p_upper - u.p_lower <= 0.05 * u.p_upper,
            std::string(what) + " rtol 1e-13: ties uncertain");
    }
    const ChainResult c = chain_bounds(stabilize_probs(p), x, "chisq", 2.0 / 3.0, 1e-8, 0.0, 1e-3, 4096);
    check(c.lower <= r.p_lower * (1 + 1e-9) && r.p_upper <= c.upper * (1 + 1e-9) && !c.exact &&
              c.grid == 4096,
          std::string(what) + " in the bounds of the bins");
  }
  // auto with a time limit: exact when fast
  {
    const PValueResult r = pvalue({0.2, 0.3, 0.5}, {3, 9, 8}, "chisq", 2.0 / 3.0, "auto", 0.0,
                                  1e-8, 10.0);
    check(r.exact && r.method == "rows" && r.p_lower == r.pvalue, "auto exact when fast");
  }
  // auto with a time limit: chain when the exact method is too slow (k = 9, n = 7683)
  {
    Vec p(9);
    for (int d = 1; d <= 9; ++d) p[d - 1] = std::log10(1.0 + 1.0 / d);
    const IVec x{1146, 612, 457, 393, 274, 259, 216, 199, 175};
    const PValueResult r = pvalue(p, x, "chisq", 2.0 / 3.0, "auto", 0.0, 1e-8, 5.0);
    check(!r.exact && r.method == "chain" && r.p_lower > 0.3 && r.p_upper < 0.4 &&
              r.p_upper - r.p_lower < 1e-3,
          "auto uses the chain for k = 9, n = 7683");
  }
  std::printf("%d checks, %d failures; reference: %d by enumeration, %d by mitm (and rows), %d "
              "skipped; %d with p < 1e-6; %d tiny grids; largest relative width (p > 1e-3, "
              "n >= 100) %.3g; chain exact (lists) in %d cases; %d complete runs of the lists\n",
              checks, failures, n_enum, n_agree, n_skip, n_small, n_tiny_grid, max_rel_width,
              n_lists_exact, n_lists);
  return failures;
}
