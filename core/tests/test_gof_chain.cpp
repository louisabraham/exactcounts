// Checks the certified bounds of the chain (multinomial.hpp, method "dp")
// against exact p-values on random small cases: the bounds must contain the
// exact p-value. The bins are checked with the direct sums (run) and with one
// FFT per step (run_fft). Reference: full enumeration when the outcomes are few, else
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
  int n_lists = 0, n_lists_exact = 0, n_fft = 0;
  double max_rel_width = 0, max_ferr = 0;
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
      const double a = k <= 6 ? pvalue(p, x, stat, lam, "bypass").pvalue : b;
      if (!(std::abs(a - b) <= 1e-9 * std::max(a, b) + 1e-15)) {
        ++n_skip;
        continue;
      }
      ref = b;
      ++n_agree;
    }
    if (ref < 1e-6) ++n_small;
    // chain with its default refinement (time limit 0.03 s)
    const PValueResult r = pvalue(p, x, stat, lam, "dp", 0.0, 1e-8, 0.03);
    check(r.pvalue == r.p_upper && r.method == "dp", std::string(what) + " chain flags");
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
    // the bins with one FFT per step (run_fft): the same bounds as its direct sums, up
    // to the bound of the rounding error of the FFT, and they contain the p-value
    {
      GofChain ch(stabilize_probs(p), x, stat, lam, 1e-8, rng() % 4 == 0 ? z : 12.0);
      const int Gf = rng() % 2 ? G : 64 << (rng() % 6);
      int64_t work = 0;
      Deadline none;
      double ferr = 0, ferr2 = 0;
      const auto bf = ch.run_fft(Gf, work, none, 1, &ferr);
      const auto bd = ch.run_fft(Gf, work, none, 2, &ferr2);
      const auto bo = ch.run(Gf, work, none);
      ++n_fft;
      max_ferr = std::max(max_ferr, ferr);
      // the rounding of the FFT moves each bound by at most ferr, and ferr is subtracted
      // from p_lower and added to p_upper; the direct sums of run_fft are in the
      // bounds of run (the same bins; run_fft puts the tail outside the band in p_lower,
      // where run puts it in the cut mass, and cuts no cell)
      const bool same = std::abs(bf.first - bd.first) <= 2 * ferr + 1e-9 * bd.first + 1e-300 &&
                        std::abs(bf.second - bd.second) <= 2 * ferr + 1e-9 * bd.second + 1e-300;
      const bool same_run = bd.first >= bo.first * (1 - 1e-9) && bd.second <= bo.second * (1 + 1e-9);
      if (!contains(bf.first, bf.second, ref) || !same || !same_run)
        std::printf("  %s run_fft G=%d: ref %.17g, fft [%.17g, %.17g] (err %.3g), direct [%.17g, "
                    "%.17g], run [%.17g, %.17g]\n",
                    what, Gf, ref, bf.first, bf.second, ferr, bd.first, bd.second, bo.first,
                    bo.second);
      check(contains(bf.first, bf.second, ref), std::string(what) + " run_fft contains");
      check(same, std::string(what) + " run_fft within its error bound");
      check(same_run, std::string(what) + " run_fft direct sums in the bounds of run");
      check(ferr2 == 0.0 && ferr >= 0.0 && ferr < 1e-9, std::string(what) + " run_fft error");
    }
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
    const PValueResult r = pvalue(p, x, "chisq", 2.0 / 3.0, "dp");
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
      const PValueResult u = pvalue(p, x, "chisq", 2.0 / 3.0, "dp", 0.0, 1e-13);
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
    check(r.exact && r.method == "bypass" && r.p_lower == r.pvalue, "auto exact when fast");
  }
  // auto with a time limit: chain when the exact method is too slow (k = 9, n = 7683)
  {
    Vec p(9);
    for (int d = 1; d <= 9; ++d) p[d - 1] = std::log10(1.0 + 1.0 / d);
    const IVec x{1146, 612, 457, 393, 274, 259, 216, 199, 175};
    const PValueResult r = pvalue(p, x, "chisq", 2.0 / 3.0, "auto", 0.0, 1e-8, 5.0);
    check(!r.exact && r.method == "dp" && r.p_lower > 0.3 && r.p_upper < 0.4 &&
              r.p_upper - r.p_lower < 1e-3,
          "auto uses the chain for k = 9, n = 7683");
  }
  // chain_bounds with the FFT for all the runs, and with the automatic choice: certified
  // bounds that contain the exact p-value (meet in the middle), for p from about 0.5 to
  // about 1e-9, and 2 x k tables are not concerned (multinomial law only)
  for (int it = 0; it < 24; ++it) {
    const int k = 5 + it % 3;
    const int n = 200 + 150 * (it % 5);
    Vec p(k);
    for (int i = 0; i < k; ++i) p[i] = 1.0 + 0.4 * i + 0.1 * (it % 4);
    double s = 0;
    for (double v : p) s += v;
    for (double &v : p) v /= s;
    IVec x(k, 0);
    int tot = 0;
    for (int i = 0; i < k; ++i) tot += (x[i] = static_cast<int>(n * p[i]));
    x[k - 1] += n - tot;
    const int d = static_cast<int>(std::lround((it % 4) * 0.9 * std::sqrt(n * p[0])));
    x[0] += d;
    x[k - 1] -= d;
    const std::string stat = stats[it % 4];
    const double ref = pvalue(p, x, stat, 2.0 / 3.0, "mitm").pvalue;
    char what[160];
    std::snprintf(what, sizeof what, "chain_bounds fft k=%d n=%d %s ref=%.3g", k, n, stat.c_str(),
                  ref);
    for (int mode : {1, -1}) {
      const ChainResult c =
          chain_bounds(stabilize_probs(p), x, stat, 2.0 / 3.0, 1e-8, 0.0, 1e-3, 0, 12.0, mode);
      if (!contains(c.lower, c.upper, ref))
        std::printf("  %s mode %d: [%.17g, %.17g]\n", what, mode, c.lower, c.upper);
      check(contains(c.lower, c.upper, ref), std::string(what) + " contains");
      if (mode == 1 && c.grid > 0)
        check(c.fft && (c.grid & (c.grid - 1)) == 0, std::string(what) + " fft runs, grid 2^m");
    }
  }
  // Refinement at the memory limit: with a small limit, the grids stop at what
  // fits (not at the first grid that does not fit), and the bounds still hold
  {
    int n_mem = 0;
    for (int it = 0; it < 8; ++it) {
      const int k = 5 + it % 2, n = 300 + 100 * (it % 3);
      Vec p(k);
      for (int i = 0; i < k; ++i) p[i] = 1.0 + 0.3 * i + 0.1 * (it % 3);
      double s = 0;
      for (double v : p) s += v;
      for (double &v : p) v /= s;
      IVec x(k, 0);
      int tot = 0;
      for (int i = 0; i < k; ++i) tot += (x[i] = static_cast<int>(n * p[i]));
      x[k - 1] += n - tot;
      const int d = static_cast<int>(std::lround((1 + it % 3) * 0.8 * std::sqrt(n * p[0])));
      x[0] += d;
      x[k - 1] -= d;
      const std::string stat = it % 2 ? "prob" : "chisq";
      const double ref = pvalue(p, x, stat, 2.0 / 3.0, "mitm").pvalue;
      const ChainResult full =
          chain_bounds(stabilize_probs(p), x, stat, 2.0 / 3.0, 1e-8, 0.0, 1e-5, 0, 12.0, 0);
      const ChainResult lim = chain_bounds(stabilize_probs(p), x, stat, 2.0 / 3.0, 1e-8, 0.0,
                                           1e-5, 0, 12.0, 0, 60000);
      char what[160];
      std::snprintf(what, sizeof what,
                    "memory limit k=%d n=%d %s ref=%.3g: grid %d (no limit %d), [%.10g, %.10g]", k, n,
                    stat.c_str(), ref, lim.grid, full.grid, lim.lower, lim.upper);
      check(contains(lim.lower, lim.upper, ref), std::string(what) + " contains");
      if (lim.grid > 0 && lim.grid < full.grid) {
        ++n_mem;
        // the last grid used most of the memory: the next one (1.25 times) would not fit
        check(lim.grid > 2 * 256, std::string(what) + " refined past the first grids");
      }
    }
    check(n_mem >= 4, "memory limit: the limit was reached in at least 4 cases");
    std::printf("memory limit: %d of 8 cases stopped by the limit\n", n_mem);
  }
  // FFT with several strips (a small memory limit): the same bounds as with one strip
  {
    Vec p(9);
    for (int d = 1; d <= 9; ++d) p[d - 1] = std::log10(1.0 + 1.0 / d);
    const IVec x{960, 520, 420, 320, 230, 220, 190, 160, 150};
    for (const char *stat : {"chisq", "prob"}) {
      GofChain ch(stabilize_probs(p), x, stat, 2.0 / 3.0, 1e-8);
      int64_t work = 0;
      Deadline none;
      double e1 = 0, e2 = 0;
      const auto one = ch.run_fft(512, work, none, 1, &e1);
      ch.fft_cells = 1 << 17;  // N_s at most 128: several pairs of strips
      const auto many = ch.run_fft(512, work, none, 1, &e2);
      const auto dir = ch.run(512, work, none);
      char what[160];
      std::snprintf(what, sizeof what, "Benford n=3170 %s, strips: [%.10g, %.10g], one [%.10g, %.10g]",
                    stat, many.first, many.second, one.first, one.second);
      check(std::abs(one.first - many.first) <= 2 * (e1 + e2) &&
                std::abs(one.second - many.second) <= 2 * (e1 + e2) && e2 > 0,
            std::string(what) + " strips");
      check(many.first >= dir.first - 2 * e2 && many.second <= dir.second + 2 * e2,
            std::string(what) + " in the bounds of run");
    }
  }
  std::printf("run_fft: %d cases, largest error bound of the FFT %.3g\n", n_fft, max_ferr);

  // A tiny p_i with a large count: X^2 is huge, but the outcomes are few; with a
  // time limit, "auto" must still run the exact method (the predicted time of the
  // ellipsoid was capped by the number of all the outcomes, 2026-12-20).
  {
    const Vec p{1.1368683772161603e-13, 0.05034299606700188, 0.540806556232269, 0.07044732631493389,
                0.16541066282638894, 0.04610851205495692, 0.05206300818758791, 0.07482093831674774};
    const IVec x{24, 0, 0, 0, 0, 0, 0, 0};
    const PValueResult a = pvalue(p, x, "chisq", 2.0 / 3.0, "auto", 0.0, 1e-8, 60.0);
    const PValueResult b = pvalue(p, x, "chisq", 2.0 / 3.0, "mitm");
    check(a.exact && std::abs(a.pvalue - b.pvalue) <= 1e-12 * b.pvalue && b.pvalue < 1e-300,
          "tiny p_i with a large count: exact with a time limit");
  }
  std::printf("%d checks, %d failures; reference: %d by enumeration, %d by mitm (and rows), %d "
              "skipped; %d with p < 1e-6; %d tiny grids; largest relative width (p > 1e-3, "
              "n >= 100) %.3g; chain exact (lists) in %d cases; %d complete runs of the lists\n",
              checks, failures, n_enum, n_agree, n_skip, n_small, n_tiny_grid, max_rel_width,
              n_lists_exact, n_lists);
  return failures;
}
