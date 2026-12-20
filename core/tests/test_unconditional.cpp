// Tests for core/exactcounts/unconditional.hpp against direct O(n1 n2) sums.
// Build: c++ -O2 -std=c++17 -Wall -Wextra -I core core/tests/test_unconditional.cpp -o /tmp/test_unconditional
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "exactcounts/unconditional.hpp"

namespace d = exactcounts::detail_unconditional;

static int failures = 0;
#define CHECK(cond, ...)                 \
  do {                                   \
    if (!(cond)) {                       \
      ++failures;                        \
      std::printf("FAIL: " __VA_ARGS__); \
      std::printf("\n");                 \
    }                                    \
  } while (0)

// Direct Fisher one-sided p-value: sum of hypergeometric pmf terms.
static double brute_fisher(int x1, int x2, int n1, int n2, bool less) {
  const int N = n1 + n2, K = x1 + x2;
  const int n = less ? n1 : n2, x = less ? x1 : x2;
  auto lc = [](int a, int b) {
    return std::lgamma(a + 1.0) - std::lgamma(b + 1.0) - std::lgamma(a - b + 1.0);
  };
  double s = 0;
  for (int j = std::max(0, n - (N - K)); j <= std::min(x, K); ++j)
    s += std::exp(lc(K, j) + lc(N - K, n - j) - lc(N, n));
  return s;
}

// Direct membership matrix, as SciPy builds it.
static std::vector<std::vector<char>> brute_set(int n1, int n2, int t00,
                                                int t01, const std::string& alt,
                                                int kind /*0 pooled,1 unpooled,2 boschloo*/) {
  std::vector<std::vector<char>> in(n1 + 1, std::vector<char>(n2 + 1, 0));
  if (kind < 2) {
    const bool pooled = kind == 0;
    const double w0 = d::wald(t00, t01, n1, n2, pooled);
    for (int i = 0; i <= n1; ++i)
      for (int j = 0; j <= n2; ++j) {
        const double w = d::wald(i, j, n1, n2, pooled);
        in[i][j] = alt == "two-sided" ? std::fabs(w) >= std::fabs(w0)
                   : alt == "less"    ? w <= w0
                                      : w >= w0;
      }
  } else {
    const bool less = alt == "less";
    const double f0 = brute_fisher(t00, t01, n1, n2, less);
    for (int i = 0; i <= n1; ++i)
      for (int j = 0; j <= n2; ++j)
        in[i][j] = brute_fisher(i, j, n1, n2, less) <= f0 * (1 + 1e-13);
  }
  return in;
}

// log C(n, k) for k = 0..n.
static std::vector<double> log_comb(int n) {
  std::vector<double> lc(n + 1);
  for (int k = 0; k <= n; ++k)
    lc[k] = std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
  return lc;
}

// Direct log P(pi) = log sum over the set of b(x1; n1, pi) b(x2; n2, pi).
static double brute_log_p(const std::vector<std::vector<char>>& in, int n1,
                          int n2, double pi) {
  const auto lc1 = log_comb(n1), lc2 = log_comb(n2);
  std::vector<double> t;
  for (int i = 0; i <= n1; ++i)
    for (int j = 0; j <= n2; ++j)
      if (in[i][j])
        t.push_back(lc1[i] + lc2[j] + (i + j) * std::log(pi) +
                    (n1 + n2 - i - j) * std::log1p(-pi));
  if (t.empty()) return d::kNegInf;
  double m = d::kNegInf;
  for (double v : t) m = std::max(m, v);
  // sort ascending for an accurate sum
  std::vector<double> e;
  for (double v : t) e.push_back(std::exp(v - m));
  std::sort(e.begin(), e.end());
  long double s = 0;
  for (double v : e) s += v;
  return m + std::log(double(s));
}

int main() {
  std::mt19937 rng(12345);
  const std::string alts[3] = {"two-sided", "less", "greater"};
  const double pis[] = {1e-3, 0.05, 0.2, 0.37, 0.5, 0.63, 0.9, 0.999};
  int ntables = 0, nsets = 0, set_mismatch = 0;
  double max_logp_err = 0, max_fisher_rel = 0, max_scan_gap = -1e300;

  // 1. Fisher p-value (log_phyper) against the direct sum.
  for (int n1 = 1; n1 <= 30; n1 += 3)
    for (int n2 = 1; n2 <= 30; n2 += 4)
      for (int x1 = 0; x1 <= n1; ++x1)
        for (int x2 = 0; x2 <= n2; ++x2)
          for (int less = 0; less < 2; ++less) {
            const double a = brute_fisher(x1, x2, n1, n2, less);
            const double b = std::exp(d::log_fisher(x1, x2, n1, n2, less));
            max_fisher_rel = std::max(max_fisher_rel, std::fabs(a - b) / a);
          }
  CHECK(max_fisher_rel < 1e-13, "fisher rel err %.3g", max_fisher_rel);

  // 2. Rejection sets and P(pi) on random small tables.
  std::uniform_int_distribution<int> un(1, 30);
  for (int rep = 0; rep < 400; ++rep) {
    const int n1 = un(rng), n2 = un(rng);
    const int t00 = std::uniform_int_distribution<int>(0, n1)(rng);
    const int t01 = std::uniform_int_distribution<int>(0, n2)(rng);
    ++ntables;
    for (int kind = 0; kind < 3; ++kind)
      for (const auto& alt : alts) {
        if (kind == 2 && alt == "two-sided") continue;
        d::RejectionSet R;
        double stat;
        if (kind < 2)
          R = d::barnard_set(n1, n2, t00, t01, alt, kind == 0, &stat);
        else
          R = d::boschloo_set(n1, n2, t00, t01, alt == "less", &stat);
        const auto in = brute_set(n1, n2, t00, t01, alt, kind);
        ++nsets;
        bool same = true;
        for (int i = 0; i <= n1; ++i)
          for (int j = 0; j <= n2; ++j)
            if (bool(in[i][j]) != R.contains(i, j)) same = false;
        if (!same) {
          ++set_mismatch;
          std::printf("set mismatch: n1=%d n2=%d t=(%d,%d) kind=%d %s\n", n1,
                      n2, t00, t01, kind, alt.c_str());
        }
        d::Evaluator f(R);
        for (double pi : pis) {
          const double a = brute_log_p(in, n1, n2, pi), b = f(pi);
          if (a == d::kNegInf && b == d::kNegInf) continue;
          max_logp_err = std::max(max_logp_err, std::fabs(a - b));
        }
        // 3. Maximizer against a fine uniform scan (20001 points).
        const double best = d::maximize_log_p(f, n1, n2, 32);
        double scan = d::kNegInf;
        for (int i = 0; i <= 20000; ++i) scan = std::max(scan, f(i / 20000.0));
        max_scan_gap = std::max(max_scan_gap, std::exp(scan) - std::exp(best));
      }
  }
  CHECK(set_mismatch == 0, "%d set mismatches", set_mismatch);
  CHECK(max_logp_err < 1e-13, "log P(pi) err %.3g", max_logp_err);
  CHECK(max_scan_gap <= 1e-12, "scan beats maximizer by %.3g", max_scan_gap);

  // 3b. Boschloo sets for larger tables: the walk along the boundary gives the
  // same set as a binary search on each row.
  {
    int walk_mismatch = 0;
    std::uniform_int_distribution<int> um(1, 400);
    for (int rep = 0; rep < 60; ++rep) {
      const int n1 = um(rng), n2 = rep % 3 == 0 ? n1 : um(rng);
      const int t00 = std::uniform_int_distribution<int>(0, n1)(rng);
      const int t01 = rep % 2 ? std::uniform_int_distribution<int>(0, n2)(rng)
                              : std::min(n2, int(double(t00) * n2 / n1 + 0.5));
      for (int less = 0; less < 2; ++less) {
        double lstat;
        const d::RejectionSet R = d::boschloo_set(n1, n2, t00, t01, less, &lstat);
        const double thr = lstat + std::log1p(1e-13);
        for (int i = 0; i <= n1; ++i) {
          auto in = [&](int j) { return d::log_fisher(i, j, n1, n2, less) <= thr; };
          const bool same = less ? R.b[i] == d::first_true(in, n2) : R.a[i] == d::last_true(in, n2);
          if (!same) ++walk_mismatch;
        }
      }
    }
    CHECK(walk_mismatch == 0, "%d Boschloo rows differ from the binary search", walk_mismatch);
  }

  // 4. Known SciPy values (docstring examples).
  {
    auto r = exactcounts::barnard({{7, 12}, {8, 3}}, "less");
    CHECK(std::fabs(r.statistic + 1.894) < 1e-3 &&
              std::fabs(r.pvalue - 0.03407) < 1e-5,
          "barnard example %.6g %.6g", r.statistic, r.pvalue);
    auto b = exactcounts::boschloo({{74, 31}, {43, 32}}, "greater");
    CHECK(std::fabs(b.statistic - 0.0483) < 1e-4 &&
              std::fabs(b.pvalue - 0.0355) < 1e-4,
          "boschloo example %.6g %.6g", b.statistic, b.pvalue);
    auto z = exactcounts::barnard({{0, 3}, {0, 4}});
    CHECK(std::isnan(z.statistic) && z.pvalue == 1.0, "empty column");
    // the maximum over the nuisance parameter is not certified: every result says so in its
    // note (the p-value is the value found, as in SciPy)
    const std::vector<std::vector<int>> t{{7, 12}, {8, 3}};
    for (const auto& u : {exactcounts::barnard(t), exactcounts::barnard(t, "less", false),
                          exactcounts::boschloo(t), exactcounts::boschloo(t, "greater")})
      CHECK(u.note.find("not certified") != std::string::npos && u.method == "bypass" &&
                u.p_lower == u.pvalue && u.p_upper == u.pvalue,
            "note of the unconditional tests: '%s'", u.note.c_str());
  }

  // 5. Large n: no overflow, p in [0, 1].
  {
    auto r = exactcounts::barnard({{50000, 49000}, {50000, 51000}});
    CHECK(std::isfinite(r.pvalue) && r.pvalue >= 0 && r.pvalue <= 1,
          "large barnard p=%g", r.pvalue);
    std::printf("n1=n2=1e5 barnard two-sided: stat=%.6g p=%.6g evals=%lld\n",
                r.statistic, r.pvalue, (long long)r.work);
  }

  std::printf("tables=%d sets=%d set_mismatch=%d\n", ntables, nsets,
              set_mismatch);
  std::printf("max |log P - direct| = %.3g (fixed pi)\n", max_logp_err);
  std::printf("max fisher rel err = %.3g\n", max_fisher_rel);
  std::printf("max (fine scan - maximizer) = %.3g\n", max_scan_gap);
  std::printf("%s (%d failures)\n", failures ? "FAILED" : "OK", failures);
  return failures ? 1 : 0;
}
