// Checks core/exactcounts/ranks.hpp (exact rank-sum test with ties) against
// full enumeration on small cases: both methods (DP and listing) and the
// automatic choice, the three alternatives, many k, columns with zeros.
// Build: c++ -O2 -std=c++17 -Wall -Wextra -I core core/tests/test_ranks.cpp -o /tmp/test_ranks
// Exit code: number of failed checks (0 = all passed).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include "exactcounts/ranks.hpp"

using IVec = std::vector<int>;

static int failures = 0, checks = 0;
static double max_rel = 0;

// P(W2 <= w), P(W2 >= w) by enumeration of all x with 0 <= x_i <= c_i,
// sum x_i = n1. Weights prod C(c_i, x_i) are exact integers (N <= 60), so
// each tail is an exact ratio of integers with one rounding.
static void enum_tails(const IVec& x, const IVec& y, double& lower, double& upper) {
  IVec c, xs;
  std::vector<long long> S;
  int n1 = 0, N = 0;
  for (size_t j = 0; j < x.size(); ++j) {
    const int t = x[j] + y[j];
    if (!t) continue;
    S.push_back(2LL * N + t + 1);
    c.push_back(t);
    xs.push_back(x[j]);
    n1 += x[j];
    N += t;
  }
  long long w = 0;
  for (size_t j = 0; j < c.size(); ++j) w += S[j] * xs[j];
  using U = unsigned __int128;
  std::vector<std::vector<U>> C(N + 1);
  for (int n = 0; n <= N; ++n) {
    C[n].assign(n + 1, 1);
    for (int r = 1; r < n; ++r) C[n][r] = C[n - 1][r - 1] + C[n - 1][r];
  }
  const int k = (int)c.size();
  U lo = 0, up = 0;
  std::function<void(int, int, long long, U)> rec = [&](int i, int left, long long s, U m) {
    if (i == k - 1) {
      if (left > c[i]) return;
      const long long tot = s + S[i] * left;
      const U p = m * C[c[i]][left];
      if (tot <= w) lo += p;
      if (tot >= w) up += p;
      return;
    }
    for (int v = 0; v <= std::min(left, c[i]); ++v) rec(i + 1, left - v, s + S[i] * v, m * C[c[i]][v]);
  };
  rec(0, n1, 0, 1);
  const long double tot = (long double)C[N][n1];
  lower = (double)((long double)lo / tot);
  upper = (double)((long double)up / tot);
}

static void check_case(const IVec& x, const IVec& y, const char* tag) {
  double lo, up;
  enum_tails(x, y, lo, up);
  const char* alts[3] = {"two-sided", "greater", "less"};
  const double ref[3] = {std::min(1.0, 2 * std::min(lo, up)), up, lo};
  for (const char* meth : {"dp", "mitm", "auto"}) {
    for (int a = 0; a < 3; ++a) {
      const double p = exactcounts::detail_ranks::rank_sum_impl(x, y, alts[a], meth).pvalue;
      const double r = (double)ref[a];
      const double err = std::fabs(p - r);
      const double rel = err / std::max(r, 1e-300);
      ++checks;
      // relative 1e-12, or absolute 1e-24 (certified dropped mass)
      if (!(err <= 1e-12 * r || err <= 1e-24)) {
        ++failures;
        std::printf("FAIL %s %s %s: p = %.17g, enumeration = %.17g (rel %.3g)\n", tag, meth, alts[a], p, r, rel);
      } else if (err > 1e-24) {
        max_rel = std::max(max_rel, rel);
      }
    }
  }
}

int main() {
  std::mt19937 rng(12345);
  // fixed cases: ties everywhere, zeros, one level
  check_case({3, 0, 2}, {1, 2, 0}, "fixed1");
  check_case({0, 5, 0, 1}, {2, 0, 0, 3}, "fixed2");
  check_case({1, 1}, {1, 1}, "fixed3");
  check_case({4}, {3}, "one-level");
  check_case({0, 0, 3, 0}, {0, 2, 0, 0}, "zeros");
  check_case({1, 0, 0, 0, 0, 0, 0}, {0, 0, 0, 0, 0, 0, 6}, "extreme");
  check_case({6, 0}, {0, 7}, "separated");
  // random cases: k = 2..12, total up to about 30
  int n_cases = 0;
  for (int k = 2; k <= 12; ++k) {
    for (int rep = 0; rep < 25; ++rep) {
      const int maxc = std::max(1, 40 / k);
      IVec x(k), y(k);
      std::uniform_int_distribution<int> U(0, maxc);
      for (int i = 0; i < k; ++i) {
        x[i] = U(rng) * (rng() % 5 != 0);  // some zeros
        y[i] = U(rng) * (rng() % 5 != 0);
      }
      if (rep % 3 == 0) {  // shifted samples: small p-values
        std::sort(x.begin(), x.end());
        std::sort(y.rbegin(), y.rend());
      }
      int n1 = 0, n2 = 0;
      for (int i = 0; i < k; ++i) n1 += x[i], n2 += y[i];
      if (!n1) x[0] = 1;
      if (!n2) y[k - 1] = 1;
      // limit the enumeration size
      double cnt = 1;
      for (int i = 0; i < k; ++i) cnt *= x[i] + y[i] + 1;
      if (cnt > 3e7 || n1 + n2 > 60) continue;
      char tag[64];
      std::snprintf(tag, sizeof tag, "k%d_r%d", k, rep);
      check_case(x, y, tag);
      ++n_cases;
    }
  }
  // no ties (one item per level): W is the rank sum of a random subset
  for (int rep = 0; rep < 12; ++rep) {
    const int N = 6 + rep;
    IVec x(N), y(N);
    for (int i = 0; i < N; ++i) (rep % 3 == 0 ? i < N / 2 : rng() % 2 == 0) ? x[i] = 1 : y[i] = 1;
    if (rep % 3) x[0] = 1, y[0] = 0, x[N - 1] = 0, y[N - 1] = 1;
    check_case(x, y, "no-ties");
    ++n_cases;
  }
  // separated samples: one outcome in the tail, p = 1 / C(N, n1), down to
  // the limit of the dropped mass
  for (int m : {5, 10, 20, 40}) {
    IVec x(2 * m), y(2 * m);
    for (int i = 0; i < m; ++i) x[i] = y[m + i] = 1;
    const double ref = std::exp(2 * std::lgamma(m + 1.0) - std::lgamma(2 * m + 1.0));
    const double p = exactcounts::rank_sum_ties(x, y, "less").pvalue;
    ++checks;
    if (!(std::fabs(p - ref) <= 1e-11 * ref + 1e-24)) {
      ++failures;
      std::printf("FAIL separated m%d: p = %.17g, 1/C = %.17g\n", m, p, ref);
    }
  }
  // medium cases (no enumeration): the two methods agree
  int n_med = 0;
  double pmin = 1;
  for (int k = 3; k <= 9; ++k) {
    for (int rep = 0; rep < 6; ++rep) {
      const int tot = 60 + 40 * rep;
      IVec x(k), y(k);
      std::uniform_int_distribution<int> U(0, 2 * tot / k / 2);
      for (int i = 0; i < k; ++i) {
        x[i] = U(rng);
        y[i] = U(rng);
      }
      if (rep % 2) {  // shift: p-values from 1e-3 down to 1e-30
        std::sort(x.begin(), x.end());
        std::sort(y.rbegin(), y.rend());
      }
      x[0] += 1;
      y[k - 1] += 1;
      for (const char* alt : {"two-sided", "greater", "less"}) {
        const double pd = exactcounts::detail_ranks::rank_sum_impl(x, y, alt, "dp").pvalue;
        const double pm = exactcounts::detail_ranks::rank_sum_impl(x, y, alt, "mitm").pvalue;
        const double err = std::fabs(pd - pm);
        pmin = std::min(pmin, pd);
        ++checks;
        if (!(err <= 1e-12 * std::max(pd, pm) || err <= 1e-24)) {
          ++failures;
          std::printf("FAIL medium k%d r%d %s: dp %.17g mitm %.17g\n", k, rep, alt, pd, pm);
        }
      }
      ++n_med;
    }
  }
  std::printf("%d medium cases (dp vs listing), smallest p %.3g\n", n_med, pmin);

  // max_memory_gb: a tiny budget stops both methods; the bounds contain the exact p-value
  {
    const IVec x{30, 25, 20, 15, 10, 5, 8, 12}, y{10, 15, 20, 25, 30, 35, 9, 11};
    for (const char* meth : {"dp", "auto"}) {
      const auto ex = exactcounts::detail_ranks::rank_sum_impl(x, y, "two-sided", meth);
      const auto small = exactcounts::detail_ranks::rank_sum_impl(x, y, "two-sided", meth, 0, 1e-6);
      ++checks;
      if (!ex.exact || small.exact || !(small.p_lower <= ex.pvalue && ex.pvalue <= small.p_upper) ||
          small.note.find("max_memory_gb") == std::string::npos) {
        ++failures;
        std::printf("FAIL max_memory_gb %s: exact %d p %.6g, small exact %d [%.6g, %.6g] note '%s'\n", meth,
                    (int)ex.exact, ex.pvalue, (int)small.exact, small.p_lower, small.p_upper, small.note.c_str());
      }
    }
    ++checks;
    bool threw = false;
    try {
      exactcounts::rank_sum_ties(x, y, "two-sided", 0, 0);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    if (!threw) {
      ++failures;
      std::printf("FAIL max_memory_gb = 0 is not an error\n");
    }
  }
  std::printf("%d cases, %d checks, %d failures, max relative error %.3g\n", n_cases, checks, failures, max_rel);
  return failures;
}
