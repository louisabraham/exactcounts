// Checks the two methods of the tail sums (TailMethod::Direct and
// TailMethod::Update, see tail_update.hpp):
// 1. TailTracker along random walks of (m, e), binomial and hypergeometric,
//    against the direct sums (tails down to 1e-300);
// 2. multinomial p-values (rows method, k = 3, 4, tail pass) of both methods
//    against each other and against full enumeration;
// 3. 2 x k tables (k = 2, 3) of both methods against each other and against
//    full enumeration.
// Relative errors: at most 1e-12 between the two methods (p-values down to
// 1e-40 and below), 4e-12 for single tails, 1e-11 against enumeration. The
// direct sums and the references have the error of exp(log P) for large
// counts (bd0 and lgamma near 1e4: up to about 1e-12).
// Build: c++ -O2 -std=c++17 -Wall -Wextra -I core core/tests/test_tails.cpp -o /tmp/test_tails
// Exit code: number of failed checks (0 = all passed).
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "exactcounts/exactcounts.hpp"

using namespace exactcounts;
using Vec = std::vector<double>;
using IVec = std::vector<int>;

static int failures = 0, checks = 0;
// per kind of check: worst relative error and smallest reference
static std::map<std::string, std::pair<double, double>> summary;

static void check_rel(double got, double ref, double tol, const std::string &what) {
  ++checks;
  const double rel = ref == 0.0 ? std::abs(got) : std::abs(got - ref) / ref;
  const std::string kind = what.substr(0, what.find(" ("));
  auto &sm = summary.emplace(kind, std::make_pair(0.0, 1.0)).first->second;
  if (ref > 1e-290) sm.first = std::max(sm.first, rel);
  if (ref > 0) sm.second = std::min(sm.second, ref);
  if (!(rel <= tol) && !(ref < 1e-290 && std::abs(got - ref) < 1e-300)) {
    ++failures;
    std::printf("FAIL %s: got %.17g ref %.17g rel %.3g\n", what.c_str(), got, ref, rel);
  }
}

// ---- 1. TailTracker

static long double lsum_exp(const std::vector<long double> &v) {
  long double mx = -INFINITY;
  for (auto x : v) mx = std::max(mx, x);
  if (mx == -INFINITY) return -INFINITY;
  long double s = 0;
  for (auto x : v) s += std::exp(x - mx);
  return mx + std::log(s);
}

static void test_tracker(std::mt19937 &rng) {
  std::uniform_real_distribution<double> U(0.0, 1.0);
  for (int rep = 0; rep < 60; ++rep) {
    const bool hyp = rep % 2 == 1;
    const int n = 50 + static_cast<int>(std::pow(10.0, 1.0 + 3.0 * U(rng)));
    const double w = 0.02 + 0.96 * U(rng);
    const int c0 = 10 + static_cast<int>(U(rng) * n), c1 = 10 + static_cast<int>(U(rng) * n);
    const auto &tab = multinomial::cached_tables();
    const_cast<multinomial::LogTables &>(tab).ensure(std::max(n, c0 + c1));
    detail_tails::TailTracker<multinomial::BinomLaw> tb[2];
    detail_tails::TailTracker<detail_table2k::HypLaw> th[2];
    for (int u = 0; u < 2; ++u) {
      tb[u].law.init(w, tab.h.data());
      tb[u].upper = u == 1;
      th[u].law.c0 = c0;
      th[u].law.c1 = c1;
      th[u].upper = u == 1;
    }
    const int mmax = hyp ? c0 + c1 : n;
    int m = mmax / 2;
    // start far in a tail of each side: the walk moves m by +-1 and the
    // ends by 0, +-1, +-3, as the rows do
    const double z = 2.0 + 12.0 * U(rng);
    for (int u = 0; u < 2; ++u) {
      int e = 0;
      for (int it = 0; it < 400; ++it) {
        const int mstep = (it / 100) % 2 == 0 ? 1 : -1;
        m = std::max(1, std::min(mmax - 1, m + mstep));
        double mean, sd;
        if (hyp) {
          const double N = double(c0) + c1;
          mean = m * c0 / N;
          sd = std::sqrt(std::max(1.0, m * (c0 / N) * (c1 / N) * (N - m) / std::max(1.0, N - 1)));
        } else {
          mean = m * w;
          sd = std::sqrt(std::max(1.0, m * w * (1 - w)));
        }
        const int jitter = static_cast<int>(U(rng) * 7) - 3;
        e = static_cast<int>(u == 1 ? mean + z * sd : mean - z * sd) + jitter;
        int64_t work = 0;
        double got, ref;
        if (hyp) {
          got = th[u].get(m, e, work);
          const detail_table2k::Hyp h(c0, c1, m);
          if (u == 1)
            ref = e > h.hi ? 0.0 : h.sum(std::max(e, h.lo), h.hi, +1, true, work);
          else
            ref = e < h.lo ? 0.0 : h.sum(std::min(e, h.hi), h.lo, -1, true, work);
        } else {
          got = tb[u].get(m, e, work);
          ref = u == 1 ? multinomial::binom_upper(m, w, e - 1, tab.h.data())
                       : multinomial::binom_lower(m, w, e + 1, tab.h.data());
        }
        check_rel(got, ref, 4e-12, std::string(hyp ? "hypergeometric" : "binomial") + " tracker vs direct");
      }
    }
  }
}

// ---- 2. multinomial

static double enum_pvalue(const Vec &p, const IVec &x, const std::string &stat, double lam,
                          double rtol) {
  const int k = static_cast<int>(p.size());
  int n = 0;
  for (int v : x) n += v;
  multinomial::StatTerms tt;
  tt.init(stat, p.data(), k, n, lam);
  double tobs = tt.offset;
  for (int i = 0; i < k; ++i) tobs += tt(i, x[i]);
  const double t = tobs - rtol * std::max(std::abs(tobs), 1.0);
  std::vector<long double> lp(k);
  for (int i = 0; i < k; ++i) lp[i] = std::log(static_cast<long double>(p[i]));
  const long double lfn = std::lgamma(static_cast<long double>(n) + 1);
  std::vector<long double> terms;
  std::function<void(int, int, double, long double)> rec = [&](int c, int left, double T,
                                                               long double lpr) {
    if (c == k - 1) {
      const double Tf = T + tt(c, left);
      if (Tf >= t)
        terms.push_back(lfn + lpr + left * lp[c] - std::lgamma(static_cast<long double>(left) + 1));
      return;
    }
    for (int v = 0; v <= left; ++v)
      rec(c + 1, left - v, T + tt(c, v),
          lpr + v * lp[c] - std::lgamma(static_cast<long double>(v) + 1));
  };
  rec(0, n, tt.offset, 0.0L);
  return static_cast<double>(std::exp(lsum_exp(terms)));
}

static double mn_pvalue(TailMethod m, const Vec &p, const IVec &x, const std::string &stat) {
  tail_method_option = m;
  const double v = multinomial::pvalue(p, x, stat, 2.0 / 3.0, "rows").pvalue;
  tail_method_option = TailMethod::Auto;
  return v;
}

static void test_multinomial(std::mt19937 &rng) {
  std::uniform_real_distribution<double> U(0.0, 1.0);
  const char *stats[] = {"chisq", "llr", "prob"};
  int small = 0;
  for (int rep = 0; rep < 240; ++rep) {
    const int k = U(rng) < 0.5 ? 3 : 4;
    const bool enumerate = U(rng) < 0.4;
    const int n = enumerate ? (k == 3 ? 40 + static_cast<int>(U(rng) * 260)
                                      : 20 + static_cast<int>(U(rng) * 60))
                            : static_cast<int>(std::pow(10.0, 2.0 + 2.7 * U(rng)));
    Vec p(k);
    double s = 0;
    for (int i = 0; i < k; ++i) s += p[i] = rep % 5 == 0 ? 1.0 : 0.05 + U(rng);
    for (auto &v : p) v /= s;
    // x = n p moved by z sd toward a random corner: p-values from 1e-3 to
    // far below 1e-40
    const double z = 3.3 + 20.0 * U(rng);
    IVec x(k);
    Vec dir(k);
    double dn = 0;
    for (int i = 0; i < k; ++i) dn += dir[i] = U(rng) - 0.5;
    int tot = 0;
    for (int i = 0; i < k; ++i) {
      const double d = dir[i] - dn / k;
      x[i] = std::max(0, static_cast<int>(n * p[i] + z * d * std::sqrt(n * p[i])));
      tot += x[i];
    }
    int i0 = 0;
    for (int i = 1; i < k; ++i)
      if (x[i] > x[i0]) i0 = i;
    x[i0] += n - tot;
    if (x[i0] < 0) continue;
    const std::string stat = stats[static_cast<int>(U(rng) * 3) % 3];
    const double a = mn_pvalue(TailMethod::Direct, p, x, stat);
    const double b = mn_pvalue(TailMethod::Update, p, x, stat);
    if (a >= 1e-3) continue;  // no tail pass
    ++small;
    char what[200];
    std::snprintf(what, sizeof what, "multinomial k=%d %s update vs direct (n=%d p=%.3g)", k,
                  stat.c_str(), n, a);
    check_rel(b, a, 1e-12, what);
    if (enumerate) {
      const double r = enum_pvalue(p, x, stat, 2.0 / 3.0, 1e-8);
      std::snprintf(what, sizeof what, "multinomial k=%d %s update vs enumeration (n=%d p=%.3g)", k,
                    stat.c_str(), n, r);
      check_rel(b, r, 1e-11, what);
    }
  }
  std::printf("multinomial: %d cases with p < 1e-3\n", small);
}

// ---- 3. 2 x k tables

// P(T >= T_obs - tau) by enumeration of the first row, in long double
static double enum_2xk(const IVec &x, const IVec &y, bool chisq) {
  const int k = static_cast<int>(x.size());
  IVec c(k);
  int n1 = 0, N = 0;
  for (int j = 0; j < k; ++j) {
    c[j] = x[j] + y[j];
    n1 += x[j];
    N += c[j];
  }
  const double K = double(N) * N / (double(n1) * (N - n1));
  auto lch = [](int a, int b) {
    return std::lgamma((long double)a + 1) - std::lgamma((long double)b + 1) -
           std::lgamma((long double)(a - b) + 1);
  };
  auto T = [&](const IVec &z) {
    long double t = 0;
    for (int j = 0; j < k; ++j) {
      if (chisq) {
        const double e = double(n1) * c[j] / N, d = z[j] - e;
        t += K * d * d / c[j];
      } else {
        t -= lch(c[j], z[j]);
      }
    }
    return static_cast<double>(t);
  };
  const double tobs = T(x);
  const double lim = tobs - (chisq ? 1e-8 * std::max(std::abs(tobs), 1.0) : 1e-7);
  std::vector<long double> terms;
  IVec z(k);
  std::function<void(int, int)> rec = [&](int j, int left) {
    if (j == k - 1) {
      if (left > c[j]) return;
      z[j] = left;
      if (T(z) >= lim) {
        long double l = -lch(N, n1);
        for (int i = 0; i < k; ++i) l += lch(c[i], z[i]);
        terms.push_back(l);
      }
      return;
    }
    for (int v = 0; v <= std::min(left, c[j]); ++v) {
      z[j] = v;
      rec(j + 1, left - v);
    }
  };
  rec(0, n1);
  return static_cast<double>(std::exp(lsum_exp(terms)));
}

static double t2k(TailMethod m, const IVec &x, const IVec &y, const std::string &stat) {
  tail_method_option = m;
  const double v = table_2xk(x, y, stat).pvalue;
  tail_method_option = TailMethod::Auto;
  return v;
}

static void test_2xk(std::mt19937 &rng) {
  std::uniform_real_distribution<double> U(0.0, 1.0);
  int small = 0;
  for (int rep = 0; rep < 300; ++rep) {
    const int k = rep % 3 == 0 ? 2 : 3;
    const bool enumerate = rep % 2 == 0;
    const int N = enumerate ? 20 + static_cast<int>(U(rng) * (k == 2 ? 2000 : 400))
                            : static_cast<int>(std::pow(10.0, 2.0 + 3.0 * U(rng)));
    IVec c(k);
    Vec w(k);
    double s = 0;
    for (int j = 0; j < k; ++j) s += w[j] = rep % 7 == 0 ? 1.0 : 0.05 + U(rng);
    int tot = 0;
    for (int j = 0; j < k; ++j) tot += c[j] = std::max(1, static_cast<int>(N * w[j] / s));
    const double f1 = 0.1 + 0.8 * U(rng);
    const int n1 = std::max(1, std::min(tot - 1, static_cast<int>(tot * f1)));
    // x = expected counts moved by z sd: p from 0.5 to far below 1e-40
    const double z = 15.0 * U(rng);
    IVec x(k), y(k);
    int sx = 0;
    for (int j = 0; j < k; ++j) {
      const double e = double(n1) * c[j] / tot;
      const double sd = std::sqrt(std::max(0.25, e * (1.0 - double(c[j]) / tot)));
      const double d = (j == 0 ? 1.0 : (j == 1 ? -1.0 : U(rng) - 0.5)) * z * sd;
      x[j] = std::max(0, std::min(c[j], static_cast<int>(e + d)));
      sx += x[j];
    }
    for (int j = 0; sx != n1; j = (j + 1) % k) {  // move units to reach n1
      if (sx < n1 && x[j] < c[j]) { ++x[j]; ++sx; }
      else if (sx > n1 && x[j] > 0) { --x[j]; --sx; }
    }
    for (int j = 0; j < k; ++j) y[j] = c[j] - x[j];
    for (const char *stat : {"chisq", "prob"}) {
      const double a = t2k(TailMethod::Direct, x, y, stat);
      const double b = t2k(TailMethod::Update, x, y, stat);
      if (a < 1e-3) ++small;
      char what[200];
      std::snprintf(what, sizeof what, "2x%d %s update vs direct (N=%d p=%.3g)", k, stat, tot, a);
      check_rel(b, a, 1e-12, what);
      if (enumerate) {
        const double r = enum_2xk(x, y, std::string(stat) == "chisq");
        std::snprintf(what, sizeof what, "2x%d %s update vs enumeration (N=%d p=%.3g)", k, stat,
                      tot, r);
        check_rel(b, r, 1e-11, what);
      }
    }
  }
  std::printf("2 x k: %d cases with p < 1e-3\n", small);
}

int main() {
  std::mt19937 rng(12345);
  test_tracker(rng);
  test_multinomial(rng);
  test_2xk(rng);
  for (const auto &kv : summary)
    std::printf("%-40s worst relative error %.2g, smallest value %.2g\n", kv.first.c_str(),
                kv.second.first, kv.second.second);
  std::printf("%d checks, %d failures\n", checks, failures);
  return failures;
}
