// Checks core/exactcounts/ordered.hpp against full enumeration on small cases.
// Build: c++ -O2 -std=c++17 -Wall -Wextra -I core core/tests/test_ordered.cpp -o /tmp/test_ordered
// Exit code: number of failed checks (0 = all passed).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include "exactcounts/ordered.hpp"

using namespace exactcounts;
using Vec = std::vector<double>;
using IVec = std::vector<int>;

static int failures = 0;
static int checks = 0;
static double max_err_ks = 0, max_err_ks2 = 0, max_err_box = 0, max_err_hbox = 0,
              max_err_maxz = 0;

static void check(bool ok, const std::string &what) {
  ++checks;
  if (!ok) {
    ++failures;
    std::printf("FAIL %s\n", what.c_str());
  }
}

// ---------------------------------------------------------------- enumeration

static double factorial(int n) {
  double f = 1;
  for (int i = 2; i <= n; ++i) f *= i;
  return f;
}

// Calls fn(x, prob) for every x with sum n, X ~ Mult(n, p).
static void enum_mult(const Vec &p, int n, const std::function<void(const IVec &, double)> &fn) {
  const int k = static_cast<int>(p.size());
  IVec x(k, 0);
  std::function<void(int, int)> rec = [&](int c, int left) {
    if (c == k - 1) {
      x[c] = left;
      double pr = factorial(n);
      for (int i = 0; i < k; ++i) pr *= std::pow(p[i], x[i]) / factorial(x[i]);
      fn(x, pr);
      return;
    }
    for (int v = 0; v <= left; ++v) {
      x[c] = v;
      rec(c + 1, left - v);
    }
  };
  rec(0, n);
}

static double choose(int a, int b) {
  if (b < 0 || b > a) return 0;
  double r = 1;
  for (int i = 1; i <= b; ++i) r = r * (a - b + i) / i;
  return r;
}

// Calls fn(x, prob) for every x <= K with sum n, multivariate hypergeometric.
static void enum_hyper(const IVec &K, int n, const std::function<void(const IVec &, double)> &fn) {
  const int k = static_cast<int>(K.size());
  int N = 0;
  for (int v : K) N += v;
  const double tot = choose(N, n);
  IVec x(k, 0);
  std::function<void(int, int)> rec = [&](int c, int left) {
    if (c == k - 1) {
      if (left > K[c]) return;
      x[c] = left;
      double pr = 1;
      for (int i = 0; i < k; ++i) pr *= choose(K[i], x[i]);
      fn(x, pr / tot);
      return;
    }
    for (int v = 0; v <= std::min(left, K[c]); ++v) {
      x[c] = v;
      rec(c + 1, left - v);
    }
  };
  rec(0, n);
}

// ---------------------------------------------------------------- statistics (independent code)

static Vec cum(const Vec &p) {
  Vec P(p.size());
  double s = 0;
  for (size_t i = 0; i < p.size(); ++i) P[i] = (s += p[i]);
  return P;
}

static double st_ks(const IVec &x, const Vec &p) {
  int n = 0;
  for (int v : x) n += v;
  Vec P = cum(p);
  double S = 0, D = 0;
  for (size_t c = 0; c + 1 < x.size(); ++c) {
    S += x[c];
    D = std::max(D, std::fabs(S - n * P[c]));
  }
  return D / n;
}

static double st_quad(const IVec &x, const Vec &p, const Vec &a) {
  int n = 0;
  for (int v : x) n += v;
  Vec P = cum(p);
  double S = 0, W = 0;
  for (size_t c = 0; c < x.size(); ++c) {
    S += x[c];
    W += a[c] * (S - n * P[c]) * (S - n * P[c]);
  }
  return W / n;
}

static Vec weights(const Vec &p, const std::string &stat, const std::string &w) {
  const size_t k = p.size();
  Vec t(k), P = cum(p), a(k, 0.0);
  for (size_t i = 0; i < k; ++i) t[i] = w == "t" ? (p[i] + p[(i + 1) % k]) / 2 : p[i];
  if (stat == "cvm") return t;
  for (size_t c = 0; c + 1 < k; ++c) a[c] = t[c] / (P[c] * (1 - P[c]));
  return a;
}

static double st_watson(const IVec &x, const Vec &p) {
  const size_t k = x.size();
  int n = 0;
  for (int v : x) n += v;
  Vec P = cum(p);
  double S = 0, A = 0, B = 0;
  for (size_t c = 0; c < k; ++c) {
    S += x[c];
    double t = (p[c] + p[(c + 1) % k]) / 2, Z = S - n * P[c];
    A += t * Z;
    B += t * Z * Z;
  }
  return (B - A * A) / n;
}

static double st_ks2(const IVec &x, const IVec &y) {
  double n1 = 0, n2 = 0, S1 = 0, S2 = 0, D = 0;
  for (int v : x) n1 += v;
  for (int v : y) n2 += v;
  for (size_t c = 0; c < x.size(); ++c) {
    S1 += x[c];
    S2 += y[c];
    D = std::max(D, std::fabs(S1 / n1 - S2 / n2));
  }
  return D;
}

static double st_cvm2(const IVec &x, const IVec &y) {
  double n1 = 0, n2 = 0, S1 = 0, S2 = 0, W = 0;
  for (int v : x) n1 += v;
  for (int v : y) n2 += v;
  const double N = n1 + n2;
  for (size_t c = 0; c < x.size(); ++c) {
    S1 += x[c];
    S2 += y[c];
    double u = S1 / n1 - S2 / n2;
    W += n1 * n2 / (N * N) * (x[c] + y[c]) * u * u;
  }
  return W;
}

static double st_maxz(const IVec &x, const Vec &p, bool cc) {
  double n = 0, t = 0;
  for (int v : x) n += v;
  for (size_t i = 0; i < x.size(); ++i) {
    double dev = std::fabs(x[i] / n - p[i]);
    double num = (cc && 1 / (2 * n) < dev) ? dev - 1 / (2 * n) : dev;
    t = std::max(t, num / std::sqrt(p[i] * (1 - p[i]) / n));
  }
  return t;
}

// P(T(X) >= t_obs (1 - 1e-9)) by enumeration.
static double tail(const Vec &p, int n, double tobs,
                   const std::function<double(const IVec &)> &stat) {
  double s = 0;
  enum_mult(p, n, [&](const IVec &x, double pr) {
    if (stat(x) >= tobs * (1 - 1e-9)) s += pr;
  });
  return s;
}

// ---------------------------------------------------------------- random cases

static std::mt19937_64 rng(12345);

static Vec rand_p(int k, bool uniform) {
  Vec p(k);
  std::uniform_real_distribution<double> U(0.3, 1.0);
  double s = 0;
  for (double &v : p) s += (v = uniform ? 1.0 : U(rng));
  for (double &v : p) v /= s;
  return p;
}

static IVec rand_x(const Vec &p, int n, double tilt) {
  // multinomial draw from a tilted p
  const int k = static_cast<int>(p.size());
  Vec q(k);
  for (int i = 0; i < k; ++i) q[i] = p[i] * (1 + tilt * (2.0 * i / (k - 1) - 1));
  std::discrete_distribution<int> D(q.begin(), q.end());
  IVec x(k, 0);
  for (int i = 0; i < n; ++i) ++x[D(rng)];
  return x;
}

static std::string desc(const IVec &x) {
  std::string s = "[";
  for (size_t i = 0; i < x.size(); ++i) s += (i ? "," : "") + std::to_string(x[i]);
  return s + "]";
}

int main() {
  const double tolx = 1e-13;   // exact methods
  const double tolb = 1e-12;   // bounds: rounding slack

  // ---- one sample: KS, CvM/AD, Watson, max z
  int ncase = 0;
  for (int k = 3; k <= 6; ++k) {
    const int nmax = k <= 4 ? 30 : (k == 5 ? 22 : 16);
    for (int n : {5, nmax / 2, nmax}) {
      for (int rep = 0; rep < 3; ++rep) {
        const bool uni = rep == 0;
        Vec p = rand_p(k, uni);
        IVec x = rand_x(p, n, 0.3 * rep);
        ++ncase;
        const std::string tag = "k=" + std::to_string(k) + " n=" + std::to_string(n) +
                                " x=" + desc(x);
        // KS
        TestResult r = ks_1sample(x, p);
        double e = tail(p, n, r.statistic, [&](const IVec &z) { return st_ks(z, p); });
        max_err_ks = std::max(max_err_ks, std::fabs(e - r.pvalue));
        check(std::fabs(e - r.pvalue) <= tolx, "ks_1sample " + tag);
        // CvM / AD with both weights
        for (std::string st : {"cvm", "ad"})
          for (std::string w : {"t", "p"}) {
            Vec a = weights(p, st, w);
            TestResult b = cvm_1sample(x, p, st, w, 500);
            double ex = tail(p, n, b.statistic, [&](const IVec &z) { return st_quad(z, p, a); });
            check(b.p_lower <= ex + tolb && ex <= b.p_upper + tolb && b.p_lower <= b.p_upper,
                  "cvm_1sample " + st + "/" + w + " " + tag + " lo=" + std::to_string(b.p_lower) +
                      " ex=" + std::to_string(ex) + " hi=" + std::to_string(b.p_upper));
          }
        // Watson
        {
          TestResult b = watson_1sample(x, p, 2e6);
          double ex = tail(p, n, b.statistic, [&](const IVec &z) { return st_watson(z, p); });
          check(b.p_lower <= ex + tolb && ex <= b.p_upper + tolb,
                "watson_1sample " + tag + " lo=" + std::to_string(b.p_lower) +
                    " ex=" + std::to_string(ex) + " hi=" + std::to_string(b.p_upper));
        }
        // max z, with and without the continuity correction
        for (bool cc : {true, false}) {
          TestResult m = maxz_1sample(x, p, cc);
          double ex = tail(p, n, m.statistic, [&](const IVec &z) { return st_maxz(z, p, cc); });
          max_err_maxz = std::max(max_err_maxz, std::fabs(ex - m.pvalue));
          check(std::fabs(ex - m.pvalue) <= tolx, "maxz_1sample " + tag);
        }
        // box (multinomial)
        {
          IVec b(k);
          for (int i = 0; i < k; ++i)
            b[i] = static_cast<int>(std::floor(n * p[i] + (rep - 0.5) * std::sqrt(n * p[i])));
          double ex = 0;
          enum_mult(p, n, [&](const IVec &z, double pr) {
            for (int i = 0; i < k; ++i)
              if (z[i] > b[i]) return;
            ex += pr;
          });
          double v = box_multinomial(b, p, n);
          max_err_box = std::max(max_err_box, std::fabs(ex - v));
          check(std::fabs(ex - v) <= tolx, "box_multinomial " + tag + " b=" + desc(b));
        }
      }
    }
  }

  // ---- two samples and the hypergeometric box
  for (int k = 3; k <= 6; ++k) {
    for (int rep = 0; rep < 6; ++rep) {
      const int n1 = 6 + 3 * rep, n2 = 30 - n1 - (k > 4 ? 4 : 0);
      Vec p = rand_p(k, false);
      IVec x = rand_x(p, n1, 0.0), y = rand_x(p, n2, 0.5);
      IVec cnt(k);
      for (int i = 0; i < k; ++i) cnt[i] = x[i] + y[i];
      const std::string tag = "x=" + desc(x) + " y=" + desc(y);
      TestResult r = ks_2sample(x, y);
      double ex = 0;
      enum_hyper(cnt, n1, [&](const IVec &z, double pr) {
        IVec w(k);
        for (int i = 0; i < k; ++i) w[i] = cnt[i] - z[i];
        if (st_ks2(z, w) >= r.statistic * (1 - 1e-9)) ex += pr;
      });
      max_err_ks2 = std::max(max_err_ks2, std::fabs(ex - r.pvalue));
      check(std::fabs(ex - r.pvalue) <= tolx, "ks_2sample " + tag);

      TestResult c = cvm_2sample(x, y, 500);
      double exc = 0;
      enum_hyper(cnt, n1, [&](const IVec &z, double pr) {
        IVec w(k);
        for (int i = 0; i < k; ++i) w[i] = cnt[i] - z[i];
        if (st_cvm2(z, w) >= c.statistic * (1 - 1e-9)) exc += pr;
      });
      check(c.p_lower <= exc + tolb && exc <= c.p_upper + tolb,
            "cvm_2sample " + tag + " lo=" + std::to_string(c.p_lower) +
                " ex=" + std::to_string(exc) + " hi=" + std::to_string(c.p_upper));

      // hypergeometric box: urn cnt, n1 draws
      IVec b(k);
      for (int i = 0; i < k; ++i)
        b[i] = static_cast<int>(std::floor(cnt[i] * double(n1) / (n1 + n2) + (rep % 3) - 1));
      double exb = 0;
      enum_hyper(cnt, n1, [&](const IVec &z, double pr) {
        for (int i = 0; i < k; ++i)
          if (z[i] > b[i]) return;
        exb += pr;
      });
      double v = box_hypergeometric(b, cnt, n1);
      max_err_hbox = std::max(max_err_hbox, std::fabs(exb - v));
      check(std::fabs(exb - v) <= tolx, "box_hypergeometric " + tag + " b=" + desc(b));
    }
  }

  // ---- bad input
  auto throws = [](const std::function<void()> &f) {
    try {
      f();
    } catch (const std::invalid_argument &) {
      return true;
    }
    return false;
  };
  check(throws([] { ks_1sample({1, 2}, {0.5, 0.3, 0.2}); }), "throw: length");
  check(throws([] { ks_1sample({1, -2, 3}, {0.5, 0.3, 0.2}); }), "throw: negative count");
  check(throws([] { ks_1sample({0, 0, 0}, {0.5, 0.3, 0.2}); }), "throw: n = 0");
  check(throws([] { cvm_1sample({1, 2, 3}, {0.5, 0.3, 0.2}, "xx"); }), "throw: stat");
  check(throws([] { maxz_1sample({1, 2, 3}, {1.0, 0.0, 0.0}); }), "throw: maxz p");
  check(throws([] { box_hypergeometric({1, 2}, {1, 1}, 3); }), "throw: n > N");

  std::printf("one-sample cases: %d; checks: %d; failures: %d\n", ncase, checks, failures);
  std::printf("max |error|: ks1 %.2e  ks2 %.2e  box_mult %.2e  box_hyper %.2e  maxz %.2e\n",
              max_err_ks, max_err_ks2, max_err_box, max_err_hbox, max_err_maxz);
  return failures;
}
