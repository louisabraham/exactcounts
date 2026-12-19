// Checks core/exactcounts/ordered.hpp against full enumeration on small cases. The grid of
// CvM and AD is checked with the direct sums and with one FFT per step.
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

// A result of cvm_counts / cvm_table against the enumeration `ex`.
static int n_cvm = 0, n_cvm_exact = 0, n_cvm_fft = 0;
static double max_err_cvm = 0, max_err_watson = 0;

static void check_sum(const TestResult &c, double ex, const std::string &m, const std::string &tag) {
  const std::string val = " lo=" + std::to_string(c.p_lower) + " ex=" + std::to_string(ex) +
                          " hi=" + std::to_string(c.p_upper);
  check(c.p_lower <= ex + 1e-12 && ex <= c.p_upper + 1e-12 && c.p_lower <= c.p_upper &&
            c.pvalue == c.p_upper,
        tag + val);
  if (c.exact) {
    max_err_cvm = std::max(max_err_cvm, std::fabs(c.pvalue - ex));
    check(c.p_lower == c.p_upper && std::fabs(c.pvalue - ex) <= 1e-13, tag + " exact" + val);
  }
  check(m != "binning" || !c.exact, tag + " method");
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

// Brown's U_d^2, eq. 4 and 5 of Humphreys and Ruxton (2017), written directly
static double st_brown(const IVec &x, const Vec &p) {
  const size_t k = x.size();
  double n = 0;
  for (int v : x) n += v;
  Vec D(k), Y(k);
  for (size_t j = 0; j < k; ++j) D[j] = x[j] - n * p[j];
  for (size_t j = 0; j < k; ++j) {
    double s = 0;
    for (size_t i = 0; i < j; ++i) s += D[i];
    Y[j] = s + 0.5 * D[j];
  }
  double a = 0, b = 0, c = 0, e = 0;
  for (size_t j = 0; j < k; ++j) {
    a += p[j] * Y[j] * Y[j];
    b += p[j] * Y[j];
    c += p[j] * p[j] * (1 - 0.5 * p[j]);
    e += p[j] * D[j] * D[j];
  }
  return (a - b * b) / n + c / 6 + e / (12 * n);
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
        TestResult r = ks_counts(x, p);
        double e = tail(p, n, r.statistic, [&](const IVec &z) { return st_ks(z, p); });
        max_err_ks = std::max(max_err_ks, std::fabs(e - r.pvalue));
        check(std::fabs(e - r.pvalue) <= tolx, "ks_counts " + tag);
        // CvM / AD with both weights
        for (std::string st : {"cvm", "ad"})
          for (std::string w : {"t", "p"}) {
            Vec a = weights(p, st, w);
            TestResult b = cvm_counts(x, p, st, w, 500);
            double ex = tail(p, n, b.statistic, [&](const IVec &z) { return st_quad(z, p, a); });
            check(b.p_lower <= ex + tolb && ex <= b.p_upper + tolb && b.p_lower <= b.p_upper,
                  "cvm_counts " + st + "/" + w + " " + tag + " lo=" + std::to_string(b.p_lower) +
                      " ex=" + std::to_string(ex) + " hi=" + std::to_string(b.p_upper));
            // each method and several sizes: bounds; exact results are equal to the enumeration
            for (std::string m : {"binning", "auto"})
              for (int g : {2, 7, 40, 5000}) {
                TestResult c = cvm_counts(x, p, st, w, g, m);
                check_sum(c, ex, m, "cvm_counts " + st + "/" + w + " " + m + " grid=" +
                                        std::to_string(g) + " " + tag);
                if (m == "auto" && g == 5000) {
                  ++n_cvm;
                  n_cvm_exact += c.exact;
                }
                // the grid with one FFT per step (grid_bounds_fft)
                const Vec q = detail_ordered::normalized(p, p.size(), "t");
                std::int64_t wk = 0;
                const detail_ordered::SumBounds f =
                    detail_ordered::cvm1_bounds(b.statistic, q, detail_ordered::cls_weights(q, st, w),
                                                n, g, m, wk, 1);
                check(f.lo <= ex + tolb && ex <= f.hi + tolb && f.lo <= f.hi,
                      "cvm_counts fft " + st + "/" + w + " " + m + " grid=" + std::to_string(g) +
                          " " + tag + " lo=" + std::to_string(f.lo) + " ex=" + std::to_string(ex) +
                          " hi=" + std::to_string(f.hi));
                n_cvm_fft += f.fft;
              }
          }
        // Watson
        {
          TestResult b = watson_counts(x, p, 2e6, "binning");
          double ex = tail(p, n, b.statistic, [&](const IVec &z) { return st_watson(z, p); });
          check(b.p_lower <= ex + tolb && ex <= b.p_upper + tolb && !b.exact &&
                    !b.exact,
                "watson_counts " + tag + " lo=" + std::to_string(b.p_lower) +
                    " ex=" + std::to_string(ex) + " hi=" + std::to_string(b.p_upper));
          // lists of points: exact
          {
            const std::string m = "auto";
            TestResult l = watson_counts(x, p, 2e6, m);
            max_err_watson = std::max(max_err_watson, std::fabs(l.pvalue - ex));
            check(l.exact && l.method == "dp" && l.p_lower == l.p_upper &&
                      std::fabs(l.pvalue - ex) <= tolx,
                  "watson_counts " + m + " " + tag + " p=" + std::to_string(l.pvalue) +
                      " ex=" + std::to_string(ex));
          }
          // too many pairs for the lists: "auto" gives the bounds of the grid
          if (k >= 5 && n >= 15) {
            TestResult a = watson_counts(x, p, 1000, "auto");
            check(!a.exact && a.p_lower <= ex + tolb && ex <= a.p_upper + tolb,
                  "watson_counts auto, small cells " + tag);
          }
        }
        // Brown's U_d^2: lists exact, grid an upper bound (from Watson's U^2)
        {
          TestResult l = watson_counts(x, p, 2e6, "auto", "brown");
          const double ex = tail(p, n, l.statistic, [&](const IVec &z) { return st_brown(z, p); });
          check(std::fabs(l.statistic - st_brown(x, p)) <= 1e-12 * (1 + l.statistic), "brown statistic " + tag);
          check(l.exact && std::fabs(l.pvalue - ex) <= tolx,
                "watson_counts brown lists " + tag + " p=" + std::to_string(l.pvalue) + " ex=" + std::to_string(ex));
          TestResult g = watson_counts(x, p, 2e6, "binning", "brown");
          check(!g.exact && g.p_lower == 0 && ex <= g.p_upper + tolb,
                "watson_counts brown grid " + tag + " hi=" + std::to_string(g.p_upper) + " ex=" + std::to_string(ex));
        }
        // max z, with and without the continuity correction
        for (bool cc : {true, false}) {
          TestResult m = maxz_counts(x, p, cc);
          double ex = tail(p, n, m.statistic, [&](const IVec &z) { return st_maxz(z, p, cc); });
          max_err_maxz = std::max(max_err_maxz, std::fabs(ex - m.pvalue));
          check(std::fabs(ex - m.pvalue) <= tolx, "maxz_counts " + tag);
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
      TestResult r = ks_table(x, y);
      double ex = 0;
      enum_hyper(cnt, n1, [&](const IVec &z, double pr) {
        IVec w(k);
        for (int i = 0; i < k; ++i) w[i] = cnt[i] - z[i];
        if (st_ks2(z, w) >= r.statistic * (1 - 1e-9)) ex += pr;
      });
      max_err_ks2 = std::max(max_err_ks2, std::fabs(ex - r.pvalue));
      check(std::fabs(ex - r.pvalue) <= tolx, "ks_table " + tag);

      TestResult c = cvm_table(x, y, 500);
      double exc = 0;
      enum_hyper(cnt, n1, [&](const IVec &z, double pr) {
        IVec w(k);
        for (int i = 0; i < k; ++i) w[i] = cnt[i] - z[i];
        if (st_cvm2(z, w) >= c.statistic * (1 - 1e-9)) exc += pr;
      });
      check(c.p_lower <= exc + tolb && exc <= c.p_upper + tolb,
            "cvm_table " + tag + " lo=" + std::to_string(c.p_lower) +
                " ex=" + std::to_string(exc) + " hi=" + std::to_string(c.p_upper));
      for (std::string m : {"binning", "auto"})
        for (int g : {2, 7, 40, 5000}) {
          TestResult c2 = cvm_table(x, y, g, m);
          check_sum(c2, exc, m, "cvm_table " + m + " grid=" + std::to_string(g) + " " + tag);
          if (m == "auto" && g == 5000) {
            ++n_cvm;
            n_cvm_exact += c2.exact;
          }
          // the grid with one FFT per step
          double wst = 0;
          std::int64_t wk = 0;
          const detail_ordered::SumBounds f = detail_ordered::cvm2_bounds(x, y, g, m, wst, wk, 1);
          check(f.lo <= exc + tolb && exc <= f.hi + tolb && f.lo <= f.hi,
                "cvm_table fft " + m + " grid=" + std::to_string(g) + " " + tag +
                    " lo=" + std::to_string(f.lo) + " ex=" + std::to_string(exc) +
                    " hi=" + std::to_string(f.hi));
          n_cvm_fft += f.fft;
        }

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

  // ---- CvM with 10 and 12 categories: "auto" uses the grid when the lists do not fit
  int n_auto_grid = 0;
  for (int k : {10, 12}) {
    for (int rep = 0; rep < 4; ++rep) {
      const int n = k == 10 ? 7 : 6;
      Vec p = rand_p(k, rep == 0);
      IVec x = rand_x(p, n, 0.3 * rep);
      const std::string tag = "k=" + std::to_string(k) + " x=" + desc(x);
      Vec a = weights(p, "cvm", "t");
      double ex = -1;
      for (std::string m : {"binning", "auto"})
        for (int g : {3, 30, 20000}) {
          TestResult c = cvm_counts(x, p, "cvm", "t", g, m);
          if (ex < 0) ex = tail(p, n, c.statistic, [&](const IVec &z) { return st_quad(z, p, a); });
          check_sum(c, ex, m, "cvm_counts " + m + " grid=" + std::to_string(g) + " " + tag);
          if (m == "auto") n_auto_grid += !c.exact;
          if (g == 20000 && m != "binning") check(c.exact, "exact with a large grid " + tag);
        }
    }
  }
  check(n_auto_grid > 0, "auto: grid when the lists are full");
  // W = 0: p = 1
  {
    TestResult c = cvm_counts({2, 2, 2, 2}, {0.25, 0.25, 0.25, 0.25});
    check(c.pvalue == 1.0 && c.p_lower == 1.0, "cvm_counts W = 0");
  }
  // larger cases: the methods agree, and the bounds become narrower
  {
    Vec p = rand_p(7, false);
    IVec x = rand_x(p, 150, 0.4);
    double lo = 0, hi = 1, wprev = 1;
    for (std::string m : {"binning", "auto"})
      for (int g : {50, 400, 3200}) {
        TestResult c = cvm_counts(x, p, "cvm", "t", g, m);
        check(c.p_lower <= hi + 1e-12 && c.p_upper >= lo - 1e-12 && c.p_lower <= c.p_upper,
              "cvm_counts large: bounds of " + m + " grid=" + std::to_string(g) + " overlap the others");
        lo = std::max(lo, c.p_lower);
        hi = std::min(hi, c.p_upper);
        if (g > 50) check(c.p_upper - c.p_lower < wprev, "cvm_counts large: narrower with a larger grid");
        wprev = c.p_upper - c.p_lower;
      }
    check(hi - lo < 2e-3, "cvm_counts large: width");
    IVec y = rand_x(p, 120, 0.0);
    lo = 0, hi = 1;
    for (std::string m : {"binning", "auto"})
      for (int g : {50, 400, 3200}) {
        TestResult c = cvm_table(x, y, g, m);
        check(c.p_lower <= hi + 1e-12 && c.p_upper >= lo - 1e-12 && c.p_lower <= c.p_upper,
              "cvm_table large: bounds of " + m + " grid=" + std::to_string(g) + " overlap the others");
        lo = std::max(lo, c.p_lower);
        hi = std::min(hi, c.p_upper);
      }
    check(hi - lo < 2e-3, "cvm_table large: width");
  }

  // ---- the grid with one FFT per step against the direct sums: larger cases, p from about
  // 0.05 to about 1e-10, multinomial counts and 2 x k tables; the two intervals must overlap,
  // and the FFT bounds are those of the direct sums up to twice the error bound of the FFT
  // (the bins are the same; the error bound is near 1e-11)
  {
    int n_auto_fft = 0;
    for (int it = 0; it < 12; ++it) {
      const int k = 6 + it % 5, n = 400 + 700 * (it % 4);
      Vec p = rand_p(k, it % 3 == 0);
      IVec x = rand_x(p, n, 0.15 * (it % 4));
      const Vec q = detail_ordered::normalized(p, p.size(), "t");
      for (std::string st : {"cvm", "ad"}) {
        const Vec a = detail_ordered::cls_weights(q, st, "t");
        const double wv = detail_ordered::quad_stat(x, q, a);
        std::int64_t wk = 0;
        const auto d0 = detail_ordered::cvm1_bounds(wv, q, a, n, 2048, "binning", wk, 0);
        const auto d1 = detail_ordered::cvm1_bounds(wv, q, a, n, 2048, "binning", wk, 1);
        const auto d2 = detail_ordered::cvm1_bounds(wv, q, a, n, 2048, "auto", wk, -1);
        const std::string tag = "cvm fft/direct k=" + std::to_string(k) + " n=" + std::to_string(n) +
                                " " + st + " [" + std::to_string(d0.lo) + ", " + std::to_string(d0.hi) +
                                "] fft [" + std::to_string(d1.lo) + ", " + std::to_string(d1.hi) + "]";
        check(d1.fft && d1.fft_err < 1e-9 && std::fabs(d1.lo - d0.lo) <= 2 * d1.fft_err + 1e-9 * d0.lo &&
                  std::fabs(d1.hi - d0.hi) <= 2 * d1.fft_err + 1e-9 * d0.hi,
              tag + " err=" + std::to_string(d1.fft_err));
        check(d2.lo <= d0.hi + 1e-12 && d0.lo <= d2.hi + 1e-12, tag + " auto overlaps");
        n_auto_fft += d2.fft;
        // the automatic choice intersects the interval of its trial run with grid / 16 bins
        // (direct sums: d4) with that of the final grid (d0 when it uses the direct sums)
        const auto d3 = detail_ordered::cvm1_bounds(wv, q, a, n, 2048, "binning", wk, -1);
        const auto d4 = detail_ordered::cvm1_bounds(wv, q, a, n, 2048 / 16, "binning", wk, 0);
        check(d3.lo <= d3.hi && d3.lo >= d4.lo && d3.hi <= d4.hi &&
                  (d3.fft || (d3.lo >= d0.lo && d3.hi <= d0.hi)),
              tag + " auto: intersection [" + std::to_string(d3.lo) + ", " + std::to_string(d3.hi) + "]");
      }
      IVec y = rand_x(p, n / 2 + 37, 0.0);
      double wv = 0;
      std::int64_t wk = 0;
      const auto e0 = detail_ordered::cvm2_bounds(x, y, 2048, "binning", wv, wk, 0);
      const auto e1 = detail_ordered::cvm2_bounds(x, y, 2048, "binning", wv, wk, 1);
      check(e1.fft && e1.fft_err < 1e-9 && std::fabs(e1.lo - e0.lo) <= 2 * e1.fft_err + 1e-9 * e0.lo &&
                std::fabs(e1.hi - e0.hi) <= 2 * e1.fft_err + 1e-9 * e0.hi,
            "cvm2 fft/direct k=" + std::to_string(k) + " n=" + std::to_string(n) + " [" +
                std::to_string(e0.lo) + ", " + std::to_string(e0.hi) + "] fft [" +
                std::to_string(e1.lo) + ", " + std::to_string(e1.hi) + "]");
    }
    // a small p-value (about 3e-11): the FFT bounds contain those of the direct sums widened
    // by twice the error bound
    {
      Vec p(10, 0.1);
      IVec x(10, 500);
      x[0] += 160;
      x[9] -= 160;
      const Vec q = detail_ordered::normalized(p, p.size(), "t");
      const Vec a = detail_ordered::cls_weights(q, "cvm", "t");
      const double wv = detail_ordered::quad_stat(x, q, a);
      std::int64_t wk = 0;
      const auto d0 = detail_ordered::cvm1_bounds(wv, q, a, 5000, 4096, "binning", wk, 0);
      const auto d1 = detail_ordered::cvm1_bounds(wv, q, a, 5000, 4096, "binning", wk, 1);
      check(d0.hi < 1e-6 && d1.fft && d1.lo <= d0.hi && d0.lo <= d1.hi &&
                std::fabs(d1.lo - d0.lo) <= 2 * d1.fft_err + 1e-9 * d0.lo &&
                std::fabs(d1.hi - d0.hi) <= 2 * d1.fft_err + 1e-9 * d0.hi,
            "cvm fft small p [" + std::to_string(d0.lo) + ", " + std::to_string(d0.hi) + "]");
    }
    std::printf("cvm, grid with FFT: %d cases of the automatic choice used the FFT\n", n_auto_fft);
  }

  // ---- KS, small p-values: relative error against the enumeration (log scale). The first run
  // of the DP leaves out the transitions below 1e-40; for these cases it was wrong by 1e-6 to
  // 1, and the bound of the mass left out makes the DP run again with a smaller cut.
  {
    auto sci = [](double v) {
      char b[32];
      std::snprintf(b, sizeof b, "%.3e", v);
      return std::string(b);
    };
    double max_rel = 0;
    for (const Vec &p : {Vec{0.2, 0.3, 0.5}, Vec{1.0 / 3, 1.0 / 3, 1.0 / 3}, Vec{0.1, 0.1, 0.8}}) {
      const int n = 100;
      std::vector<std::pair<IVec, double>> all;  // outcome, log probability
      enum_mult(p, n, [&](const IVec &z, double) {
        double l = std::lgamma(n + 1.0);
        for (size_t i = 0; i < z.size(); ++i) l += z[i] * std::log(p[i]) - std::lgamma(z[i] + 1.0);
        all.push_back({z, l});
      });
      std::sort(all.begin(), all.end(), [&](const auto &a, const auto &b) {
        return st_ks(a.first, p) < st_ks(b.first, p);
      });
      for (size_t i = all.size() - 1; i > all.size() / 2; i -= all.size() / 25) {
        const IVec &x = all[i].first;
        const TestResult r = ks_counts(x, p);
        long double e = 0;
        for (const auto &a : all)
          if (st_ks(a.first, p) >= r.statistic * (1 - 1e-9)) e += std::exp(static_cast<long double>(a.second));
        const double rel = std::fabs(r.pvalue - static_cast<double>(e)) / static_cast<double>(e);
        max_rel = std::max(max_rel, rel);
        check(r.exact && rel <= 1e-11,
              "ks_counts small p x=" + desc(x) + " p=" + sci(r.pvalue) + " rel=" + sci(rel));
      }
    }
    for (int k : {3, 4}) {
      const int n1 = 120, N = 240;
      IVec x(k, 0), y(k, 0), K(k);
      x[0] = 105;
      x[1] = 15;
      y[k - 1] = 105;
      y[k - 2] = 15;
      for (int i = 0; i < k; ++i) K[i] = x[i] + y[i];
      const TestResult r = ks_table(x, y);
      auto lch = [](int a, int b) { return std::lgamma(a + 1.0) - std::lgamma(b + 1.0) - std::lgamma(a - b + 1.0); };
      long double e = 0;
      IVec z(k);
      std::function<void(int, int)> rec = [&](int c, int left) {
        if (c == k - 1) {
          if (left > K[c]) return;
          z[c] = left;
          IVec w(k);
          for (int i = 0; i < k; ++i) w[i] = K[i] - z[i];
          if (st_ks2(z, w) < r.statistic * (1 - 1e-9)) return;
          double l = -lch(N, n1);
          for (int i = 0; i < k; ++i) l += lch(K[i], z[i]);
          e += std::exp(static_cast<long double>(l));
          return;
        }
        for (int v = 0; v <= std::min(left, K[c]); ++v) {
          z[c] = v;
          rec(c + 1, left - v);
        }
      };
      rec(0, n1);
      const double rel = std::fabs(r.pvalue - static_cast<double>(e)) / static_cast<double>(e);
      max_rel = std::max(max_rel, rel);
      check(r.exact && rel <= 1e-11,
            "ks_table small p k=" + std::to_string(k) + " p=" + sci(r.pvalue) + " rel=" + sci(rel));
    }
    // a p-value below 1e-300: certified bounds
    const TestResult r = ks_counts({500, 300, 100, 50, 50, 0, 0, 0, 0, 0}, Vec(10, 0.1));
    check(!r.exact && r.p_lower <= r.p_upper && r.pvalue == r.p_upper && r.p_upper < 1e-290 &&
              !r.note.empty(),
          "ks_counts p below 1e-300 [" + sci(r.p_lower) + ", " + sci(r.p_upper) + "]");
    std::printf("ks, small p-values: max relative error %.2e\n", max_rel);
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
  check(throws([] { ks_counts({1, 2}, {0.5, 0.3, 0.2}); }), "throw: length");
  check(throws([] { ks_counts({1, -2, 3}, {0.5, 0.3, 0.2}); }), "throw: negative count");
  check(throws([] { ks_counts({0, 0, 0}, {0.5, 0.3, 0.2}); }), "throw: n = 0");
  check(throws([] { cvm_counts({1, 2, 3}, {0.5, 0.3, 0.2}, "xx"); }), "throw: stat");
  check(throws([] { cvm_counts({1, 2, 3}, {0.5, 0.3, 0.2}, "cvm", "t", 100, "xx"); }), "throw: method");
  check(throws([] { cvm_counts({1, 2, 3}, {0.5, 0.3, 0.2}, "cvm", "t", 100, "lists"); }), "throw: removed method");
  check(throws([] { cvm_table({1, 2, 3}, {3, 2, 1}, 100, "xx"); }), "throw: method (two samples)");
  check(throws([] { watson_counts({1, 2, 3}, {0.5, 0.3, 0.2}, 1e6, "xx"); }), "throw: method (Watson)");
  check(throws([] { watson_counts({1, 2, 3}, {0.5, 0.3, 0.2}, 1e6, "auto", "xx"); }), "throw: variant (Watson)");
  check(throws([] { maxz_counts({1, 2, 3}, {1.0, 0.0, 0.0}); }), "throw: maxz p");
  check(throws([] { box_hypergeometric({1, 2}, {1, 1}, 3); }), "throw: n > N");

  std::printf("multinomial-count cases: %d; checks: %d; failures: %d\n", ncase, checks, failures);
  std::printf("max |error|: ks1 %.2e  ks2 %.2e  box_mult %.2e  box_hyper %.2e  maxz %.2e\n",
              max_err_ks, max_err_ks2, max_err_box, max_err_hbox, max_err_maxz);
  std::printf("cvm, lists with grid = 5000: exact in %d of %d cases; max |error| of the exact results %.2e\n",
              n_cvm_exact, n_cvm, max_err_cvm);
  std::printf("watson, lists: max |error| %.2e\n", max_err_watson);
  std::printf("cvm, grid with FFT (forced): %d runs used the FFT\n", n_cvm_fft);
  return failures;
}
