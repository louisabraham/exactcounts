// Checks the sums of the tail P(T >= t) and the two methods of the binomial and
// hypergeometric tails (TailMethod::Direct and TailMethod::Update, see
// tail_update.hpp):
// 1. TailTracker along random walks of (m, e), binomial and hypergeometric,
//    against the direct sums (tails down to 1e-300);
// 2. multinomial p-values by the rows (k = 3, 4, 5) of both methods against
//    each other and against full enumeration, for large n too;
// 3. multinomial tests for k = 2..8 against full enumeration with pairs of
//    doubles (about 32 digits): p-values from 1 to the smallest one, by the
//    rows and by meet in the middle, distribution function, power, critical
//    values (also with a probability of 1e-9 in p), listing of the most
//    probable outcomes, and the option theta (also for Cressie-Read with
//    lam < 0);
// 4. 2 x k tables (k = 2, 3) of both methods against each other and against
//    full enumeration.
// Relative errors: at most 1e-12 between the two methods (p-values down to
// 1e-40 and below) and in part 3, 4e-12 for single tails, 1e-11 against
// the enumerations of parts 2 and 4. The direct sums and these two references
// have the error of exp(log P) for large counts (bd0 and lgamma near 1e4: up
// to about 1e-12).
// Build: c++ -O2 -std=c++17 -Wall -Wextra -I core core/tests/test_tails.cpp -o /tmp/test_tails
// Exit code: number of failed checks (0 = all passed).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <random>
#include <stdexcept>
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
    detail_tails::TailTracker<multinomial::BinomLaw> tb[2];
    detail_tails::TailTracker<detail_table2k::HypLaw> th[2];
    for (int u = 0; u < 2; ++u) {
      tb[u].law.init(w, 1.0 - w);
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
          ref = u == 1 ? multinomial::binom_upper(tb[u].law, m, e - 1)
                       : multinomial::binom_lower(tb[u].law, m, e + 1);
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
  const double v = multinomial::pvalue(p, x, stat, 2.0 / 3.0, "bypass").pvalue;
  tail_method_option = TailMethod::Auto;
  return v;
}

static void test_multinomial(std::mt19937 &rng) {
  std::uniform_real_distribution<double> U(0.0, 1.0);
  const char *stats[] = {"chisq", "llr", "prob"};
  int small = 0;
  for (int rep = 0; rep < 300; ++rep) {
    const int k = 3 + rep % 3;
    const bool enumerate = U(rng) < 0.4;
    const int n = enumerate ? (k == 3   ? 40 + static_cast<int>(U(rng) * 260)
                               : k == 4 ? 20 + static_cast<int>(U(rng) * 60)
                                        : 15 + static_cast<int>(U(rng) * 25))
                            : static_cast<int>(std::pow(10.0, 2.0 + (k == 5 ? 1.2 : 2.7) * U(rng)));
    Vec p(k);
    double s = 0;
    for (int i = 0; i < k; ++i) s += p[i] = rep % 5 == 0 ? 1.0 : 0.05 + U(rng);
    for (auto &v : p) v /= s;
    // x = n p moved by z sd toward a random corner: p-values from 1 to far
    // below 1e-40
    const double z = 20.0 * U(rng);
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
    if (a < 1e-3) ++small;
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

// ---- 3. multinomial, small cases, against an enumeration with pairs of doubles

using detail_tails::DD;

static double rel_error(double got, DD ref) {  // |got - ref| / ref
  const DD d = detail_tails::add(DD{got, 0.0}, detail_tails::neg(ref));
  return std::abs(d.hi) / ref.hi;
}

// All the outcomes of Mult(n, p), sorted by the statistic T (computed with p).
// tail[i], tail_q[i]: probability of the outcomes i, i + 1, ... under p and q.
struct Enumeration {
  struct Item {
    double T;
    IVec x;
    DD pp, pq;
  };
  std::vector<Item> items;
  std::vector<DD> tail, tail_q;

  // P(x) = n! / n^n prod_i (n p_i)^(x_i) / x_i!, with p normalized here: the
  // sum of the entries of p is not exactly 1.
  static std::vector<std::vector<DD>> factors(const Vec &p, int n) {
    DD sum{0.0, 0.0};
    for (double v : p) sum = detail_tails::add(sum, DD{v, 0.0});
    std::vector<std::vector<DD>> f(p.size(), std::vector<DD>(n + 1));
    for (size_t i = 0; i < p.size(); ++i) {
      const DD m = detail_tails::div(detail_tails::mul(DD{p[i], 0.0}, double(n)), sum);
      f[i][0] = DD{1.0, 0.0};
      for (int v = 1; v <= n; ++v) f[i][v] = detail_tails::div(detail_tails::mul(f[i][v - 1], m), double(v));
    }
    return f;
  }
  Enumeration(const Vec &p, const Vec &q, int n, const std::string &stat, double lam) {
    const int k = static_cast<int>(p.size());
    multinomial::StatTerms tt;
    tt.init(stat, p.data(), k, n, lam);
    const auto fp = factors(p, n), fq = factors(q, n);
    DD c{1.0, 0.0};  // n! / n^n
    for (int v = 1; v <= n; ++v) c = detail_tails::div(detail_tails::mul(c, double(v)), double(n));
    IVec x(k);
    std::function<void(int, int, double, DD, DD)> rec = [&](int i, int left, double T, DD a, DD b) {
      for (int v = i == k - 1 ? left : 0; v <= left; ++v) {
        x[i] = v;
        const double Tv = T + tt(i, v);
        const DD av = detail_tails::mul(a, fp[i][v]), bv = detail_tails::mul(b, fq[i][v]);
        if (i == k - 1)
          items.push_back({Tv, x, av, bv});
        else
          rec(i + 1, left - v, Tv, av, bv);
      }
    };
    rec(0, n, tt.offset, c, c);
    std::sort(items.begin(), items.end(), [](const Item &a, const Item &b) { return a.T < b.T; });
    tail.assign(items.size() + 1, DD{0.0, 0.0});
    tail_q = tail;
    for (size_t i = items.size(); i-- > 0;) {
      tail[i] = detail_tails::add(tail[i + 1], items[i].pp);
      tail_q[i] = detail_tails::add(tail_q[i + 1], items[i].pq);
    }
  }
  // first outcome with T >= t
  size_t first(double t) const {
    return std::lower_bound(items.begin(), items.end(), t,
                            [](const Item &a, double v) { return a.T < v; }) -
           items.begin();
  }
};

static void check_dd(double got, DD ref, const std::string &kind, const std::string &what) {
  if (ref.hi < 1e-290) return;  // the factors can be below the range of a double
  check_rel(rel_error(got, ref), 0.0, 1e-12, kind + " (" + what + ")");
  auto &sm = summary[kind];
  sm.first = std::max(sm.first, rel_error(got, ref));
  sm.second = std::min(sm.second, ref.hi);
}

static void test_enumeration(std::mt19937 &rng) {
  std::uniform_real_distribution<double> U(0.0, 1.0);
  struct Stat { const char *name; double lam; };
  const Stat stats[] = {{"chisq", 1.0}, {"llr", 0.0}, {"cressie_read", 2.0 / 3.0},
                        {"cressie_read", -0.5}, {"prob", 0.0}};
  const int nmax[] = {0, 0, 200, 80, 35, 22, 15, 12, 10};  // by k
  size_t outcomes = 0;
  for (int k = 2; k <= 8; ++k)
    for (int rep = 0; rep < 10; ++rep) {
      const Stat st = stats[rep % 5];
      const int n = rep < 5 ? nmax[k] : 1 + static_cast<int>(U(rng) * nmax[k]);
      // rep 1, 6: uniform; rep 2, 7: one very small probability; else random
      Vec p(k), q(k);
      double sp = 0, sq = 0;
      for (int i = 0; i < k; ++i) {
        p[i] = rep % 5 == 1 ? 1.0 : 0.05 + U(rng);
        if (rep % 5 == 2 && i == k / 2) p[i] = rep == 2 ? 1e-9 : 1e-3;
        q[i] = 0.05 + U(rng);
        sp += p[i];
        sq += q[i];
      }
      for (int i = 0; i < k; ++i) {
        p[i] /= sp;
        q[i] /= sq;
      }
      const Enumeration E(p, q, n, st.name, st.lam);
      outcomes += E.items.size();
      std::vector<size_t> at;  // outcomes tested: the two ends, and others in between
      const int cases = 24;
      for (int i = 0; i <= cases; ++i) at.push_back((E.items.size() - 1) * i / cases);
      for (int i = 1; i <= 12; ++i)  // the last outcomes: the smallest p-values
        at.push_back(E.items.size() - 1 - std::min(E.items.size() - 1, size_t(i)));
      for (size_t i : at) {
        const IVec &x = E.items[i].x;
        const double T = multinomial::observed_threshold(p, x, n, st.name, st.lam, 1e-8);
        const size_t f = E.first(T);
        char what[200];
        std::snprintf(what, sizeof what, "k=%d n=%d %s lam=%.2g p=%.3g", k, n, st.name, st.lam,
                      E.tail[f].hi);
        for (const char *m : {"bypass", "mitm"})
          for (TailMethod tm : {TailMethod::Direct, TailMethod::Update}) {
            tail_method_option = tm;
            const multinomial::PValueResult r = multinomial::pvalue(p, x, st.name, st.lam, m);
            check_dd(r.pvalue, E.tail[f], std::string("p-value, ") + m, what);
            if (!(r.exact && r.method == m && r.p_lower == r.pvalue && r.p_upper == r.pvalue)) {
              ++failures;
              std::printf("FAIL flags of the p-value (%s)\n", what);
            }
          }
        tail_method_option = TailMethod::Auto;
        // t between two values of T: distribution function and power
        const size_t g = std::min(f + 1, E.items.size() - 1);
        const double t = 0.5 * (E.items[g].T + E.items[g > 0 ? g - 1 : 0].T);
        if (g > 0 && E.items[g].T - E.items[g - 1].T < 1e-9 * (1.0 + std::abs(t))) continue;
        const size_t h = E.first(t);
        for (const char *m : {"bypass", "mitm"}) {
          check_dd(multinomial::power(p, q, n, t, st.name, st.lam, m), E.tail_q[h],
                   std::string("power, ") + m, what);
          check_rel(multinomial::cdf(p, n, t, st.name, st.lam, m) + E.tail[h].hi, 1.0, 1e-12,
                    std::string("distribution function, ") + m + " (" + what + ")");
        }
      }
      // critical values: the smallest t with P(T >= t) <= alpha
      for (double alpha : {0.3, 0.05, 1e-4, 1e-12}) {
        if (alpha < 0.01 && k == 8) continue;  // time
        for (const char *m : {"bypass", "mitm"}) {
          const double t = multinomial::critical_value(p, n, alpha, st.name, st.lam, m);
          const size_t i = E.first(t);
          ++checks;
          // the outcomes of the largest value of T below t
          size_t j = i;
          while (j > 0 && E.items[j - 1].T > E.items[i - 1].T - 1e-7 * (1.0 + std::abs(t))) --j;
          const bool small = E.tail[i].hi <= alpha * (1 + 1e-12);
          const bool smallest = i == 0 || E.tail[j].hi > alpha * (1 - 1e-12);
          if (!small || !smallest) {
            ++failures;
            std::printf("FAIL critical value (k=%d n=%d %s %s alpha=%g): t=%.12g tail %.6g, below %.6g\n", k,
                        n, st.name, m, alpha, t, E.tail[i].hi, E.tail[j].hi);
          }
        }
      }
      // theta: an upper bound below theta, or the p-value
      for (int i : {3, 12, 20, 24}) {
        const IVec &x = E.items[at[i]].x;
        const double pv = multinomial::pvalue(p, x, st.name, st.lam).pvalue;
        for (double theta : {1e-6, 0.05, 1.0}) {
          const multinomial::PValueResult r = multinomial::pvalue(p, x, st.name, st.lam, "auto", theta);
          ++checks;
          const bool ok = r.below_theta
                              ? !r.exact && r.method == "chernoff" && r.pvalue < theta &&
                                    r.p_upper == r.pvalue && r.p_lower == 0.0 && pv <= r.pvalue * (1 + 1e-9)
                              : r.exact && r.pvalue == pv;
          if (!ok) {
            ++failures;
            std::printf("FAIL theta (k=%d n=%d %s theta=%g): %.12g, p-value %.12g\n", k, n, st.name,
                        theta, r.pvalue, pv);
          }
        }
      }
      // the most probable outcomes
      if (std::string(st.name) == "prob") {
        const double eps = 0.01;
        const multinomial::HighMassResult h = multinomial::high_mass(p, n, eps);
        double s = 0;
        std::map<IVec, double> pr;
        for (const auto &it : E.items) pr[it.x] = it.pp.hi;
        bool same = h.x.size() == h.prob.size() * k;
        for (size_t i = 0; same && i < h.prob.size(); ++i) {
          const auto it = pr.find(IVec(h.x.begin() + i * k, h.x.begin() + (i + 1) * k));
          same = it != pr.end() && std::abs(h.prob[i] - it->second) <= 1e-12 * it->second;
          if (same) pr.erase(it);  // each outcome once
          s += h.prob[i];
        }
        ++checks;
        if (!same || std::abs(s - h.mass) > 1e-12 || h.mass < 1 - eps) {
          ++failures;
          std::printf("FAIL high_mass (k=%d n=%d): mass %.12g, sum %.12g\n", k, n, h.mass, s);
        }
      }
    }
  // theta with lam < 0: the Newton steps of log_tail_bound were infinite and
  // the call did not end
  {
    const Vec p{0.079312305097571104, 0.1255307337874485, 0.17765797515552642, 0.42098170146122432,
                0.19651728449822967};
    const IVec x{1, 5, 1, 2, 2};
    const double pv = multinomial::pvalue(p, x, "cressie_read", -0.5).pvalue;
    const multinomial::PValueResult r = multinomial::pvalue(p, x, "cressie_read", -0.5, "auto", 1e-6);
    ++checks;
    if (r.below_theta || r.pvalue != pv) {
      ++failures;
      std::printf("FAIL theta, cressie_read lam = -0.5: %.12g, p-value %.12g\n", r.pvalue, pv);
    }
  }
  // names of the methods, and the checks of the arguments
  auto throws = [](const Vec &p, const IVec &x, const char *m) {
    try {
      multinomial::pvalue(p, x, "chisq", 1.0, m);
    } catch (const std::invalid_argument &) {
      return true;
    }
    return false;
  };
  checks += 4;
  // p_i = 0 with x_i = 0: the category is removed; with x_i > 0: p = 0
  const auto z0 = multinomial::pvalue({0.5, 0.5, 0.0}, {3, 4, 0}, "chisq", 1.0, "auto");
  const auto z1 = multinomial::pvalue({0.5, 0.5, 0.0}, {3, 4, 1}, "chisq", 1.0, "auto");
  const auto z2 = multinomial::pvalue({0.5, 0.5}, {3, 4}, "chisq", 1.0, "auto");
  if (!throws({0.5, 0.5}, {3, 4}, "bb") || !throws({0.5, 0.5, -0.1}, {3, 4, 0}, "auto") ||
      throws({0.5, 0.5}, {3, 4}, "bypass") || !(z0.pvalue == z2.pvalue && z1.pvalue == 0.0)) {
    ++failures;
    std::printf("FAIL checks of the arguments\n");
  }
  std::printf("enumeration with pairs of doubles: %zu outcomes\n", outcomes);
}

// ---- 4. 2 x k tables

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
  test_enumeration(rng);
  test_2xk(rng);
  for (const auto &kv : summary)
    std::printf("%-40s worst relative error %.2g, smallest value %.2g\n", kv.first.c_str(),
                kv.second.first, kv.second.second);
  std::printf("%d checks, %d failures\n", checks, failures);
  return failures;
}
