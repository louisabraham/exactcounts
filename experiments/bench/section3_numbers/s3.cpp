// Measurements of Section 3.4 of paper/methods.tex: the exact lists of the Cramer-von Mises
// test, and the lists and the grid of the Watson test. run.py builds and runs it.
//
//   s3 cvm  <k> <n> <pi> <t>              CvM, multinomial counts
//   s3 cvm2 <k> <n1> <n2> <t>             CvM, 2 x k table
//   s3 watson-lists <k> <n> <pi> <t>      Watson U^2, lists of the pairs (A, B)
//   s3 watson-grid <k> <n> <pi> <t> <cells>   Watson U^2, grid with `cells` cells
//   s3 <mode>-solve ... <target>          find t (in place of <t>) so that p is near target
//
// pi: unif (uniform), lin (pi_c proportional to 1 + c / k, the null of the benchmark of
// Section 5) or benford (k = 9, pi_d = log10(1 + 1 / d)).
//
// The counts: the expected counts plus t sqrt(expected count) times a fixed pattern (1 in
// the first cell, 0.5 in the second, -0.5 in the cell before the last, for k >= 4); the
// largest cell with no shift takes the rest, so the sum stays n. For a 2 x k table, the
// first row has these counts with the total n1, and the second row has its expected counts.
//
// Time: as experiments/bench/tools.py: if the first call takes more than 0.5 s, its time;
// else the call is repeated r times, r doubled until the r calls take 0.2 s, and the time is
// the median of 3 such means. One thread. Prints one JSON line.
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "exactcounts/ordered.hpp"

using namespace exactcounts;
namespace d = exactcounts::detail_ordered;

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

template <class F>
static double timed(F f) {
  double t0 = now();
  f();
  const double first = now() - t0;
  if (first > 0.5) return first;
  long r = 1;
  for (;;) {
    t0 = now();
    for (long i = 0; i < r; ++i) f();
    if (now() - t0 >= 0.2) break;
    r *= 2;
  }
  std::vector<double> m;
  for (int j = 0; j < 3; ++j) {
    t0 = now();
    for (long i = 0; i < r; ++i) f();
    m.push_back((now() - t0) / r);
  }
  std::sort(m.begin(), m.end());
  return m[1];
}

// bisection on t in [0, tmax]; logp(t) decreases with t. p is a step function of t (the
// counts are integers): the end of the last interval with p nearer to the target (in log).
template <class F>
static double solve(F logp, double target, double tmax) {
  const double lt = std::log(target);
  double lo = 0, hi = tmax, plo = logp(lo), phi = logp(hi);
  for (int it = 0; it < 40; ++it) {
    const double mid = 0.5 * (lo + hi), pm = logp(mid);
    if (pm > lt) {
      lo = mid;
      plo = pm;
    } else {
      hi = mid;
      phi = pm;
    }
    if (hi - lo < 2e-3 * hi) break;
  }
  return std::fabs(plo - lt) < std::fabs(phi - lt) ? lo : hi;
}

static std::vector<double> probs(const std::string &name, int k) {
  std::vector<double> p(k);
  for (int i = 0; i < k; ++i) {
    if (name == "unif") p[i] = 1.0 / k;
    else if (name == "lin") p[i] = 1.0 + static_cast<double>(i) / k;
    else if (name == "benford") p[i] = std::log10(1.0 + 1.0 / (i + 1));
    else std::exit(2);
  }
  double s = 0;
  for (double v : p) s += v;
  for (double &v : p) v /= s;
  return p;
}

static std::vector<int> counts(const std::vector<double> &p, int n, double t) {
  const int k = static_cast<int>(p.size());
  std::vector<double> u(k, 0.0);
  u[0] = 1.0;
  if (k >= 4) {
    u[1] = 0.5;
    u[k - 2] = -0.5;
  }
  std::vector<int> x(k);
  int s = 0;
  for (int i = 0; i < k; ++i) {
    x[i] = std::max(0, static_cast<int>(std::lround(n * p[i] + t * u[i] * std::sqrt(n * p[i]))));
    s += x[i];
  }
  int big = -1;  // the largest cell with no shift
  for (int i = 0; i < k; ++i)
    if (u[i] == 0 && (big < 0 || p[i] * (1 + 1e-12) > p[big])) big = i;
  x[big] += n - s;
  return x;
}

static std::string ivec(const std::vector<int> &x) {
  std::string s = "[";
  for (std::size_t i = 0; i < x.size(); ++i) s += (i ? ", " : "") + std::to_string(x[i]);
  return s + "]";
}

// Sizes of the exact lists of a chain (the same chain as d::sum_bounds with method "auto").
// For each step c that builds lists, a run of d::exact_lists stops at the first destination
// of step c + 1 and gives the lists of step c (ChainStart). The stop: tick() adds 2^61 to the
// work counter at that step, above max_work = 2^60. One more step is added to the chain, so
// that the lists of the last step that builds lists can be seen too.
struct ListSizes {
  long long max_state = 0;   // largest list of one state (number of values)
  long long max_step = 0;    // largest number of values of one step (all its states)
  long long total = 0;       // number of values of all the steps
  long long max_states = 0;  // largest number of states of one step
  int seen = 0;              // steps whose lists were seen
};

template <class RowFn, class TFn>
static ListSizes list_sizes(int steps, double wt, double cutmass, int B, RowFn rowfn, TFn tfn) {
  ListSizes out;
  for (int target = 1; target < steps; ++target) {
    d::ChainStart start;
    d::ListOpts o;
    o.B = B;
    o.thi = o.tlo = wt;
    o.tol = 1e-12 * wt;
    o.start = &start;
    o.max_work = static_cast<std::int64_t>(1) << 60;
    std::int64_t work = 0;
    int cur = -1;
    const d::ListOut r = d::exact_lists(
        steps + 1, o,
        [&](int c, int s, d::Row &R) {
          cur = c;
          if (c >= steps) {  // the step added: no row
            R.lo = 1;
            R.hi = 0;
            R.f.clear();
            return 0.0;
          }
          rowfn(c, s, R);
          return cutmass;
        },
        [&](int c, int, int j, double &dlo, double &dhi) { dlo = dhi = c < steps ? tfn(c, j) : 0.0; },
        [](int, int) { return 0.0; },
        [&] {
          if (cur == target) work += static_cast<std::int64_t>(1) << 61;
        },
        work);
    if (!r.stopped || start.c != target) continue;  // all values final, or more than B values
    ++out.seen;
    const long long ns = static_cast<long long>(start.src.size());
    out.max_states = std::max(out.max_states, ns);
    for (long long i = 0; i < ns; ++i)
      out.max_state = std::max(out.max_state, static_cast<long long>(start.off[i + 1] - start.off[i]));
    const long long tot = static_cast<long long>(start.lo.size());
    out.max_step = std::max(out.max_step, tot);
    out.total += tot;
  }
  return out;
}

// p of the same chain with no stop, to check that the lambdas are those of the library
template <class RowFn, class TFn>
static d::ListOut list_run(int steps, double wt, double cutmass, int B, RowFn rowfn, TFn tfn,
                           std::int64_t &work) {
  d::ListOpts o;
  o.B = B;
  o.thi = o.tlo = wt;
  o.tol = 1e-12 * wt;
  return d::exact_lists(
      steps, o,
      [&](int c, int s, d::Row &R) {
        rowfn(c, s, R);
        return cutmass;
      },
      [&](int c, int, int j, double &dlo, double &dhi) { dlo = dhi = tfn(c, j); },
      [](int, int) { return 0.0; }, [] {}, work);
}

static void print_result(const char *name, const TestResult &r) {
  std::printf("\"%s\": {\"p\": %.17g, \"p_lower\": %.17g, \"p_upper\": %.17g, \"exact\": %s, "
              "\"method\": \"%s\", \"work\": %lld}",
              name, r.pvalue, r.p_lower, r.p_upper, r.exact ? "true" : "false", r.method.c_str(),
              static_cast<long long>(r.work));
}

static const int kBig = 1 << 21;  // B of the runs that measure the lists

int main(int argc, char **argv) {
  if (argc < 2) return 2;
  const std::string mode = argv[1];
  const bool solving = mode.size() > 6 && mode.compare(mode.size() - 6, 6, "-solve") == 0;
  const std::string kind = solving ? mode.substr(0, mode.size() - 6) : mode;
  int a = 2;
  if (kind == "cvm" || kind == "cvm2") {
    const bool two = kind == "cvm2";
    const int k = std::atoi(argv[a++]);
    const int n1 = std::atoi(argv[a++]);
    const int n2 = two ? std::atoi(argv[a++]) : 0;
    const std::string pin = two ? "unif" : argv[a++];
    const double targ = std::atof(argv[a++]);
    const std::vector<double> p = probs(pin, k);
    std::vector<int> y(k, n2 / k);  // 2 x k table: second row at its expected counts
    y[k - 1] += n2 - (n2 / k) * k;
    auto test = [&](const std::vector<int> &x, int grid) {
      return two ? cvm_table(x, y, grid, "auto") : cvm_counts(x, p, "cvm", "t", grid, "auto");
    };
    if (solving) {
      const double t = solve(
          [&](double tt) {
            const std::vector<int> x = counts(p, n1, tt);
            if (*std::min_element(x.begin(), x.end()) < 0) return std::log(1e-300);
            return std::log(std::max(1e-300, test(x, 2000).p_upper));
          },
          targ, 15.0);
      std::printf("{\"t\": %.6f}\n", t);
      return 0;
    }
    const std::vector<int> x = counts(p, n1, targ);
    // the chain of the library (cvm1_bounds, cvm2_bounds)
    int steps = k - 1;
    double wt = 0, cutmass = 0;
    std::vector<double> P, r, wgt;
    std::vector<int> cnt(k), leftc(k), Cafter(k);
    double coef = 0, dn1 = n1, dn2 = n2;
    if (!two) {
      const std::vector<double> q = d::normalized(p, k, "s3");
      wgt = d::cls_weights(q, "cvm", "t");
      wt = d::quad_stat(x, q, wgt) * (1 - d::kRtol);
      P = d::cumsum(q);
      r = d::chain_ratios(q);
      cutmass = d::kPmfCut * (n1 + 1.0);
    } else {
      long long N = 0;
      for (int c = 0; c < k; ++c) {
        cnt[c] = x[c] + y[c];
        N += cnt[c];
      }
      coef = static_cast<double>(static_cast<long long>(n1) * n2) / static_cast<double>(N * N);
      long long left = N, C = 0;
      for (int c = 0; c < k; ++c) {
        leftc[c] = static_cast<int>(left);
        C += cnt[c];
        left -= cnt[c];
        Cafter[c] = static_cast<int>(C);
      }
      cutmass = d::kPmfCut * (n1 + 1.0);
    }
    auto term2 = [&](long long s, long long C, int c) {
      const double u = s / dn1 - (C - s) / dn2;
      return coef * cnt[c] * (u * u);
    };
    if (two) {
      double w = 0;
      long long S1 = 0;
      for (int c = 0; c < k; ++c) {
        S1 += x[c];
        w += term2(S1, Cafter[c], c);
      }
      wt = w * (1 - d::kRtol);
    }
    auto rowfn = [&](int c, int s, d::Row &R) {
      if (two) d::hyper_row(R, cnt[c], leftc[c], n1 - s, 0, cnt[c], d::kPmfCut);
      else d::binom_row(R, n1 - s, r[c], 0, n1 - s, d::kPmfCut);
      R.lo += s;
      R.hi += s;
    };
    auto tfn = [&](int c, int j) {
      if (two) return term2(j, Cafter[c], c);
      const double Z = j - n1 * P[c];
      return wgt[c] * (Z * Z) / n1;
    };
    const ListSizes ls = list_sizes(steps, wt, cutmass, kBig, rowfn, tfn);
    std::int64_t wk = 0;
    const d::ListOut full = list_run(steps, wt, cutmass, kBig, rowfn, tfn, wk);
    // time with the default grid (2000 values per state), and with the exact lists
    TestResult rdef, rlist;
    const double tdef = timed([&] { rdef = test(x, 2000); });
    int B = std::max(2000, static_cast<int>(ls.max_state));
    double tlist = tdef;
    rlist = rdef;
    if (B > 2000 || !rdef.exact) {
      for (; B <= kBig; B *= 2) {
        TestResult t1 = test(x, B);
        if (t1.exact) break;
      }
      if (B > kBig) B = kBig;
      tlist = timed([&] { rlist = test(x, B); });
    }
    std::printf("{\"kind\": \"%s\", \"k\": %d, \"n\": %d, \"n2\": %d, \"pi\": \"%s\", \"t\": %.6f, "
                "\"x\": %s, \"y\": %s, ",
                kind.c_str(), k, n1, n2, pin.c_str(), targ, ivec(x).c_str(),
                two ? ivec(y).c_str() : "null");
    print_result("default", rdef);
    std::printf(", \"seconds_default\": %.6g, ", tdef);
    print_result("lists", rlist);
    std::printf(", \"grid_lists\": %d, \"seconds_lists\": %.6g, ", B, tlist);
    std::printf("\"direct\": {\"stopped\": %s, \"lo\": %.17g, \"hi\": %.17g, \"exact\": %s, \"work\": %lld}, ",
                full.stopped ? "true" : "false", full.lo, full.hi, full.exact ? "true" : "false",
                static_cast<long long>(wk));
    std::printf("\"list_steps\": %d, \"steps_seen\": %d, \"max_state\": %lld, \"max_step\": %lld, "
                "\"total\": %lld, \"max_states\": %lld}\n",
                steps - 1, ls.seen, ls.max_state, ls.max_step, ls.total, ls.max_states);
    return 0;
  }
  if (kind == "watson-lists" || kind == "watson-grid") {
    const bool grid = kind == "watson-grid";
    const int k = std::atoi(argv[a++]);
    const int n = std::atoi(argv[a++]);
    const std::string pin = argv[a++];
    const double targ = std::atof(argv[a++]);
    const double cells = grid ? std::atof(argv[a++]) : 1e8;
    const std::vector<double> p = probs(pin, k);
    if (solving) {
      // p of the grid with 1e7 cells (middle of the bounds), or of the lists
      const double t = solve(
          [&](double tt) {
            const std::vector<int> x = counts(p, n, tt);
            if (*std::min_element(x.begin(), x.end()) < 0) return std::log(1e-300);
            const TestResult r = watson_counts(x, p, grid ? 1e7 : 1e8, grid ? "grid" : "auto");
            return std::log(std::max(1e-300, grid ? 0.5 * (r.p_lower + r.p_upper) : r.p_upper));
          },
          targ, 15.0);
      std::printf("{\"t\": %.6f}\n", t);
      return 0;
    }
    const std::vector<int> x = counts(p, n, targ);
    std::printf("{\"kind\": \"%s\", \"k\": %d, \"n\": %d, \"pi\": \"%s\", \"t\": %.6f, \"x\": %s, ",
                kind.c_str(), k, n, pin.c_str(), targ, ivec(x).c_str());
    if (grid) {
      TestResult r;
      const double t0 = now();
      r = watson_counts(x, p, cells, "grid");
      const double sec = now() - t0;
      print_result("grid", r);
      std::printf(", \"cells\": %.6g, \"seconds\": %.6g, \"width\": %.6g}\n", cells, sec,
                  r.p_upper - r.p_lower);
      return 0;
    }
    // the public call (method "auto", 1e8 cells: lists up to 6.25e6 points in a step)
    TestResult rdef;
    const double tdef = timed([&] { rdef = watson_counts(x, p, 1e8); });  // 1e8 cells: the old default
    // the lists alone, with no limit
    const std::vector<double> q = d::normalized(p, k, "s3");
    const double u = d::watson_stat(x, q);
    double lo = 0, hi = 1;
    std::int64_t work = 0;
    bool ok = false;
    const double tl = timed([&] {
      work = 0;
      ok = d::watson1_lists(u, q, n, static_cast<std::size_t>(4e9), static_cast<std::int64_t>(4e18), lo, hi, work);
    });
    // the largest number of points of one step: the smallest max_points with no stop
    long long good = 1, bad = 0;
    for (;;) {
      double l2, h2;
      std::int64_t w2 = 0;
      if (d::watson1_lists(u, q, n, static_cast<std::size_t>(good), static_cast<std::int64_t>(4e18), l2, h2, w2)) break;
      bad = good;
      good *= 2;
    }
    while (good - bad > 1) {
      const long long mid = (good + bad) / 2;
      double l2, h2;
      std::int64_t w2 = 0;
      if (d::watson1_lists(u, q, n, static_cast<std::size_t>(mid), static_cast<std::int64_t>(4e18), l2, h2, w2)) good = mid;
      else bad = mid;
    }
    print_result("default", rdef);
    std::printf(", \"seconds_default\": %.6g, \"lists\": {\"ok\": %s, \"lo\": %.17g, \"hi\": %.17g, "
                "\"work\": %lld}, \"seconds_lists\": %.6g, \"max_step\": %lld}\n",
                tdef, ok ? "true" : "false", lo, hi, static_cast<long long>(work), tl, good);
    return 0;
  }
  return 2;
}
