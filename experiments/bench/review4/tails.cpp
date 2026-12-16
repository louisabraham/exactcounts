// Measurement 1: the direct sum of the tail (small p-values), one thread.
// usage: tails FAMILY SHAPE STAT MAX_N MAX_SECONDS
//   FAMILY: mn (multinomial, k = number of shares) or t23 (2 x 3 tables)
//   SHAPE:  shares of the categories or columns, e.g. 0.5,0.3,0.2
//   STAT:   chisq or prob
// Two builds (run.py): the headers of the core (times), or the counted copy
// of make_counted.py with -DCOUNTED (numbers of rows, steps, new sums).
// Output: one JSON line per n (half decades from 1e3) and target p.
// The observation: expected counts, with d units moved from the first
// category to the last one; d is found by secant steps so that p is near the target.
// A target is not run for larger n when a pass is expected to take more than
// MAX_SECONDS (last time x the growth of the last step).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include "exactcounts/exactcounts.hpp"

using namespace exactcounts;
namespace mn = exactcounts::multinomial;

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
static double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

// The two passes of multinomial::pvalue_rows_impl, one at a time.
struct Multi {
  std::vector<double> p;
  std::string stat;
  mn::SublevelScan s;
  std::vector<int> order;
  int n = 0;
  void first(const std::vector<int>& x, double& t_setup, double& t_pass, double& pv) {
    const int d = (int)p.size();
    n = 0;
    for (int v : x) n += v;
    mn::cached_tables().ensure(n);  // log factorials: not timed
    const double t0 = now();
    mn::scan_setup(s, order, p, n, stat, 2.0 / 3.0, 0.0);
    std::vector<int> so(d);
    for (int c = 0; c < d; ++c) so[order[c]] = c;
    double t = s.offset;
    for (int i = 0; i < d; ++i) t += s.terms(so[i], x[i]);
    mn::scan_set_threshold(s, t - 1e-8 * std::max(std::abs(t), 1.0));
    const double t1 = now();
    s.rec(d - 1, n, 0.0, mn::cached_tables().h[n]);
    t_pass = now() - t1;
    t_setup = t1 - t0;
    pv = 1.0 - (s.mass + s.mass_comp);
  }
  double tail(TailMethod m, double& t) {
    tail_method_option = m;
    const double t0 = now();
    const double pv = mn::rows_tail_pass(s, n);
    t = now() - t0;
    tail_method_option = TailMethod::Auto;
    return pv;
  }
};

int main(int argc, char** argv) {
  if (argc < 6) return 2;
  const std::string fam = argv[1], shape = argv[2], stat = argv[3];
  const double max_n = std::atof(argv[4]), max_s = std::atof(argv[5]);
  std::vector<double> w;
  {
    std::stringstream ss(shape);
    for (std::string f; std::getline(ss, f, ',');) w.push_back(std::atof(f.c_str()));
    double t = 0;
    for (double v : w) t += v;
    for (double& v : w) v /= t;
  }
  const int k = (int)w.size();
  const bool multi = fam == "mn";
  const double targets[3] = {1e-4, 1e-10, 1e-20};
  double last[3][2] = {}, prev[3][2] = {};  // times of the last two n: update, direct
  bool stop[3][2] = {};
  Multi M;
  M.p = w;
  M.stat = stat;
  for (int e = 6; e <= 14; ++e) {
    const int n = (int)std::lround(std::pow(10.0, e / 2.0));
    if (n > max_n * 1.001) break;
    std::vector<int> base(k), cols(k);
    const int n1 = multi ? n : n / 2;
    int tot = 0;
    for (int i = 0; i < k; ++i) tot += cols[i] = (int)std::lround(n * w[i]);
    cols[0] += n - tot;
    tot = 0;
    for (int i = 0; i < k; ++i) tot += base[i] = multi ? cols[i] : (int)std::lround(double(n1) * cols[i] / n);
    base[0] += n1 - tot;
    auto obs = [&](int d) {
      std::vector<int> x = base;
      x[0] -= d;
      x[k - 1] += d;
      return x;
    };
    auto table = [&](int d, TailMethod m, double& t) {
      const std::vector<int> x = obs(d);
      std::vector<int> y(k);
      for (int i = 0; i < k; ++i) y[i] = cols[i] - x[i];
      tail_method_option = m;
      const double t0 = now();
      const double pv = table_2xk(x, y, stat).pvalue;
      t = now() - t0;
      tail_method_option = TailMethod::Auto;
      return pv;
    };
    for (int ti = 0; ti < 3; ++ti) {
      for (int m = 0; m < 2; ++m)
        if (last[ti][m] > 0 && prev[ti][m] > 0 && last[ti][m] * std::max(1.0, last[ti][m] / prev[ti][m]) > max_s)
          stop[ti][m] = true;
      if (stop[ti][0]) continue;
      double ts, tf, tu = 0, td = 0, p1;
      auto pval = [&](int d) {
        if (!multi) return table(d, TailMethod::Update, tu);
        M.first(obs(d), ts, tf, p1);
        return M.tail(TailMethod::Update, tu);
      };
      // log p is close to a linear function of d^2
      const double lt = std::log(targets[ti]);
      const double unit = multi ? (1 / w[0] + 1 / w[k - 1]) / n : 4.0 * (1.0 / cols[0] + 1.0 / cols[k - 1]);
      const int dmax = multi ? base[0] : std::min(base[0], cols[k - 1] - base[k - 1]);
      double d2 = -2 * lt / unit, slope = -unit / 2;
      int d = 0;
      double pv = 1;
      for (int it = 0; it < 5; ++it) {
        const int dn = std::min(dmax, (int)std::lround(std::sqrt(std::max(d2, 1.0))));
        if (dn == d) break;
        d = dn;
        pv = pval(d);
        const double miss = std::log(std::max(pv, 1e-300)) - lt;
        if (std::fabs(miss) < 0.4) break;
        d2 = double(d) * d - miss / slope;
      }
      std::printf("{\"family\": \"%s\", \"k\": %d, \"shape\": \"%s\", \"stat\": \"%s\", \"n\": %d, \"target\": %g, "
                  "\"d\": %d, ", fam.c_str(), k, shape.c_str(), stat.c_str(), n, targets[ti], d);
#ifdef COUNTED
      auto put = [&](const char* name) {
        const TailCount& c = tail_count;
        std::printf("\"%s\": {\"rows\": %lld, \"nodes\": %lld, \"calls\": %lld, \"steps\": %lld, "
                    "\"sums_first\": %lld, \"sums_long\": %lld, \"sums_edge\": %lld, \"sums_error\": %lld, "
                    "\"terms_first\": %lld, \"terms_long\": %lld, \"terms_edge\": %lld, \"terms_error\": %lld, "
                    "\"direct_sums\": %lld, \"direct_terms\": %lld}, ",
                    name, c.rows, c.nodes, c.calls, c.steps, c.sums[0], c.sums[1], c.sums[2], c.sums[3], c.terms[0],
                    c.terms[1], c.terms[2], c.terms[3], c.direct_sums, c.direct_terms);
      };
      if (multi) M.first(obs(d), ts, tf, p1);
      auto run = [&](TailMethod m, double& t) {
        tail_count = TailCount();
        return multi ? M.tail(m, t) : table(d, m, t);
      };
      pv = run(TailMethod::Update, tu);
      put("update");
      // no limit on the bound of the rounding error: the updates alone
      tail_rel_tol = 1e300;
      double tfree;
      const double pf = run(TailMethod::Update, tfree);
      put("free");
      // times of both, in turn (median of 1 to 15 rounds of at least 2 ms)
      std::vector<double> vu, vf;
      for (int it = 0; it < (tu > 1 ? 1 : 15); ++it) {
        const int reps = std::max(1, (int)(2e-3 / std::max(1e-9, tu)));
        double su = 0, sf = 0, t;
        for (int q = 0; q < reps; ++q) {
          tail_rel_tol = 1e-13;
          run(TailMethod::Update, t);
          su += t;
          tail_rel_tol = 1e300;
          run(TailMethod::Update, t);
          sf += t;
        }
        vu.push_back(su / reps);
        vf.push_back(sf / reps);
        if (it >= 2 && (vu[0] + vf[0]) * (it + 1) * reps > 1) break;
      }
      tail_rel_tol = 1e-13;
      tu = median(vu);
      std::printf("\"t_update\": %.6g, \"t_free\": %.6g, ", tu, median(vf));
      double pd = -1;
      if (!stop[ti][1]) {
        pd = run(TailMethod::Direct, td);
        put("direct");
      }
      std::printf("\"p\": %.17g, \"p_free\": %.17g, \"p_direct\": %.17g}\n", pv, pf, pd);
#else
      // the passes in turn: at least 5 rounds and 0.3 s, at most 25 rounds; one
      // round when it takes more than 2 s
      std::vector<double> a, b, c, f;
      double spent = 0, pd = -1;
      for (int it = 0; it < 25 && (it == 0 || (spent < 2 && (it < 5 || spent < 0.3))); ++it) {
        const double t0 = now();
        const int reps = it == 0 ? 1 : std::max(1, (int)(2e-3 / std::max(1e-9, spent / it)));
        double sa = 0, sb = 0, sc = 0, sf = 0;
        for (int q = 0; q < reps; ++q) {
          if (multi) {
            M.first(obs(d), ts, tf, p1);
            sf += ts; sa += tf;
            pv = M.tail(TailMethod::Update, tu);
          } else {
            pv = table(d, TailMethod::Update, tu);
          }
          sb += tu;
          if (!stop[ti][1]) pd = multi ? M.tail(TailMethod::Direct, td) : table(d, TailMethod::Direct, td);
          sc += td;
        }
        f.push_back(sf / reps); a.push_back(sa / reps); b.push_back(sb / reps); c.push_back(sc / reps);
        spent += now() - t0;
      }
      tu = median(b);
      td = stop[ti][1] ? 0 : median(c);
      std::printf("\"p\": %.17g, \"p_direct\": %.17g, \"t_setup\": %.6g, \"t_first\": %.6g, \"t_update\": %.6g, "
                  "\"t_direct\": %.6g, \"rounds\": %zu}\n", pv, pd, median(f), median(a), tu, td, a.size());
#endif
      std::fflush(stdout);
      prev[ti][0] = last[ti][0]; last[ti][0] = tu;
      prev[ti][1] = last[ti][1]; last[ti][1] = td;
    }
  }
}
