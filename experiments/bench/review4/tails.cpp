// Measurement 1: the direct sum of the tail P(T >= t), one thread.
// usage: tails FAMILY SHAPE STAT MAX_N MAX_SECONDS
//   FAMILY: mn (multinomial, rows method, k = number of shares) or t23 (2 x 3
//           tables)
//   SHAPE:  shares of the categories or columns, e.g. 0.5,0.3,0.2
//   STAT:   chisq or prob
// Two builds (run.py): the headers of the core (times), or the counted copy
// of make_counted.py with -DCOUNTED (numbers of rows, update steps, sums of a
// tail from its end and their reasons).
// Output: one JSON line per n (half decades from 1e3) and target p.
// The observation: expected counts, with d units moved from the first
// category to the last one; d is found by secant steps so that p is near the
// target. A target is not run for larger n when a pass is expected to take
// more than MAX_SECONDS (last time x the growth of the last step).
// Each case is computed with the updates of the tails (TailMethod::Update, the
// default) and with each tail summed again from its end (TailMethod::Direct).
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

// The rows method of multinomial::pvalue, with its set-up apart.
struct Multi {
  std::vector<double> p;
  std::string stat;
  mn::SublevelScan s;
  std::vector<int> order;
  // set-up of the scan (no threshold yet), then the pass: P(T >= T(x) - tau)
  double run(const std::vector<int>& x, TailMethod m, double& t_setup, double& t_pass) {
    int n = 0;
    for (int v : x) n += v;
    mn::cached_tables().ensure(n);  // log factorials: not timed
    tail_method_option = m;
    const double t0 = now();
    mn::scan_setup(s, order, p, n, stat, 2.0 / 3.0);
    const double t = mn::observed_threshold(p, x, n, stat, 2.0 / 3.0, 1e-8);
    const double t1 = now();
    const double pv = s.tail_at(t);
    t_pass = now() - t1;
    t_setup = t1 - t0;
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
  }
  const int k = (int)w.size();
  const bool multi = fam == "mn";
  constexpr int NT = 4;
  const double targets[NT] = {0.5, 1e-3, 1e-8, 1e-20};
  double last[NT][2] = {}, prev[NT][2] = {};  // times of the last two n: update, direct
  bool stop[NT][2] = {};
  Multi M;
  M.p = mn::checked_probs(w, "p");  // normalized as pvalue() does
  M.stat = stat;
  for (int e = 6; e <= 14; ++e) {
    const int n = (int)std::lround(std::pow(10.0, e / 2.0));
    if (n > max_n * 1.001) break;
    std::vector<int> base(k), cols(k);
    const int n1 = multi ? n : n / 2;
    int tot = 0;
    for (int i = 0; i < k; ++i) tot += cols[i] = (int)std::lround(n * M.p[i]);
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
    // p-value of the observation d with the method m; t: time of the pass,
    // ts: time of the set-up (multinomial; the whole call for tables)
    auto pval = [&](int d, TailMethod m, double& t, double& ts) {
      const std::vector<int> x = obs(d);
      if (multi) return M.run(x, m, ts, t);
      std::vector<int> y(k);
      for (int i = 0; i < k; ++i) y[i] = cols[i] - x[i];
      tail_method_option = m;
      const double t0 = now();
      const double pv = table_2xk(x, y, stat).pvalue;
      t = now() - t0;
      ts = 0;
      tail_method_option = TailMethod::Auto;
      return pv;
    };
    for (int ti = 0; ti < NT; ++ti) {
      for (int m = 0; m < 2; ++m)
        if (last[ti][m] > 0 && prev[ti][m] > 0 && last[ti][m] * std::max(1.0, last[ti][m] / prev[ti][m]) > max_s)
          stop[ti][m] = true;
      if (stop[ti][0]) continue;
      double tu = 0, td = 0, ts = 0;
      // log p is close to a linear function of d^2
      const double lt = std::log(targets[ti]);
      const double unit = multi ? (1 / M.p[0] + 1 / M.p[k - 1]) / n : 4.0 * (1.0 / cols[0] + 1.0 / cols[k - 1]);
      const int dmax = multi ? base[0] : std::min(base[0], cols[k - 1] - base[k - 1]);
      double d2 = -2 * lt / unit, slope = -unit / 2;
      int d = -1;
      double pv = 1;
      for (int it = 0; it < 6; ++it) {
        const int dn = std::min(dmax, (int)std::lround(std::sqrt(std::max(d2, 0.0))));
        if (dn == d) break;
        d = dn;
        pv = pval(d, TailMethod::Update, tu, ts);
        const double miss = std::log(std::max(pv, 1e-300)) - lt;
        if (std::fabs(miss) < 0.3) break;
        d2 = double(d) * d - miss / slope;
      }
      std::printf("{\"family\": \"%s\", \"k\": %d, \"shape\": \"%s\", \"stat\": \"%s\", \"n\": %d, \"target\": %g, "
                  "\"d\": %d, ", fam.c_str(), k, shape.c_str(), stat.c_str(), n, targets[ti], d);
#ifdef COUNTED
      auto put = [&](const char* name) {
        const TailCount& c = tail_count;
        std::printf("\"%s\": {\"rows\": %lld, \"nodes\": %lld, \"calls\": %lld, \"steps\": %lld, "
                    "\"sums_first\": %lld, \"sums_jump\": %lld, \"sums_edge\": %lld, \"sums_error\": %lld, "
                    "\"sums_tiny\": %lld, \"terms_first\": %lld, \"terms_jump\": %lld, \"terms_edge\": %lld, "
                    "\"terms_error\": %lld, \"terms_tiny\": %lld, \"direct_sums\": %lld, \"direct_terms\": %lld}, ",
                    name, c.rows, c.nodes, c.calls, c.steps, c.sums[0], c.sums[1], c.sums[2], c.sums[3], c.sums[4],
                    c.terms[0], c.terms[1], c.terms[2], c.terms[3], c.terms[4], c.direct_sums, c.direct_terms);
      };
      tail_count = TailCount();
      pv = pval(d, TailMethod::Update, tu, ts);
      put("update");
      double pd = -1;
      if (!stop[ti][1]) {
        tail_count = TailCount();
        pd = pval(d, TailMethod::Direct, td, ts);
        put("direct");
      }
      std::printf("\"p\": %.17g, \"p_direct\": %.17g}\n", pv, pd);
#else
      // the two methods in turn: at least 5 rounds and 0.3 s, at most 25
      // rounds; one round when it takes more than 2 s
      std::vector<double> a, b, c;
      double spent = 0, pd = -1;
      for (int it = 0; it < 25 && (it == 0 || (spent < 2 && (it < 5 || spent < 0.3))); ++it) {
        const double t0 = now();
        const int reps = it == 0 ? 1 : std::max(1, (int)(2e-3 / std::max(1e-9, spent / it)));
        double sa = 0, sb = 0, sc = 0;
        for (int q = 0; q < reps; ++q) {
          pv = pval(d, TailMethod::Update, tu, ts);
          sa += ts;
          sb += tu;
          if (!stop[ti][1]) pd = pval(d, TailMethod::Direct, td, ts);
          sc += td;
        }
        a.push_back(sa / reps);
        b.push_back(sb / reps);
        c.push_back(sc / reps);
        spent += now() - t0;
      }
      tu = median(b);
      td = stop[ti][1] ? 0 : median(c);
      std::printf("\"p\": %.17g, \"p_direct\": %.17g, \"t_setup\": %.6g, \"t_update\": %.6g, \"t_direct\": %.6g, "
                  "\"rounds\": %zu}\n", pv, pd, median(a), tu, td, b.size());
#endif
      std::fflush(stdout);
      prev[ti][0] = last[ti][0];
      last[ti][0] = tu;
      prev[ti][1] = last[ti][1];
      last[ti][1] = td;
    }
  }
}
