// Timing of the two methods of the tail sums (TailMethod::Direct and
// TailMethod::Update, core/exactcounts/tail_update.hpp), one thread.
// usage: bench_tails <family> [max_n] [max_seconds_old]
//   family: mn3, mn4 (multinomial, X^2, method "rows"), t22, t23 (2 x 2 and
//   2 x 3 tables, X^2, table_2xk).
//   max_n: largest n (default 1e7). max_seconds_old: when one call of a
//   method takes more than this, the larger n of the same shape and target
//   are not timed for this method (t = 0 in the output; default 20).
// build: c++ -O2 -std=c++17 -I ../../../core bench_tails.cpp -o bench_tails
// Output: one JSON line per case: family, shape, n, target p, p of each
// method, median seconds per call of each method, reps.
// The observed counts: x = expected counts moved by d units from the
// largest category (column) to the smallest; d is found by bisection so
// that p is the nearest to the target (the target can be out of reach for
// small n).
// Timing: a first call (warm-up, also the first sample); then calls in
// batches of at least 2 ms, the two methods in turn, until each method has
// 0.5 s or 15 samples (at least 3); the median of the batch means.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>

#include "exactcounts/exactcounts.hpp"

using namespace exactcounts;
using clk = std::chrono::steady_clock;

struct Case {
  std::string family, shape;
  std::vector<double> w;  // probabilities or column shares
  double f1 = 0.5;        // tables: n1 = f1 N
};

static double seconds_since(clk::time_point t0) {
  return std::chrono::duration<double>(clk::now() - t0).count();
}

int main(int argc, char **argv) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: bench_tails mn3|mn4|t22|t23 [max_n] [max_seconds_old]\n");
    return 2;
  }
  const std::string fam = argv[1];
  const double max_n = argc > 2 ? std::atof(argv[2]) : 1e7;
  const double max_old = argc > 3 ? std::atof(argv[3]) : 20.0;
  std::vector<Case> cases;
  if (fam == "mn3") {
    cases = {{fam, "uniform", {1 / 3.0, 1 / 3.0, 1 / 3.0}},
             {fam, "0.5,0.3,0.2", {0.5, 0.3, 0.2}},
             {fam, "0.8,0.15,0.05", {0.8, 0.15, 0.05}}};
  } else if (fam == "mn4") {
    cases = {{fam, "uniform", {0.25, 0.25, 0.25, 0.25}},
             {fam, "0.4,0.3,0.2,0.1", {0.4, 0.3, 0.2, 0.1}},
             {fam, "0.7,0.2,0.07,0.03", {0.7, 0.2, 0.07, 0.03}}};
  } else if (fam == "t22") {
    cases = {{fam, "c=1:1 n1=N/2", {0.5, 0.5}},
             {fam, "c=4:1 n1=N/2", {0.8, 0.2}},
             {fam, "c=19:1 n1=N/2", {0.95, 0.05}},
             {fam, "c=1:1 n1=N/5", {0.5, 0.5}, 0.2}};
  } else if (fam == "t23") {
    cases = {{fam, "c=1:1:1 n1=N/2", {1 / 3.0, 1 / 3.0, 1 / 3.0}},
             {fam, "c=5:3:2 n1=N/2", {0.5, 0.3, 0.2}},
             {fam, "c=18:1:1 n1=N/2", {0.9, 0.05, 0.05}},
             {fam, "c=5:3:2 n1=N/5", {0.5, 0.3, 0.2}, 0.2}};
  } else {
    std::fprintf(stderr, "unknown family\n");
    return 2;
  }
  const bool mn = fam[0] == 'm';
  const std::vector<double> targets = {0.5, 1e-2, 1e-4, 1e-8, 1e-20};
  std::vector<int> ns;
  for (int e = 4; e <= 14; ++e) {  // 1e2, 3e2, 1e3, ... (half decades)
    const int n = static_cast<int>(std::round(std::pow(10.0, e / 2.0)));
    if (n <= max_n) ns.push_back(n);
  }
  for (const Case &cs : cases) {
    const int k = static_cast<int>(cs.w.size());
    bool skips[5][3] = {};  // per target and method: too slow before
    for (int n : ns) {
      // base counts and the call for a shift d
      std::vector<int> base(k), cols(k);
      int n1 = 0;
      if (mn) {
        int tot = 0;
        for (int i = 0; i < k; ++i) tot += base[i] = static_cast<int>(std::round(n * cs.w[i]));
        base[0] += n - tot;
      } else {
        int tot = 0;
        for (int i = 0; i < k; ++i) tot += cols[i] = std::max(1, static_cast<int>(std::round(n * cs.w[i])));
        cols[0] += n - tot;
        n1 = static_cast<int>(std::round(cs.f1 * n));
        int s = 0;
        for (int i = 0; i < k; ++i) s += base[i] = static_cast<int>(std::round(double(n1) * cols[i] / n));
        base[0] += n1 - s;
      }
      const int dmax = mn ? base[0] : std::min(base[0], cols[k - 1] - base[k - 1]);
      auto counts = [&](int d) {
        std::vector<int> x = base;
        x[0] -= d;
        x[k - 1] += d;
        return x;
      };
      auto call = [&](int d, TailMethod m) {
        tail_method_option = m;
        const std::vector<int> x = counts(d);
        double p;
        if (mn) {
          p = multinomial::pvalue(cs.w, x, "chisq", 2.0 / 3.0, "rows").pvalue;
        } else {
          std::vector<int> y(k);
          for (int i = 0; i < k; ++i) y[i] = cols[i] - x[i];
          p = table_2xk(x, y, "chisq").pvalue;
        }
        tail_method_option = TailMethod::Auto;
        return p;
      };
      for (size_t ti = 0; ti < targets.size(); ++ti) {
        const double target = targets[ti];
        bool *skip = skips[ti];
        // doubling, then bisection on d: p decreases with d (a large d
        // makes a large set {T < t}: slow calls, so d grows from 1)
        int lo = 0, hi = std::min(1, dmax);
        const double lt = std::log(target);
        auto lp = [&](int d) { return std::log(std::max(call(d, TailMethod::Update), 1e-320)); };
        while (hi < dmax && lp(hi) >= lt) {
          lo = hi;
          hi = std::min(2 * hi, dmax);
        }
        if (lp(hi) >= lt) {
          lo = hi;
        } else {
          while (hi - lo > 1) {
            const int mid = lo + (hi - lo) / 2;
            (lp(mid) >= lt ? lo : hi) = mid;
          }
          if (std::abs(lp(hi) - lt) < std::abs(lp(lo) - lt)) lo = hi;
        }
        const int d = lo;
        double pv[3] = {0, 0, 0}, med[3] = {0, 0, 0};
        int reps[3] = {0, 0, 0};
        std::vector<double> samples[3];
        int batch[3] = {1, 1, 1};
        double spent[3] = {0, 0, 0};
        const TailMethod meth[3] = {TailMethod::Auto, TailMethod::Direct, TailMethod::Update};
        for (int m = 1; m <= 2; ++m) {
          if (skip[m]) continue;
          const auto t0 = clk::now();
          pv[m] = call(d, meth[m]);
          const double t1 = seconds_since(t0);
          samples[m].push_back(t1);
          spent[m] += t1;
          reps[m] = 1;
          batch[m] = std::max(1, static_cast<int>(2e-3 / std::max(t1, 1e-9)));
        }
        for (int round = 0; round < 15; ++round) {
          bool any = false;
          for (int m = 1; m <= 2; ++m) {
            if (skip[m] || samples[m].empty()) continue;
            const bool enough = (spent[m] >= 0.5 && samples[m].size() >= 3) ||
                                samples[m].size() >= 15 || samples[m][0] > 5.0;
            if (enough) continue;
            any = true;
            const auto t0 = clk::now();
            for (int b = 0; b < batch[m]; ++b) call(d, meth[m]);
            const double t = seconds_since(t0);
            samples[m].push_back(t / batch[m]);
            spent[m] += t;
            reps[m] += batch[m];
          }
          if (!any) break;
        }
        for (int m = 1; m <= 2; ++m) {
          if (samples[m].empty()) continue;
          // the warm-up call is a sample only when it is the only one
          std::vector<double> s(samples[m].begin() + (samples[m].size() > 1 ? 1 : 0), samples[m].end());
          std::sort(s.begin(), s.end());
          med[m] = s[s.size() / 2];
          if (med[m] > max_old) skip[m] = true;
        }
        std::printf(
            "{\"family\": \"%s\", \"shape\": \"%s\", \"n\": %d, \"target\": %g, \"d\": %d, "
            "\"p_direct\": %.17g, \"p_update\": %.17g, \"t_direct\": %.6g, \"t_update\": %.6g, "
            "\"reps_direct\": %d, \"reps_update\": %d}\n",
            fam.c_str(), cs.shape.c_str(), n, target, d, pv[1], pv[2], med[1], med[2], reps[1],
            reps[2]);
        std::fflush(stdout);
      }
    }
  }
  return 0;
}
