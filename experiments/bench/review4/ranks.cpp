// Measurement 3: the Mann-Whitney test with many levels (ranks.hpp).
// usage: ranks dp K LEVELS F1       (states and work of the dynamic programming)
//        ranks model K LEVELS F1    (check of the cost model)
//   LEVELS: balanced (equal level totals) or skewed (totals proportional to
//   exp(-2.5 i / K)); F1 = n1 / N.
// dp: for each N, with the drop threshold of the core (1e-33) and with 0 (no
// drop), one pass over all the levels from each end. Counted build
// (-DCOUNTED): work (multiply-adds), stored states and states of probability
// > 0 after each level; from them, the work of the two passes joined at each
// level. Plain build: the times of one pass, and of two passes joined at the
// level that the core chooses.
// model: the estimates of the core (dp_cost, mitm_steps) and the measured
// time of the dynamic programming, steps and time of the listing.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <string>
#include <vector>

#include "exactcounts/ranks.hpp"

using namespace exactcounts;
namespace dr = exactcounts::detail_ranks;

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
template <class F>
static double timed(F f) {  // median of at least 3 calls (1 when a call takes > 2 s)
  std::vector<double> v;
  double spent = 0;
  while (v.size() < 3 || (v.size() < 25 && spent < 0.2)) {
    const double t0 = now();
    f();
    v.push_back(now() - t0);
    spent += v.back();
    if (v[0] > 2) break;
  }
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

struct Case {
  std::vector<int> c;
  std::vector<double> S;
  std::vector<std::int64_t> T;
  int N = 0, n1 = 0;
  Case(int N_, int k, const std::string& levels, double f1) : N(N_) {
    std::vector<double> cum(k + 1, 0);
    for (int i = 0; i < k; ++i) cum[i + 1] = cum[i] + (levels == "balanced" ? 1.0 : std::exp(-2.5 * i / k));
    int before = 0;
    for (int i = 0; i < k; ++i) {
      const int t = (int)std::lround(N * cum[i + 1] / cum[k]) - before;
      if (!t) continue;
      S.push_back(2.0 * before + t + 1);
      T.push_back((std::int64_t)std::llround(S.back()) - (N + 1));
      c.push_back(t);
      before += t;
    }
    n1 = (int)std::lround(f1 * N);
  }
  double w() const {  // a value of 2 W with p near 1e-3 (two-sided)
    double v = 0;
    for (size_t i = 0; i < c.size(); ++i) v += c[i] * (S[i] - (N + 1)) * (S[i] - (N + 1));
    const double sd = std::sqrt(v / N * n1 * double(N - n1) / (N - 1));
    return std::round(double(n1) * (N + 1) + 3.29 * sd);
  }
  // best split of the core (dp_tails) and its estimated work
  int split(double& best) const {
    const int k = (int)c.size();
    int a = 1;
    best = 1e300;
    for (int t = 1; t < k; ++t) {
      const double v = dr::dp_cost(c, T, n1, N, 0, t, 1) + dr::dp_cost(c, T, n1, N, t, k, -1);
      if (v < best) { best = v; a = t; }
    }
    return a;
  }
};

// One pass over all the levels, then the tail (the rows at j = n1).
static double one_pass(const Case& z, double tau, double w, std::int64_t& work, double& drop) {
  const dr::LogFact lc(z.N);
  drop = 0;
  const dr::Rows F = dr::dp_pass(lc, z.c, z.T, z.n1, z.N, tau, drop, work);
  const std::int64_t wt = (std::int64_t)std::llround(w) - (std::int64_t)(z.N + 1) * z.n1;
  double p = 0;
  for (size_t r = 0; r < F.v.size(); ++r)
    for (size_t u = 0; u < F.v[r].size(); ++u)
      if (F.lo[r] + (std::int64_t)u >= wt) p += F.v[r][u];
  return p;
}

int main(int argc, char** argv) {
  if (argc < 5) return 2;
  const std::string mode = argv[1], levels = argv[3];
  const int k = std::atoi(argv[2]);
  const double f1 = std::atof(argv[4]);
  if (mode == "dp") {
    double last[2] = {0, 0}, prev[2] = {0, 0};
    for (int N : {50, 75, 100, 150, 200, 300, 400, 600, 800, 1000, 1500, 2000, 3000, 4000})
      for (int nodrop = 0; nodrop < 2; ++nodrop) {
        // no drop: N <= 1000, where every state has a probability > 1e-302 (no underflow)
        if (nodrop && N > 1000) continue;
        if (last[nodrop] > 0 && prev[nodrop] > 0 && last[nodrop] * last[nodrop] / prev[nodrop] > 25) continue;
        const Case z(N, k, levels, f1);
        const double w = z.w(), tau = nodrop ? 0.0 : 1e-33;
        double est;
        const int a = z.split(est);
        const double t0 = now();
        std::int64_t work = 0;
        double drop = 0;
        std::printf("{\"k\": %d, \"levels\": \"%s\", \"f1\": %g, \"N\": %d, \"drop\": %s, \"split\": %d, \"est\": %.6g",
                    k, levels.c_str(), f1, N, nodrop ? "false" : "true", a, est);
#ifdef COUNTED
        auto put = [](const char* name, const std::vector<long long>& v) {
          std::printf(", \"%s\": [", name);
          for (size_t i = 0; i < v.size(); ++i) std::printf("%s%lld", i ? ", " : "", v[i]);
          std::printf("]");
        };
        rank_count = RankCount();
        const double pf = one_pass(z, tau, w, work, drop);
        put("work_fwd", rank_count.work); put("stored_fwd", rank_count.stored); put("reach_fwd", rank_count.nonzero);
        Case b = z;
        std::reverse(b.c.begin(), b.c.end());
        std::reverse(b.T.begin(), b.T.end());
        rank_count = RankCount();
        work = 0;
        one_pass(b, tau, w, work, drop);
        put("work_bwd", rank_count.work); put("stored_bwd", rank_count.stored); put("reach_bwd", rank_count.nonzero);
        std::printf(", \"p\": %.17g, \"dropped\": %.3g}\n", pf, drop);
#else
        double p1 = 0, p2 = 0;
        const double t_one = timed([&] { work = 0; p1 = one_pass(z, tau, w, work, drop); });
        double t_two = 0;
        if (!nodrop) t_two = timed([&] { p2 = dr::dp_tails(z.c, z.S, z.n1, w).upper; });
        std::printf(", \"t_one\": %.6g, \"t_two\": %.6g, \"p_one\": %.17g, \"p_two\": %.17g}\n", t_one, t_two, p1, p2);
#endif
        std::fflush(stdout);
        prev[nodrop] = last[nodrop];
        last[nodrop] = now() - t0;
      }
    return 0;
  }
  for (int N : {50, 100, 200, 400, 800, 1600, 3200}) {
    const Case z(N, k, levels, f1);
    double est;
    z.split(est);
    const double w = z.w();
    const double t_dp = timed([&] { dr::dp_tails(z.c, z.S, z.n1, w); });
    std::vector<int> o(z.c.size()), cs;
    std::iota(o.begin(), o.end(), 0);
    std::stable_sort(o.begin(), o.end(), [&](int p, int q) { return z.c[p] > z.c[q]; });
    std::vector<double> Ss;
    for (int j : o) { cs.push_back(z.c[j]); Ss.push_back(z.S[j]); }
    const double est_steps = dr::mitm_steps(cs, z.n1), tdp = dr::kNsPerDp * est;
    const bool tried = 0.5 * dr::kNsPerStep * est_steps <= 4 * tdp;
    const std::int64_t budget = (std::int64_t)(1e5 + tdp / dr::kNsPerStepMax), cap = 100000000;
    double pv = 0;
    std::int64_t pts = 0, steps = 0;
    const double t0 = now();
    const bool done = dr::mitm_pvalue(cs, Ss, z.n1, w, double(z.n1) * (N + 1), 0, cap, pv, pts, &steps);
    double t_list = now() - t0;
    if (done && t_list < 1)
      t_list = timed([&] { pts = 0; dr::mitm_pvalue(cs, Ss, z.n1, w, double(z.n1) * (N + 1), 0, cap, pv, pts); });
    std::printf("{\"k\": %d, \"N\": %d, \"dp_cost\": %.6g, \"t_dp\": %.6g, \"est_steps\": %.6g, \"tried\": %s, "
                "\"budget\": %lld, \"steps\": %lld, \"complete\": %s, \"t_list\": %.6g}\n",
                k, N, est, t_dp, est_steps, tried ? "true" : "false", (long long)budget, (long long)steps,
                done ? "true" : "false", t_list);
    std::fflush(stdout);
  }
}
