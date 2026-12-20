// Binning with direct sums against binning with one FFT per step (run.py builds and runs it).
//
//   bench mult <n> <target_p> <G> <method> [t=<t>] [tol=<tol>]          Benford, k = 9, X^2
//   bench cvm  <n> <k> <target_p> <G> <method> [t=<t>]                  CvM, uniform p
//   bench cvm2 <n1> <n2> <k> <target_p> <G> <method> [t=<t>]            CvM, 2 x k table
//
// method: direct (direct sums), fft (FFT from the second step), auto (mult: chain_bounds with
// the automatic choice, grids up to the relative width tol, 1e-3 by default; cvm: the
// automatic choice with G bins), solve (only find t).
//
// The counts: the expected counts plus t sqrt(expected count) times a fixed pattern (the
// largest cell with no shift takes the rest). Without t=, t is found by bisection so that the
// upper bound of the direct sums with 256 bins (mult) or 512 bins (cvm) is near target_p.
// Prints one JSON line.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "exactcounts/multinomial.hpp"
#include "exactcounts/ordered.hpp"

using namespace exactcounts;
namespace d = exactcounts::detail_ordered;
namespace m = exactcounts::multinomial;

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

// bisection on t in [0, tmax] for an increasing -log p(t)
template <class F>
static double solve(F logp, double target, double tmax) {
  double lo = 0, hi = tmax;
  for (int it = 0; it < 40; ++it) {
    const double mid = 0.5 * (lo + hi);
    if (logp(mid) > std::log(target)) lo = mid;
    else hi = mid;
    if (hi - lo < 2e-3 * hi) break;
  }
  return 0.5 * (lo + hi);
}

static std::vector<int> counts(const std::vector<double> &p, int n, const std::vector<double> &u,
                               double t) {
  const int k = static_cast<int>(p.size());
  std::vector<int> x(k);
  int s = 0;
  for (int i = 0; i < k; ++i) {
    x[i] = std::max(0, static_cast<int>(std::lround(n * p[i] + t * u[i] * std::sqrt(n * p[i]))));
    s += x[i];
  }
  int big = -1;  // the largest cell with no shift
  for (int i = 0; i < k; ++i)
    if (u[i] == 0 && (big < 0 || p[i] * (1 + 1e-12) > p[big])) big = i;
  x[big] += n - s;  // the sum stays n
  return x;
}

static double opt(int argc, char **argv, const char *name, double dflt) {
  const size_t l = std::strlen(name);
  for (int i = 1; i < argc; ++i)
    if (std::strncmp(argv[i], name, l) == 0 && argv[i][l] == '=') return std::atof(argv[i] + l + 1);
  return dflt;
}

int main(int argc, char **argv) {
  if (argc < 2) return 2;
  const std::string kind = argv[1];
  const double tgiven = opt(argc, argv, "t", -1.0);
  if (kind == "mult") {
    const int n = std::atoi(argv[2]);
    const double target = std::atof(argv[3]);
    const int G = std::atoi(argv[4]);
    const std::string meth = argv[5];
    const double tol = opt(argc, argv, "tol", 1e-3);
    std::vector<double> p(9);
    for (int i = 1; i <= 9; ++i) p[i - 1] = std::log10(1.0 + 1.0 / i);
    p = m::stabilize_probs(p);
    const std::vector<double> u{1.0, -1.0, 0.5, 0.0, -0.5, 0.0, 1.0, 0.0, -1.0};
    auto logp = [&](double t) {
      const std::vector<int> x = counts(p, n, u, t);
      m::GofChain ch(p, x, "chisq", 2.0 / 3.0, 1e-8);
      std::int64_t w = 0;
      m::Deadline none;
      return std::log(std::max(1e-300, ch.run(256, w, none).second));
    };
    const double t = tgiven >= 0 ? tgiven : solve(logp, target, 12.0);
    if (meth == "solve") {
      std::printf("{\"t\": %.6f}\n", t);
      return 0;
    }
    const std::vector<int> x = counts(p, n, u, t);
    double lo = 0, hi = 1, err = 0;
    int grid = G, fft = meth == "fft";
    std::int64_t work = 0;
    const double t0 = now();
    if (meth == "auto") {
      const m::ChainResult r = m::chain_bounds(p, x, "chisq", 2.0 / 3.0, 1e-8, 0.0, tol, 0, 12.0, -1);
      lo = r.lower; hi = r.upper; grid = r.grid; fft = r.fft; err = r.fft_err; work = r.work;
    } else {
      m::GofChain ch(p, x, "chisq", 2.0 / 3.0, 1e-8);
      m::Deadline none;
      try {
        const auto b = meth == "fft" ? ch.run_fft(G, work, none, 1, &err) : ch.run(G, work, none);
        lo = b.first;
        hi = b.second;
      } catch (const m::ChainStop &) {
        std::printf("{\"kind\": \"mult\", \"k\": 9, \"n\": %d, \"target\": %g, \"t\": %.6f, \"G\": %d, "
                    "\"method\": \"%s\", \"error\": \"memory limit\"}\n",
                    n, target, t, G, meth.c_str());
        return 0;
      }
    }
    const double dt = now() - t0;
    std::printf("{\"kind\": \"mult\", \"k\": 9, \"n\": %d, \"target\": %g, \"t\": %.6f, \"G\": %d, "
                "\"method\": \"%s\", \"tol\": %g, \"fft\": %d, \"lower\": %.17g, \"upper\": %.17g, "
                "\"fft_err\": %.6g, \"seconds\": %.6f, \"work\": %lld}\n",
                n, target, t, grid, meth.c_str(), tol, fft, lo, hi, err, dt, static_cast<long long>(work));
    return 0;
  }
  if (kind == "cvm" || kind == "cvm2") {
    const bool two = kind == "cvm2";
    int a = 2;
    const int n1 = std::atoi(argv[a++]);
    const int n2 = two ? std::atoi(argv[a++]) : 0;
    const int k = std::atoi(argv[a++]);
    const double target = std::atof(argv[a++]);
    const int G = std::atoi(argv[a++]);
    const std::string meth = argv[a++];
    std::vector<double> p(k, 1.0 / k);
    std::vector<double> u(k, 0.0);
    u[0] = 1.0;
    u[1] = 0.5;
    u[k - 2] = -0.5;  // a shift of the distribution function (the last cell takes the rest)
    const std::vector<double> q = d::normalized(p, k, "bench");
    const std::vector<double> wts = d::cls_weights(q, "cvm", "t");
    std::vector<int> y(k, n2 / k);  // 2 x k table: second row at its expected counts
    y[k - 1] += n2 - (n2 / k) * k;
    auto run = [&](const std::vector<int> &x, int g, int fft, std::int64_t &work) {
      if (two) {
        double wv = 0;
        return d::cvm2_bounds(x, y, g, "grid", wv, work, fft);
      }
      return d::cvm1_bounds(d::quad_stat(x, q, wts), q, wts, n1, g, "grid", work, fft);
    };
    auto logp = [&](double t) {
      std::int64_t w = 0;
      return std::log(std::max(1e-300, run(counts(p, n1, u, t), 512, 0, w).hi));
    };
    const double t = tgiven >= 0 ? tgiven : solve(logp, target, 15.0);
    if (meth == "solve") {
      std::printf("{\"t\": %.6f}\n", t);
      return 0;
    }
    const std::vector<int> x = counts(p, n1, u, t);
    std::int64_t work = 0;
    const int fft = meth == "fft" ? 1 : meth == "direct" ? 0 : -1;
    const double t0 = now();
    const d::SumBounds b = run(x, G, fft, work);
    const double dt = now() - t0;
    std::printf("{\"kind\": \"%s\", \"k\": %d, \"n\": %d, \"n2\": %d, \"target\": %g, \"t\": %.6f, "
                "\"G\": %d, \"method\": \"%s\", \"fft\": %d, \"lower\": %.17g, \"upper\": %.17g, "
                "\"fft_err\": %.6g, \"seconds\": %.6f, \"work\": %lld}\n",
                kind.c_str(), k, n1, n2, target, t, G, meth.c_str(), b.fft ? 1 : 0, b.lo, b.hi,
                b.fft_err, dt, static_cast<long long>(work));
    return 0;
  }
  return 2;
}
