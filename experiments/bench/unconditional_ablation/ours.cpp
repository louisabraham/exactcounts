// C interface to core/exactcounts/unconditional.hpp for the ablation (called with ctypes by cells.py).
// An object holds the rejection set of one table and the evaluator of log P(theta).
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "exactcounts/unconditional.hpp"

namespace d = exactcounts::detail_unconditional;

struct Sum {
  d::RejectionSet R;
  d::Evaluator f;
  explicit Sum(d::RejectionSet r) : R(std::move(r)), f(R) {}
};

extern "C" {

// test: 0 Barnard pooled, 1 Barnard unpooled, 2 Boschloo (one-sided only).
// alt: 0 two-sided, 1 less, 2 greater.
Sum* sum_new(int test, int alt, int n1, int n2, int x1, int x2) {
  const char* names[3] = {"two-sided", "less", "greater"};
  double stat;
  if (test == 2) return new Sum(d::boschloo_set(n1, n2, x1, x2, alt == 1, &stat));
  return new Sum(d::barnard_set(n1, n2, x1, x2, names[alt], test == 0, &stat));
}
void sum_free(Sum* s) { delete s; }

// log P(theta): the class Evaluator of the package.
double sum_eval(Sum* s, double theta) { return s->f(theta); }
long long sum_count(Sum* s) { return s->f.evaluations(); }

// The maximum over theta with the optimizer of the package (n = 32 as in barnard()).
double sum_maximize(Sum* s) { return d::maximize_log_p(s->f, s->R.n1, s->R.n2, 32); }

// 1 if (x1, x2) is in the rejection set, for all x1, x2 (row-major, (n1 + 1) x (n2 + 1)).
void sum_set(Sum* s, unsigned char* out) {
  for (int i = 0; i <= s->R.n1; ++i)
    for (int j = 0; j <= s->R.n2; ++j) *out++ = s->R.contains(i, j);
}

// Reference maximum: G + 1 uniform points in theta and G + 1 uniform points in
// phi, theta = (1 - cos phi) / 2; then golden-section on every local maximum
// of the grid whose value is at least (1 - slack) times the best one.
double sum_reference(Sum* s, int G, double slack, double* argmax) {
  const double PI = 3.14159265358979323846;
  std::vector<double> x;
  for (int i = 0; i <= G; ++i) {
    x.push_back(double(i) / G);
    x.push_back(0.5 * (1 - std::cos(PI * i / G)));
  }
  std::sort(x.begin(), x.end());
  x.erase(std::unique(x.begin(), x.end()), x.end());
  x.front() = 0;
  x.back() = 1;
  const int m = int(x.size());
  std::vector<double> g(m);
  for (int i = 0; i < m; ++i) g[i] = s->f(x[i]);
  const int top = int(std::max_element(g.begin(), g.end()) - g.begin());
  double best = g[top], arg = x[top];
  const double threshold = best + std::log1p(-slack);
  for (int i = 0; i < m; ++i) {
    if (g[i] < threshold || (i > 0 && g[i] < g[i - 1]) || (i < m - 1 && g[i] < g[i + 1])) continue;
    auto r = d::golden_max(s->f, x[std::max(0, i - 1)], x[std::min(m - 1, i + 1)], 1e-12);
    if (r.second > best) { best = r.second; arg = r.first; }
  }
  *argmax = arg;
  return best;
}
}
