// Exact p-value of Pearson's X^2 test for k = 3 and large n, in exact integers (GMP).
//
// Null probabilities a_i / d (d = a_0 + a_1 + a_2). With W(y) = n! / prod y_i!
// prod a_i^{y_i}, Pr(X = y) = W(y) / d^n. The less extreme outcomes
// (X^2(y) < X^2(x)) are, for each y_0, an interval of y_1, because X^2 is a
// convex function of y_1 when y_0 is fixed. The program sums W over these
// intervals (exact integers; every outcome of the intervals is visited), and
//   p = (d^n - sum) / d^n,
// with no rounding. X^2 is compared exactly: X^2(y) < X^2(x) if and only if
// sum y_i^2 L / a_i < sum x_i^2 L / a_i (L = lcm of the a_i).
//
// Input (stdin): a_0 a_1 a_2 x_0 x_1 x_2 MARGIN
// Output: lines "name value" (p, the number of less extreme outcomes, the
// near ties: less extreme outcomes with X^2(x) - X^2(y) <= MARGIN, and gap,
// the smallest X^2(x) - X^2(y) > 0).
#include <gmp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

typedef unsigned long ul;
typedef __int128 i128;

int main() {
  ul a[3];
  long x[3];
  double margin;
  if (scanf("%lu %lu %lu %ld %ld %ld %lf", &a[0], &a[1], &a[2], &x[0], &x[1], &x[2], &margin) != 7) return 1;
  long n = x[0] + x[1] + x[2];
  ul d = a[0] + a[1] + a[2];
  mpz_t L;
  mpz_init(L);
  mpz_set_ui(L, 1);
  for (int i = 0; i < 3; i++) mpz_lcm_ui(L, L, a[i]);
  if (!mpz_fits_slong_p(L)) return 2;
  long l = mpz_get_si(L);
  i128 c[3];
  for (int i = 0; i < 3; i++) c[i] = l / (long)a[i];
  auto S = [&](long y0, long y1, long y2) { return c[0] * y0 * y0 + c[1] * y1 * y1 + c[2] * y2 * y2; };
  i128 sx = S(x[0], x[1], x[2]);
  double scale = (double)d / ((double)n * (double)l);  // X^2 = scale * S - n
  double x2x = scale * (double)sx - (double)n;
  mpz_t sum, w, t;
  mpz_inits(sum, w, t, NULL);
  unsigned long long count = 0, nearc = 0;
  double gap = INFINITY;
  for (long y0 = 0; y0 <= n; y0++) {
    long m = n - y0;
    i128 room = sx - c[0] * (i128)y0 * y0;  // less extreme: c1 y1^2 + c2 (m - y1)^2 < room
    // minimum of the convex function at y1 = c2 m / (c1 + c2)
    double ys = (double)c[2] * m / (double)(c[1] + c[2]);
    long b0 = std::min(m, std::max(0L, (long)std::floor(ys))), b1 = std::min(m, b0 + 1);
    long best = S(y0, b0, m - b0) <= S(y0, b1, m - b1) ? b0 : b1;
    if (!(S(y0, best, m - best) < sx)) continue;
    // the interval [lo, hi] around best: roots of the quadratic, then exact steps
    double A = (double)(c[1] + c[2]), B = -2.0 * (double)c[2] * m, C = (double)c[2] * m * m - (double)room;
    double disc = std::sqrt(std::max(0.0, B * B - 4 * A * C));
    long lo = std::max(0L, (long)std::ceil((-B - disc) / (2 * A))), hi = std::min(m, (long)std::floor((-B + disc) / (2 * A)));
    auto in = [&](long v) { return v >= 0 && v <= m && S(y0, v, m - v) < sx; };
    if (lo > best) lo = best;
    if (hi < best) hi = best;
    while (in(lo - 1)) lo--;
    while (!in(lo)) lo++;
    while (in(hi + 1)) hi++;
    while (!in(hi)) hi--;
    // W(y0, lo, m - lo) from factorials, then ratio steps along y1
    mpz_bin_uiui(w, (ul)n, (ul)y0);
    mpz_bin_uiui(t, (ul)m, (ul)lo);
    mpz_mul(w, w, t);
    mpz_ui_pow_ui(t, a[0], (ul)y0);
    mpz_mul(w, w, t);
    mpz_ui_pow_ui(t, a[1], (ul)lo);
    mpz_mul(w, w, t);
    mpz_ui_pow_ui(t, a[2], (ul)(m - lo));
    mpz_mul(w, w, t);
    for (long y1 = lo;; y1++) {
      long y2 = m - y1;
      mpz_add(sum, sum, w);
      count++;
      double g = scale * (double)(sx - S(y0, y1, y2));
      if (g < gap) gap = g;
      if (g <= margin) nearc++;
      if (y1 == hi) break;
      mpz_mul_ui(w, w, (ul)y2 * a[1]);
      mpz_divexact_ui(w, w, (ul)(y1 + 1) * a[2]);
    }
  }
  mpz_t den;
  mpz_init(den);
  mpz_ui_pow_ui(den, d, (ul)n);
  mpz_sub(t, den, sum);  // the tail, exactly
  mpf_t fa, fb;
  mpf_init2(fa, 1024);
  mpf_init2(fb, 1024);
  mpf_set_z(fa, t);
  mpf_set_z(fb, den);
  mpf_div(fa, fa, fb);
  gmp_printf("p %.40Fe\n", fa);
  printf("key_x %.17g\nless_extreme %llu\nnear %llu\ngap %.6g\n", x2x, count, nearc, gap);
  return 0;
}
