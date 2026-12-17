// Exact p-values by full enumeration, in exact integer arithmetic (GMP).
//
// Multinomial test: null probabilities pi_i = a_i / d (a_i positive integers,
// d = sum a_i). For an outcome y with sum n,
//   Pr(X = y) = W(y) / d^n,   W(y) = n! / prod y_i! * prod a_i^{y_i}  (an integer).
// Table (r x c, fixed margins, test of independence):
//   Pr(Y = y) = W(y) / D,  W(y) = prod_j C_j! / prod_ij y_ij!  (an integer),
//   D = N! / prod_i R_i!.
// The p-value is (sum of W(y) over the tail) / (d^n or D), with no rounding.
//
// Tail: T(y) >= T(x), decided exactly.
//   chisq: X^2 = sum (y_i - n pi_i)^2 / (n pi_i). Exact form: compare
//          sum y_i^2 L / a_i (an integer; L = lcm of the a_i).
//   llr:   G = 2 sum y_i log(y_i / (n pi_i)). Exact form: compare
//          prod y_i^{y_i} prod a_i^{x_i} with prod x_i^{x_i} prod a_i^{y_i}.
//   prob:  T = -log Pr(y). Exact form: W(y) <= W(x).
// For chisq and llr, a value in double precision decides when the two values
// are far apart (more than 1e-10 of their size); else the exact form decides.
//
// The program also counts the "near ties": outcomes y with T(y) < T(x) and
// T(x) - T(y) <= margin (margin on the scale of T; for prob, on log Pr). If
// there is none, every tool whose tie tolerance is below the margin has the
// same tail as the exact one. "gap" is the smallest T(x) - T(y) > 0.
// "p_margin" is the p-value with the near ties counted as extreme (the tie
// rule T(y) >= T(x) - margin).
//
// Two checks: the sum of W over all outcomes must be d^n (or D), and at the
// end of each inner loop the W that the ratio updates give must be equal to
// W computed again from factorials.
//
// Input (stdin):
//   mult K N STAT MARGIN a_1 .. a_K x_1 .. x_K      (STAT: chisq, llr, prob)
//   table R C MARGIN x_11 .. x_RC                   (stat prob)
// Output (stdout): lines "name value".
#include <gmp.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

using std::vector;
typedef unsigned long ul;

static mpz_t TAIL, TOTAL, WX, TMP, TMP2, SX, LCM, NEARSUM;
static unsigned long long COUNT = 0, NTAIL = 0, TIES = 0, NEAR = 0, BAD = 0;
static double GAP = INFINITY, MARGIN = 0;
static double LOGWX = 0, KEYX = 0;
static int STAT = 0;  // 0 chisq, 1 llr, 2 prob

static void fail(const char* m) {
  fprintf(stderr, "error: %s\n", m);
  exit(1);
}

// ------------------------------------------------------------------ multinomial
static int K;
static long N;
static vector<ul> A;
static vector<long> X;
static vector<double> PI, LOGA;
static vector<mpz_t*> LDIV;  // L / a_i

static double chisq_key(const long* y) {
  double s = 0;
  for (int i = 0; i < K; i++) {
    double e = (double)N * PI[i], d = (double)y[i] - e;
    s += d * d / e;
  }
  return s;
}

static double llr_key(const long* y, double* size) {
  double s = 0, a = 0;
  for (int i = 0; i < K; i++) {
    if (y[i] == 0) continue;
    double t = (double)y[i] * std::log((double)y[i] / ((double)N * PI[i]));
    s += t;
    a += (double)y[i] * (std::log((double)y[i]) + std::fabs(std::log((double)N * PI[i])));
  }
  *size = 2 * a;
  return 2 * s;
}

static void chisq_exact(mpz_t out, const long* y) {
  mpz_set_ui(out, 0);
  for (int i = 0; i < K; i++) {
    mpz_mul_ui(TMP2, *LDIV[i], (ul)y[i]);
    mpz_mul_ui(TMP2, TMP2, (ul)y[i]);
    mpz_add(out, out, TMP2);
  }
}

// sign of G(y) - G(x)
static int llr_cmp(const long* y) {
  mpz_t a, b, t;
  mpz_inits(a, b, t, NULL);
  mpz_set_ui(a, 1);
  mpz_set_ui(b, 1);
  for (int i = 0; i < K; i++) {
    mpz_ui_pow_ui(t, (ul)y[i], (ul)y[i]);
    mpz_mul(a, a, t);
    mpz_ui_pow_ui(t, A[i], (ul)X[i]);
    mpz_mul(a, a, t);
    mpz_ui_pow_ui(t, (ul)X[i], (ul)X[i]);
    mpz_mul(b, b, t);
    mpz_ui_pow_ui(t, A[i], (ul)y[i]);
    mpz_mul(b, b, t);
  }
  int c = mpz_cmp(a, b);
  mpz_clears(a, b, t, NULL);
  return c;
}

static void mult_w(mpz_t w, const long* y, double* logw) {
  mpz_set_ui(w, 1);
  long m = N;
  double lw = std::lgamma((double)N + 1);
  for (int i = 0; i < K; i++) {
    mpz_bin_uiui(TMP, (ul)m, (ul)y[i]);
    mpz_mul(w, w, TMP);
    mpz_ui_pow_ui(TMP, A[i], (ul)y[i]);
    mpz_mul(w, w, TMP);
    m -= y[i];
    lw += -std::lgamma((double)y[i] + 1) + (double)y[i] * LOGA[i];
  }
  if (m != 0) fail("counts do not sum to n");
  *logw = lw;
}

static void visit_prob(const mpz_t w, double logw) {
  int c = mpz_cmp(w, WX);
  if (c == 0) TIES++;
  if (c > 0) {
    double g = logw - LOGWX;
    if (g < 0) g = 0;
    if (g < GAP) GAP = g;
    if (g <= MARGIN) {
      NEAR++;
      mpz_add(NEARSUM, NEARSUM, w);
    }
  }
  if (c <= 0) {
    NTAIL++;
    mpz_add(TAIL, TAIL, w);
  }
}

static void visit_mult(const long* y, const mpz_t w, double logw) {
  COUNT++;
  mpz_add(TOTAL, TOTAL, w);
  if (STAT == 2) {
    visit_prob(w, logw);
    return;
  }
  double key, size;
  if (STAT == 0) {
    key = chisq_key(y);
    size = key + KEYX + 1;
  } else {
    key = llr_key(y, &size);
    size += 1;
  }
  double dk = key - KEYX, thr = 1e-10 * size;
  bool tail;
  if (dk > thr) {
    tail = true;
  } else if (dk < -thr) {
    tail = false;
  } else {
    int c;
    if (STAT == 0) {
      chisq_exact(TMP, y);
      c = mpz_cmp(TMP, SX);
    } else {
      c = llr_cmp(y);
    }
    tail = c >= 0;
    if (c == 0) TIES++;
  }
  if (!tail) {
    double g = -dk;
    if (g < 0) g = 0;
    if (g < GAP) GAP = g;
    if (g <= MARGIN) {
      NEAR++;
      mpz_add(NEARSUM, NEARSUM, w);
    }
  } else {
    NTAIL++;
    mpz_add(TAIL, TAIL, w);
  }
}

static bool fits(ul a, ul b) { return (unsigned __int128)a * b < ((unsigned __int128)1 << 64); }

static void mult_rec(vector<long>& y, int level, long rem) {
  if (level < K - 2) {
    for (long v = 0; v <= rem; v++) {
      y[level] = v;
      mult_rec(y, level + 1, rem - v);
    }
    return;
  }
  // inner loop: y[K-2] = v, y[K-1] = rem - v
  int i = K - 2, l = K - 1;
  mpz_t w;
  mpz_init(w);
  y[i] = 0;
  y[l] = rem;
  double logw;
  mult_w(w, y.data(), &logw);
  for (long v = 0;; v++) {
    y[i] = v;
    y[l] = rem - v;
    visit_mult(y.data(), w, logw);
    if (v == rem) break;
    // y[i] + 1, y[l] - 1: W *= y[l] a_i / ((v + 1) a_l)
    ul yl = (ul)y[l];
    if (fits(yl, A[i]) && fits((ul)(v + 1), A[l])) {
      mpz_mul_ui(w, w, yl * A[i]);
      mpz_divexact_ui(w, w, (ul)(v + 1) * A[l]);
    } else {
      mpz_divexact_ui(w, w, A[l]);  // a_l divides W since y[l] >= 1
      mpz_mul_ui(w, w, A[i]);
      mpz_mul_ui(w, w, yl);
      mpz_divexact_ui(w, w, (ul)(v + 1));
    }
    logw += std::log((double)yl) + LOGA[i] - std::log((double)(v + 1)) - LOGA[l];
  }
  double lw2;
  mult_w(TMP2, y.data(), &lw2);
  if (mpz_cmp(TMP2, w) != 0) BAD++;
  mpz_clear(w);
}

static void run_mult() {
  char st[32];
  if (scanf("%d %ld %31s %lf", &K, &N, st, &MARGIN) != 4) fail("input");
  if (!strcmp(st, "chisq")) STAT = 0;
  else if (!strcmp(st, "llr")) STAT = 1;
  else if (!strcmp(st, "prob")) STAT = 2;
  else fail("stat");
  if (K < 2) fail("K");
  A.resize(K);
  X.resize(K);
  for (int i = 0; i < K; i++)
    if (scanf("%lu", &A[i]) != 1 || A[i] == 0) fail("a");
  long s = 0;
  for (int i = 0; i < K; i++) {
    if (scanf("%ld", &X[i]) != 1 || X[i] < 0) fail("x");
    s += X[i];
  }
  if (s != N) fail("sum of x is not n");
  unsigned __int128 d = 0;
  for (ul a : A) d += a;
  if (d >= ((unsigned __int128)1 << 62)) fail("d too large");
  PI.resize(K);
  LOGA.resize(K);
  for (int i = 0; i < K; i++) {
    PI[i] = (double)A[i] / (double)(ul)d;
    LOGA[i] = std::log((double)A[i]);
  }
  mpz_set_ui(LCM, 1);
  for (int i = 0; i < K; i++) mpz_lcm_ui(LCM, LCM, A[i]);
  for (int i = 0; i < K; i++) {
    mpz_t* t = new mpz_t[1];
    mpz_init(*t);
    mpz_divexact_ui(*t, LCM, A[i]);
    LDIV.push_back(t);
  }
  mult_w(WX, X.data(), &LOGWX);
  chisq_exact(SX, X.data());
  double size;
  KEYX = STAT == 0 ? chisq_key(X.data()) : STAT == 1 ? llr_key(X.data(), &size) : -LOGWX;
  vector<long> y(K, 0);
  mult_rec(y, 0, N);
  mpz_t den;
  mpz_init(den);
  mpz_ui_pow_ui(den, (ul)d, (ul)N);
  printf("total_ok %d\n", mpz_cmp(TOTAL, den) == 0 ? 1 : 0);
  mpf_t a, b;
  mpf_init2(a, 1024);
  mpf_init2(b, 1024);
  mpf_set_z(a, TAIL);
  mpf_set_z(b, den);
  mpf_div(a, a, b);
  gmp_printf("p %.40Fe\n", a);
  mpz_add(TAIL, TAIL, NEARSUM);
  mpf_set_z(a, TAIL);
  mpf_div(a, a, b);
  gmp_printf("p_margin %.40Fe\n", a);
  printf("key_x %.17g\n", KEYX);
  mpz_clear(den);
}

// ------------------------------------------------------------------ tables
static int R, C;
static vector<long> RS, CS;  // row and column totals
static vector<vector<long>> Y;

static void table_w(mpz_t w, double* logw) {
  mpz_set_ui(w, 1);
  double lw = 0;
  for (int j = 0; j < C; j++) {
    long s = 0;
    for (int i = 0; i < R; i++) {
      s += Y[i][j];
      mpz_bin_uiui(TMP, (ul)s, (ul)Y[i][j]);
      mpz_mul(w, w, TMP);
      lw -= std::lgamma((double)Y[i][j] + 1);
    }
    if (s != CS[j]) fail("column total");
    lw += std::lgamma((double)CS[j] + 1);
  }
  *logw = lw;
}

static void table_rec(int f) {
  int nf = (R - 1) * (C - 1);
  int i = f / (C - 1), j = f % (C - 1);
  // column capacities after rows < i, and what is left of row i
  vector<long> kap(C);
  for (int jj = 0; jj < C; jj++) {
    long s = CS[jj];
    for (int ii = 0; ii < i; ii++) s -= Y[ii][jj];
    kap[jj] = s;
  }
  long rho = RS[i];
  for (int jj = 0; jj < j; jj++) rho -= Y[i][jj];
  long after = 0;
  for (int jj = j + 1; jj < C; jj++) after += kap[jj];
  long lo = std::max(0L, rho - after), hi = std::min(rho, kap[j]);
  if (f < nf - 1) {
    for (long v = lo; v <= hi; v++) {
      Y[i][j] = v;
      if (j == C - 2) Y[i][C - 1] = rho - v;  // row i is complete
      table_rec(f + 1);
    }
    return;
  }
  // inner cell (R-2, C-2); then the last column of row R-2 and the last row
  auto fill = [&](long v) {
    Y[i][j] = v;
    Y[i][C - 1] = rho - v;
    for (int jj = 0; jj < C; jj++) Y[R - 1][jj] = kap[jj] - Y[R - 2][jj];
  };
  fill(lo);
  mpz_t w;
  mpz_init(w);
  double logw;
  table_w(w, &logw);
  for (long v = lo;; v++) {
    fill(v);
    COUNT++;
    mpz_add(TOTAL, TOTAL, w);
    visit_prob(w, logw);
    if (v == hi) break;
    ul a = (ul)Y[R - 2][C - 1], b = (ul)Y[R - 1][C - 2];
    ul c = (ul)(v + 1), e = (ul)(Y[R - 1][C - 1] + 1);
    mpz_mul_ui(w, w, a * b);
    mpz_divexact_ui(w, w, c * e);
    logw += std::log((double)a) + std::log((double)b) - std::log((double)c) - std::log((double)e);
  }
  double lw2;
  table_w(TMP2, &lw2);
  if (mpz_cmp(TMP2, w) != 0) BAD++;
  mpz_clear(w);
}

static void run_table() {
  if (scanf("%d %d %lf", &R, &C, &MARGIN) != 3 || R < 2 || C < 2) fail("input");
  STAT = 2;
  Y.assign(R, vector<long>(C));
  vector<vector<long>> x(R, vector<long>(C));
  RS.assign(R, 0);
  CS.assign(C, 0);
  for (int i = 0; i < R; i++)
    for (int j = 0; j < C; j++) {
      if (scanf("%ld", &x[i][j]) != 1 || x[i][j] < 0) fail("x");
      RS[i] += x[i][j];
      CS[j] += x[i][j];
    }
  Y = x;
  table_w(WX, &LOGWX);
  KEYX = -LOGWX;
  table_rec(0);
  long n = 0;
  for (long r : RS) n += r;
  mpz_t den;
  mpz_init(den);
  mpz_fac_ui(den, (ul)n);
  for (long r : RS) {
    mpz_fac_ui(TMP, (ul)r);
    mpz_divexact(den, den, TMP);
  }
  printf("total_ok %d\n", mpz_cmp(TOTAL, den) == 0 ? 1 : 0);
  mpf_t a, b;
  mpf_init2(a, 1024);
  mpf_init2(b, 1024);
  mpf_set_z(a, TAIL);
  mpf_set_z(b, den);
  mpf_div(a, a, b);
  gmp_printf("p %.40Fe\n", a);
  mpz_add(TAIL, TAIL, NEARSUM);
  mpf_set_z(a, TAIL);
  mpf_div(a, a, b);
  gmp_printf("p_margin %.40Fe\n", a);
  printf("key_x %.17g\n", KEYX);
  mpz_clear(den);
}

int main() {
  mpz_inits(TAIL, TOTAL, WX, TMP, TMP2, SX, LCM, NEARSUM, NULL);
  char mode[16];
  if (scanf("%15s", mode) != 1) fail("mode");
  if (!strcmp(mode, "mult")) run_mult();
  else if (!strcmp(mode, "table")) run_table();
  else fail("mode");
  printf("count %llu\nntail %llu\nties %llu\nnear %llu\ngap %.6g\nupdate_errors %llu\n",
         COUNT, NTAIL, TIES > 0 ? TIES - 1 : 0, NEAR, GAP, BAD);
  return 0;
}
