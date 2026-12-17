// Certified bounds of the p-value of an r x c table with fixed totals.
// Header-only, C++17. Used by table_rxc (rxc.hpp) when the exact search
// stops; experiments/bounds/README.md has the proofs.
//
// The statistic is T = sum_ij g_ij(x_ij) (Pearson X^2 or sum log x_ij!) and
// p = P(T >= lim | totals). There are two bounds: Young's bound (cheap, good
// when p is far below the level) and the Fourier method (good when p is near
// the level or above it). Both use the same two facts:
//
// Windows. A cell x_ij has a hypergeometric law. G is the set of the tables
//    with each cell in a window [l_ij, h_ij]. eps_G >= P(x not in G) is the
//    sum of the masses outside the windows (geometric bounds: the law is
//    log-concave).
// Weights. With phi_ij(x) = exp(theta_ij x + z g_ij(x)) / x! (theta_ij =
//    a_i + b_j for any real a, b; z real or complex), W(z) is the sum over
//    the tables of G with these totals of prod_ij phi_ij(x_ij). Then
//    E[e^{zT} 1_G] = W(z) / W0, W0 = e^{a.R + b.C} N! / (prod R_i! prod C_j!).
//
// 1. Young's bound (young_bounds). The rows (or the columns), called units,
//    are independent given their totals, and W(s) is the value of the
//    convolution of the units at the totals of the other direction. Young's
//    inequality: W(s) <= prod_u ||U_u||_{p_u} with sum_u (1 - 1/p_u) = 1.
//    Each norm is a 1-D convolution over the cells of the unit. For s > 0
//    (Chernoff): p <= eps_G + e^{-s (lim - margin)} W(s) / W0 and
//    1 - p <= eps_G + e^{s (lim + margin)} W(-s) / W0.
// 2. The Fourier method (fourier_plan, fourier_bounds).
//    Lattice: the units are functions on the lattice of the partial sums of
//    the other direction (one coordinate is dropped: it follows from the
//    totals). Their convolution with periods M (powers of 2) is computed by
//    FFT. Its value at the totals is the sum of W over the points congruent
//    to the totals. For z = iw, the terms other than W(iw) have a sum of at
//    most the same terms for z = 0, and this sum is known: W(0) >= W0 (1 -
//    eps_G). The rounding error of the FFT has the bound of Higham (2002,
//    Thm 24.2). This gives chi_m = E[e^{2 pi i m (T - T0) / P} 1_G] with an
//    error bound.
//    Polynomials: the trigonometric polynomials of Vaaler (1985), of degree
//    H, are above and below the indicator of the arc {T >= lim}. Their means
//    are sums of chi_1 .. chi_H. They give p_lower and p_upper, with Young's
//    bound for the probability that T is outside [T0, T0 + P).
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef RXCB_TRACE
#include <cstdio>
#define RXCB_LOG(...) std::fprintf(stderr, __VA_ARGS__)
#else
#define RXCB_LOG(...) ((void)0)
#endif

namespace exactcounts {
namespace detail_rxcb {

using cplx = std::complex<double>;
using Clock = std::chrono::steady_clock;

constexpr double kU = 1.1102230246251565e-16;      // unit roundoff 2^-53
constexpr double kTiny = 2.2250738585072014e-308;  // smallest normal double
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kInf = std::numeric_limits<double>::infinity();
inline double gam(double k) { return k * kU / (1 - k * kU); }
// complex product by the usual formula (no checks of infinities)
inline std::complex<double> cmul(std::complex<double> a, std::complex<double> b) {
  return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()};
}

struct Stop : std::runtime_error {
  Stop() : std::runtime_error("time limit") {}
};

// ---------------------------------------------------------------- problem
struct Prob {
  int r = 0, c = 0;
  long long N = 0;
  std::vector<int> R, C;
  const std::vector<std::vector<std::vector<double>>>* g = nullptr;  // g[i][j][x], x <= min(R_i, C_j)
  const std::vector<double>* lf = nullptr;                           // log k!, k <= N + 1
  double lim = 0;     // the tail is T >= lim
  double margin = 0;  // |computed T - exact T| <= margin for every table
  bool chisq = true;
  bool has_deadline = false;
  Clock::time_point deadline;
  mutable long long work = 0;
  void tick() const {
    if (has_deadline && Clock::now() > deadline) throw Stop();
  }
  double G(int i, int j, int x) const { return (*g)[i][j][x]; }
  double L(long long k) const { return (*lf)[k]; }
};

// One direction of the table: the units are the rows (rows = true) or the
// columns; k indexes the other direction.
struct View {
  const Prob* P;
  bool rows;
  int U() const { return rows ? P->r : P->c; }
  int K() const { return rows ? P->c : P->r; }
  int TU(int u) const { return rows ? P->R[u] : P->C[u]; }
  int TK(int k) const { return rows ? P->C[k] : P->R[k]; }
  int ci(int u, int k) const { return rows ? u : k; }
  int cj(int u, int k) const { return rows ? k : u; }
};

// ---------------------------------------------------------------- windows
struct Win {
  int lo = 0, hi = -1;  // inclusive
};
struct Grid {
  int r = 0, c = 0;
  std::vector<Win> w;
  double eps = 0;  // >= P(some cell outside its window)
  const Win& at(int i, int j) const { return w[(size_t)i * c + j]; }
};

// log of the hypergeometric law of a cell (x of the C draws among the R of
// N); err: bound of the absolute error (9 values of lf, each with relative
// error <= 4u, and 8 additions)
inline double lhyp(const Prob& P, int Ri, int Cj, int x, double* err = nullptr) {
  const long long N = P.N;
  const double t[9] = {P.L(Ri), P.L(x), P.L(Ri - x), P.L(N - Ri), P.L(Cj - x), P.L(N - Ri - Cj + x),
                       P.L(N), P.L(Cj), P.L(N - Cj)};
  const double v = t[0] - t[1] - t[2] + t[3] - t[4] - t[5] - t[6] + t[7] + t[8];
  if (err) {
    double a = 0;
    for (double y : t) a += y;
    *err = (4 * kU + gam(9)) * a * 1.01 + 1e-300;
  }
  return v;
}

// Windows: the values with log pmf >= log pmf(mode) - B. eps: sum of the
// masses outside. Beyond the window the ratio of two terms is at most the
// first ratio (log-concave law), so a tail is at most t / (1 - q).
inline Grid make_windows(const Prob& P, double B) {
  Grid G;
  G.r = P.r; G.c = P.c;
  G.w.resize((size_t)P.r * P.c);
  double eps = 0;
  for (int i = 0; i < P.r; ++i)
    for (int j = 0; j < P.c; ++j) {
      const int Ri = P.R[i], Cj = P.C[j];
      const int lo = (int)std::max<long long>(0, (long long)Ri + Cj - P.N), hi = std::min(Ri, Cj);
      int m = (int)(((double)Ri + 1) * ((double)Cj + 1) / ((double)P.N + 2));
      m = std::min(hi, std::max(lo, m));
      while (m < hi && lhyp(P, Ri, Cj, m + 1) > lhyp(P, Ri, Cj, m)) ++m;
      while (m > lo && lhyp(P, Ri, Cj, m - 1) > lhyp(P, Ri, Cj, m)) --m;
      const double top = lhyp(P, Ri, Cj, m);
      int in = m, out = lo - 1;  // concave log pmf: binary search of each end
      while (in - out > 1) {
        const int md = out + (in - out) / 2;
        if (lhyp(P, Ri, Cj, md) >= top - B) in = md; else out = md;
      }
      const int a = in;
      in = m; out = hi + 1;
      while (out - in > 1) {
        const int md = in + (out - in) / 2;
        if (lhyp(P, Ri, Cj, md) >= top - B) in = md; else out = md;
      }
      const int b = in;
      G.w[(size_t)i * P.c + j] = Win{a, b};
      auto tail = [&](int x0, int dir) {  // mass of x0, x0 + dir, ... (x0 past the mode)
        double e1 = 0, e2 = 0;
        const double l1 = lhyp(P, Ri, Cj, x0, &e1);
        const int x1 = x0 + dir;
        if (x1 < lo || x1 > hi) return std::exp(l1 + e1);
        const double l2 = lhyp(P, Ri, Cj, x1, &e2);
        const double q = std::exp(l2 - l1 + e1 + e2);
        if (q < 0.999) return std::exp(l1 + e1) / (1 - q) * (1 + 4 * kU);
        double s = 0;  // ratio near 1: sum the terms
        for (int x = x0; x >= lo && x <= hi; x += dir) {
          double e = 0;
          const double l = lhyp(P, Ri, Cj, x, &e);
          s += std::exp(l + e);
        }
        return s * (1 + gam(hi - lo + 4));
      };
      if (a > lo) eps += tail(a - 1, -1);
      if (b < hi) eps += tail(b + 1, +1);
    }
  G.eps = std::min(1.0, eps * (1 + gam(2.0 * P.r * P.c + 2)));
  return G;
}

// ---------------------------------------------------------------- tilts
// theta_ij = a_i + b_j. The tilted cell law is proportional to
// exp(theta x + s g(x)) / x! on the window.
struct Tilt {
  std::vector<double> a, b;
};

struct Mom {
  double mean = 0, var = 0;
};
inline Mom cell_mom(const Prob& P, int i, int j, const Win& w, double theta, double s) {
  double mx = -kInf;
  for (int x = w.lo; x <= w.hi; ++x) mx = std::max(mx, theta * x + s * P.G(i, j, x) - P.L(x));
  double S0 = 0, S1 = 0, S2 = 0;
  for (int x = w.lo; x <= w.hi; ++x) {
    const double v = std::exp(theta * x + s * P.G(i, j, x) - P.L(x) - mx);
    const double d = x - w.lo;
    S0 += v; S1 += v * d; S2 += v * d * d;
  }
  P.work += w.hi - w.lo + 1;
  Mom m;
  m.mean = w.lo + S1 / S0;
  m.var = std::max(0.0, S2 / S0 - (S1 / S0) * (S1 / S0));
  return m;
}

// Newton steps on the margins of the tilted product law (any tilt gives
// valid bounds; this one puts the mass of the units near the margins)
inline void fit_tilt(const Prob& P, const Grid& G, double s, Tilt& t, int iters = 40) {
  const double lN = std::log((double)P.N);
  if ((int)t.a.size() != P.r || (int)t.b.size() != P.c) {
    t.a.assign(P.r, 0.0); t.b.assign(P.c, 0.0);
    for (int i = 0; i < P.r; ++i) t.a[i] = std::log((double)P.R[i]) - 0.5 * lN;
    for (int j = 0; j < P.c; ++j) t.b[j] = std::log((double)P.C[j]) - 0.5 * lN;
  }
  std::vector<double> mean((size_t)P.r * P.c), var((size_t)P.r * P.c);
  for (int it = 0; it < iters; ++it) {
    double worst = 0;
    for (int side = 0; side < 2; ++side) {
      for (int i = 0; i < P.r; ++i)
        for (int j = 0; j < P.c; ++j) {
          const Mom m = cell_mom(P, i, j, G.at(i, j), t.a[i] + t.b[j], s);
          mean[(size_t)i * P.c + j] = m.mean;
          var[(size_t)i * P.c + j] = m.var;
        }
      const int nl = side == 0 ? P.r : P.c, no = side == 0 ? P.c : P.r;
      for (int l = 0; l < nl; ++l) {
        double sm = 0, sv = 0;
        for (int o = 0; o < no; ++o) {
          const size_t q = side == 0 ? (size_t)l * P.c + o : (size_t)o * P.c + l;
          sm += mean[q]; sv += var[q];
        }
        const double tot = side == 0 ? P.R[l] : P.C[l];
        double d = sv > 1e-12 ? (tot - sm) / sv : 0.0;
        d = std::max(-1.0, std::min(1.0, d));
        (side == 0 ? t.a[l] : t.b[l]) += d;
        worst = std::max(worst, std::fabs(tot - sm) / (std::sqrt(sv) + 1));
      }
    }
    P.tick();
    if (worst < 1e-3) break;
  }
}

// ---------------------------------------------------------------- 1-D convolutions
// log of an upper bound of sum over x_1 + ... + x_K = target of
// prod_k exp(v_k[x_k - lo_k]), the v_k given (log values). Each sequence is
// scaled to max 1 and each partial convolution to max 1 (its largest term is
// >= 1). All terms are >= 0: a computed sum of products has relative error
// <= gam(number of terms + 2); a product below the double range has an
// absolute error <= 2 kTiny, and such errors grow at most by the length of
// the next sequence (its values are <= 1). -inf when no term.
struct Seq {
  int lo = 0;
  std::vector<double> v;  // log values
};
inline double log_conv_upper(const std::vector<Seq>& seqs, long long target, Prob const* P = nullptr) {
  const int K = (int)seqs.size();
  long long minsum = 0, maxsum = 0;
  for (auto& q : seqs) {
    if (q.v.empty()) return -kInf;
    minsum += q.lo; maxsum += q.lo + (long long)q.v.size() - 1;
  }
  if (target < minsum || target > maxsum) return -kInf;
  // two groups with balanced lengths (the last product is a dot product)
  std::vector<int> ord(K);
  for (int k = 0; k < K; ++k) ord[k] = k;
  std::sort(ord.begin(), ord.end(), [&](int a, int b) { return seqs[a].v.size() > seqs[b].v.size(); });
  std::vector<int> g1, g2;
  long long l1 = 0, l2 = 0;
  for (int k : ord) {
    if (l1 <= l2) { g1.push_back(k); l1 += seqs[k].v.size(); }
    else { g2.push_back(k); l2 += seqs[k].v.size(); }
  }
  double rel = 0, lscale = 0, lerr = 0;
  // one group: acc = convolution of its sequences (scaled); aerr: absolute
  // error bound from the values below the double range (in units of acc)
  auto group = [&](const std::vector<int>& gi, long long& lo, std::vector<double>& acc, double& aerr) {
    acc.assign(1, 1.0);
    lo = 0;
    aerr = 0;
    std::vector<double> a, out;
    for (int k : gi) {
      const Seq& q = seqs[k];
      double m = -kInf;
      for (double x : q.v) m = std::max(m, x);
      a.resize(q.v.size());
      for (size_t x = 0; x < a.size(); ++x) a[x] = std::exp(q.v[x] - m);
      rel = (1 + rel) * (1 + 4 * kU) - 1;  // the subtraction and exp of each value
      out.assign(acc.size() + a.size() - 1, 0.0);
      for (size_t x = 0; x < acc.size(); ++x) {
        const double ax = acc[x];
        if (ax == 0) continue;
        double* o = out.data() + x;
        for (size_t y = 0; y < a.size(); ++y) o[y] += ax * a[y];
      }
      if (P) { P->work += (long long)(acc.size() * a.size()); P->tick(); }
      rel = (1 + rel) * (1 + gam((double)std::min(acc.size(), a.size()) + 3)) - 1;
      aerr = aerr * (double)a.size() + (double)acc.size() * a.size() * 4 * kTiny;
      double mx = 0;
      for (double x : out) mx = std::max(mx, x);
      // mx >= 1 (the largest value of acc and of a is 1)
      for (double& x : out) x /= mx;
      rel = (1 + rel) * (1 + kU) - 1;
      aerr /= mx;
      const double lm = std::log(mx);
      lscale += m + lm;
      lerr += 2 * kU * (std::fabs(m) + std::fabs(lm) + 1);
      acc.swap(out);
      lo += q.lo;
    }
  };
  long long lo1 = 0, lo2 = 0;
  std::vector<double> A1, A2;
  double ae1 = 0, ae2 = 0;
  group(g1, lo1, A1, ae1);
  group(g2, lo2, A2, ae2);
  // sum over x of A1[x - lo1] A2[target - x - lo2]
  const long long xa = std::max(lo1, target - lo2 - (long long)A2.size() + 1);
  const long long xb = std::min(lo1 + (long long)A1.size() - 1, target - lo2);
  double s = 0;
  for (long long x = xa; x <= xb; ++x) s += A1[x - lo1] * A2[target - x - lo2];
  rel = (1 + rel) * (1 + gam((double)(xb - xa + 1) + 2)) - 1;
  // values of A1, A2 are <= 1: the absolute errors grow by at most the number of terms
  const double nt = (double)std::max<long long>(0, xb - xa + 1);
  const double up = s * (1 + 2 * rel) + (ae1 + ae2 + 4 * kTiny) * (nt + 1) * (1 + 2 * rel);
  if (!(up > 0)) return -kInf;
  return lscale + std::log(up) + lerr + 4 * kU * std::fabs(lscale);
}

// ---------------------------------------------------------------- Young's inequality
// Exponents p_u from q_u = 1 - 1/p_u: q_u = 1 - kappa / T_u on the k largest
// units (k >= 2, kappa = (k - 1) / sum 1/T_u, largest k with all q_u > 0),
// 0 on the others (the best choice for Gaussian units with covariances
// proportional to T_u). sum q_u = 1.
inline std::vector<double> young_q(const std::vector<double>& T) {
  const int U = (int)T.size();
  std::vector<int> ord(U);
  for (int u = 0; u < U; ++u) ord[u] = u;
  std::sort(ord.begin(), ord.end(), [&](int a, int b) { return T[a] > T[b]; });
  std::vector<double> q(U, 0.0);
  if (U == 1) { q[0] = 1; return q; }
  int best = 2;
  double inv = 1 / T[ord[0]] + 1 / T[ord[1]];
  double kappa = 1 / inv;
  for (int k = 3; k <= U; ++k) {
    const double inv2 = inv + 1 / T[ord[k - 1]];
    const double kap2 = (k - 1) / inv2;
    if (kap2 >= T[ord[k - 1]]) break;
    best = k; inv = inv2; kappa = kap2;
  }
  double s = 0;
  for (int k = 0; k < best; ++k) { q[ord[k]] = 1 - kappa / T[ord[k]]; s += q[ord[k]]; }
  for (int k = 0; k < best; ++k) q[ord[k]] /= s;  // exact sum 1 up to rounding
  return q;
}

// log W0 = a.R + b.C + log N! - sum log R_i! - sum log C_j!, and a bound of
// its rounding error
inline double log_w0(const Prob& P, const Tilt& t, double* err) {
  double v = P.L(P.N), a = P.L(P.N);
  for (int i = 0; i < P.r; ++i) { v += t.a[i] * P.R[i] - P.L(P.R[i]); a += std::fabs(t.a[i] * P.R[i]) + P.L(P.R[i]); }
  for (int j = 0; j < P.c; ++j) { v += t.b[j] * P.C[j] - P.L(P.C[j]); a += std::fabs(t.b[j] * P.C[j]) + P.L(P.C[j]); }
  if (err) *err = (4 * kU + gam(2.0 * (P.r + P.c) + 4)) * a * 1.01;
  return v;
}

// log of an upper bound of E[e^{sT} 1_G | totals] by Young's inequality, the
// units are the rows or the columns
inline double young_log1(const Prob& P, const Grid& G, const Tilt& t, double s, bool rows) {
  const View V{&P, rows};
  const int U = V.U(), K = V.K();
  std::vector<double> T(U);
  for (int u = 0; u < U; ++u) T[u] = V.TU(u);
  const std::vector<double> q = young_q(T);
  double total = 0, err = 0, mag = 0;
  std::vector<Seq> seqs(K);
  for (int u = 0; u < U; ++u) {
    const double p = 1 / (1 - q[u]);
    for (int k = 0; k < K; ++k) {
      const int i = V.ci(u, k), j = V.cj(u, k);
      const Win& w = G.at(i, j);
      const double th = t.a[i] + t.b[j];
      Seq& sq = seqs[k];
      sq.lo = w.lo;
      sq.v.resize(w.hi - w.lo + 1);
      double emax = 0;
      for (int x = w.lo; x <= w.hi; ++x) {
        const double gx = P.G(i, j, x), l = P.L(x);
        sq.v[x - w.lo] = p * (th * x + s * gx - l);
        emax = std::max(emax, std::fabs(th * x) + std::fabs(s * gx) + l);
      }
      err += (4 * kU + gam(6)) * emax * 1.01;  // the error of p v / p is that of v, plus 2u of it
    }
    const double Lu = log_conv_upper(seqs, V.TU(u), &P);
    if (Lu == -kInf) return -kInf;  // no table of G has the margins
    total += Lu / p;
    mag += std::fabs(Lu / p);
  }
  double ew = 0;
  const double lw0 = log_w0(P, t, &ew);
  return total - lw0 + err + ew + 4 * kU * (mag + std::fabs(lw0)) + 1e-14;
}

// the smaller of the two choices of the units
inline double young_log(const Prob& P, const Grid& G, const Tilt& t, double s) {
  return std::min(young_log1(P, G, t, s, true), young_log1(P, G, t, s, false));
}

// ---------------------------------------------------------------- minimization in one variable
// f on [a, b]: a grid of n points (geometric from a > 0), then golden
// section around the best point. Returns (x, f(x)) of the best value seen.
template <class F>
inline std::pair<double, double> minimize1(F f, double a, double b, int ngrid, int ngold) {
  double bx = a, bf = kInf;
  std::vector<double> xs(ngrid), fs(ngrid);
  for (int k = 0; k < ngrid; ++k) {
    xs[k] = a * std::pow(b / a, (double)k / (ngrid - 1));
    fs[k] = f(xs[k]);
    if (fs[k] < bf) { bf = fs[k]; bx = xs[k]; }
  }
  int kb = 0;
  for (int k = 0; k < ngrid; ++k)
    if (fs[k] == bf) { kb = k; break; }
  double lo = xs[std::max(0, kb - 1)], hi = xs[std::min(ngrid - 1, kb + 1)];
  const double gr = 0.6180339887498949;
  double x1 = hi - gr * (hi - lo), x2 = lo + gr * (hi - lo);
  double f1 = f(x1), f2 = f(x2);
  for (int it = 0; it < ngold; ++it) {
    if (f1 < bf) { bf = f1; bx = x1; }
    if (f2 < bf) { bf = f2; bx = x2; }
    if (f1 <= f2) { hi = x2; x2 = x1; f2 = f1; x1 = hi - gr * (hi - lo); f1 = f(x1); }
    else { lo = x1; x1 = x2; f1 = f2; x2 = lo + gr * (hi - lo); f2 = f(x2); }
  }
  if (f1 < bf) { bf = f1; bx = x1; }
  if (f2 < bf) { bf = f2; bx = x2; }
  return {bx, bf};
}

// ---------------------------------------------------------------- FFT
// Radix-2 Cooley-Tukey (decimation in time, bit reversal first). Weights
// w_k = exp(-2 pi i k / n) from cos and sin of an angle reduced to
// [0, pi/4] (error <= mu = 1e-15 assumed: 2.5u on the angle and one ulp of
// cos and sin). Higham (2002), Theorem 24.2: ||fl(F x) - F x||_2 <=
// t eta / (1 - t eta) ||F x||_2, t = log2 n, eta = mu + gam(4) (sqrt 2 + mu).
constexpr double kMu = 1e-15;
inline cplx unit_root(long long k, long long n) {  // exp(-2 pi i k / n)
  k %= n;
  if (k < 0) k += n;
  if (n % 4 != 0) {
    const double a = 2 * kPi * (double)k / (double)n;
    return cplx(std::cos(a), -std::sin(a));
  }
  const long long qn = n / 4, quad = k / qn;
  long long j = k % qn;  // angle 2 pi j / n in [0, pi/2)
  double cs, sn;
  if (2 * j <= qn) {
    const double a = 2 * kPi * (double)j / (double)n;
    cs = std::cos(a); sn = std::sin(a);
  } else {
    const double a = 2 * kPi * (double)(qn - j) / (double)n;
    cs = std::sin(a); sn = std::cos(a);
  }
  cplx e(cs, sn);  // exp(+i angle)
  for (long long q = 0; q < quad; ++q) e = cplx(-e.imag(), e.real());  // times i: exact
  return std::conj(e);
}

struct FFT1 {
  int n = 1, t = 0;
  std::vector<cplx> w;   // w[k] = exp(-2 pi i k / n), k < n
  std::vector<cplx> sw;  // weights of each stage, contiguous: stage len at sw[len / 2 - 1 ..]
  std::vector<int> rev;
  void init(int n_) {
    n = n_; t = 0;
    while ((1 << t) < n) ++t;
    w.resize(n);
    for (int k = 0; k < n; ++k) w[k] = unit_root(k, n);
    sw.assign(n > 1 ? n - 1 : 0, cplx(1, 0));
    for (int len = 2; len <= n; len <<= 1)
      for (int j = 0; j < len / 2; ++j) sw[len / 2 - 1 + j] = w[(long long)j * (n / len)];
    rev.assign(n, 0);
    for (int k = 0; k < n; ++k) {
      int x = k, y = 0;
      for (int b = 0; b < t; ++b) { y = (y << 1) | (x & 1); x >>= 1; }
      rev[k] = y;
    }
  }
  // n-point FFT of the rows of a (row q at a + q st, st values each):
  // the same operations on each of the st columns
  void run(cplx* a, long long st) const {
    for (int k = 0; k < n; ++k)
      if (k < rev[k]) std::swap_ranges(a + (long long)k * st, a + (long long)(k + 1) * st, a + (long long)rev[k] * st);
    double* d = reinterpret_cast<double*>(a);
    for (int len = 2; len <= n; len <<= 1) {
      const int half = len >> 1;
      const cplx* wl = sw.data() + (half - 1);
      for (int i = 0; i < n; i += len)
        for (int j = 0; j < half; ++j) {
          const double wr = wl[j].real(), wi = wl[j].imag();
          double* p = d + 2 * (long long)(i + j) * st;
          double* q = d + 2 * (long long)(i + j + half) * st;
          for (long long c = 0; c < 2 * st; c += 2) {
            const double vr = q[c] * wr - q[c + 1] * wi, vi = q[c] * wi + q[c + 1] * wr;
            const double ur = p[c], ui = p[c + 1];
            p[c] = ur + vr; p[c + 1] = ui + vi;
            q[c] = ur - vr; q[c + 1] = ui - vi;
          }
        }
    }
  }
  double relerr() const {  // Higham, Thm 24.2
    const double eta = kMu + gam(4) * (std::sqrt(2.0) + kMu);
    return t * eta / (1 - t * eta);
  }
};

// d-dimensional FFT (row-major, the last coordinate contiguous): 1-D FFTs
// along each axis (rows of the later coordinates as vectors). Error: e_k =
// relerr of axis k; each axis is sqrt(M_k) times a unitary map, so the total
// relative 2-norm error is at most prod (1 + e_k) - 1.
struct FFTN {
  std::vector<int> M;
  std::vector<FFT1> f;
  long long n = 1;
  void init(const std::vector<int>& M_) {
    M = M_; n = 1;
    f.resize(M.size());
    for (size_t d = 0; d < M.size(); ++d) { f[d].init(M[d]); n *= M[d]; }
  }
  void run(cplx* a, const Prob* P) const {
    const int D = (int)M.size();
    long long st = 1;
    for (int d = D - 1; d >= 0; --d) {
      const int m = M[d];
      if (m > 1) {
        const long long outer = n / ((long long)m * st);
        for (long long o = 0; o < outer; ++o) f[d].run(a + o * m * st, st);
        if (P) { P->work += n; P->tick(); }
      }
      st *= m;
    }
  }
  double relerr() const {
    double e = 1;
    for (auto& x : f) e *= 1 + x.relerr();
    return e - 1;
  }
};

// ---------------------------------------------------------------- lattice
// The units of View V are kernels on the lattice of the coordinates crd
// (the other direction without kdep); the value of the dropped coordinate
// follows from the total of the unit. Periods M (powers of 2).
struct Lattice {
  const Prob* P = nullptr;
  bool rows = true;
  int U = 0, K = 0, kdep = 0, D = 0;
  std::vector<int> crd, M, tgt;
  std::vector<long long> stride;
  long long n = 0;
  FFTN fft;
  std::vector<cplx> acc, ker;
  double cost = 0;                       // about the number of operations of one sum
  std::vector<std::vector<cplx>> phase;  // phase[d][y] = exp(2 pi i y tgt_d / M_d)

  // Plan for the variances var[k] of the coordinate sums. The periods
  // (powers of 2) are doubled, the one with the largest term first, until
  // the estimated aliased mass sum_k 2 exp(-M_k^2 / (2 var_k)) (Gaussian
  // law: the images are M_k away) is <= delta, or M_k exceeds the range of
  // coordinate k (then no image). false if n > nmax. The bounds do not use
  // this estimate: the aliased mass is computed with z = 0.
  bool plan(const Prob& P_, const Grid& G, bool rows_, const std::vector<double>& var, double delta,
            long long nmax) {
    P = &P_; rows = rows_;
    const View V{P, rows};
    U = V.U(); K = V.K(); D = K - 1;
    kdep = 0;
    for (int k = 1; k < K; ++k)
      if (var[k] > var[kdep]) kdep = k;
    crd.clear(); M.clear(); tgt.clear();
    std::vector<long long> range;
    for (int k = 0; k < K; ++k) {
      if (k == kdep) continue;
      long long rg = 0;
      for (int u = 0; u < U; ++u) {
        const Win& w = G.at(V.ci(u, k), V.cj(u, k));
        rg += w.hi - w.lo;
      }
      crd.push_back(k);
      range.push_back(rg);
      long long m = 1;
      while ((double)m < std::min((double)rg + 1, 2 * std::sqrt(var[k]))) m <<= 1;
      M.push_back((int)m);
    }
    auto term = [&](int d) {
      if ((long long)M[d] > range[d]) return 0.0;
      return 2 * std::exp(-(double)M[d] * M[d] / (2 * std::max(var[crd[d]], 1e-9)));
    };
    n = 1;
    for (int m : M)
      if ((n *= m) > nmax) return false;
    for (;;) {
      double tot = 0, big = -1;
      int db = -1;
      for (int d = 0; d < D; ++d) {
        const double t = term(d);
        tot += t;
        if (t > big) { big = t; db = d; }
      }
      if (tot <= delta || db < 0 || big <= 0) break;
      M[db] *= 2;
      n *= 2;
      if (n > nmax) return false;
    }
    for (int d = 0; d < D; ++d) tgt.push_back((int)(V.TK(crd[d]) % M[d]));
    stride.assign(D, 1);
    for (int d = D - 2; d >= 0; --d) stride[d] = stride[d + 1] * M[d + 1];
    fft.init(M);
    phase.assign(D, {});
    for (int d = 0; d < D; ++d) {
      phase[d].resize(M[d]);
      for (int y = 0; y < M[d]; ++y) phase[d][y] = std::conj(fft.f[d].w[(long long)y * tgt[d] % M[d]]);
    }
    return true;
  }

  // Kernel of unit u from the cell factors f[k][x - lo] (complex), into ker
  // (periodized). Returns the largest number of terms added into one entry
  // (bound) in mterms.
  void build(const Grid& G, int u, const std::vector<std::vector<cplx>>& f, double& mterms) {
    const View V{P, rows};
    ker.assign((size_t)n, cplx(0, 0));
    const int TUu = V.TU(u);
    std::vector<Win> w(K);
    for (int k = 0; k < K; ++k) w[k] = G.at(V.ci(u, k), V.cj(u, k));
    const Win wd = w[kdep];
    // suffix sums of the window ends over the coordinates d.., for pruning
    std::vector<long long> slo(D + 1, 0), shi(D + 1, 0);
    for (int d = D - 1; d >= 0; --d) { slo[d] = slo[d + 1] + w[crd[d]].lo; shi[d] = shi[d + 1] + w[crd[d]].hi; }
    mterms = 1;
    for (int d = 0; d < D; ++d) mterms *= std::floor((double)(w[crd[d]].hi - w[crd[d]].lo) / M[d]) + 1;
    // the dependent factor reversed: fr[y - (TU - S - hi_dep)] = f_dep[TU - S - y - lo_dep]
    const std::vector<cplx>& fdep = f[kdep];
    std::vector<cplx> fr(fdep.rbegin(), fdep.rend());
    std::vector<cplx> pr(D + 1);
    std::vector<long long> sum(D + 1), idx(D + 1);
    pr[0] = cplx(1, 0); sum[0] = 0; idx[0] = 0;
    const int last = D - 1;
    const Win wl = w[crd[last]];
    const std::vector<cplx>& fl = f[crd[last]];
    const int Ml = M[last];
    long long cnt = 0;
    auto inner = [&](long long S, cplx pv, long long base) {
      const long long ya = std::max<long long>(wl.lo, (long long)TUu - S - wd.hi);
      const long long yb = std::min<long long>(wl.hi, (long long)TUu - S - wd.lo);
      if (ya > yb) return;
      const long long off = (long long)TUu - S - wd.hi;  // fr index = y - off
      long long yy = ya;
      cplx* kb = ker.data() + base;
      while (yy <= yb) {
        const long long start = yy % Ml;
        const long long run = std::min(yb - yy + 1, (long long)Ml - start);
        const cplx* a = fl.data() + (yy - wl.lo);
        const cplx* b = fr.data() + (yy - off);
        cplx* o = kb + start;
        const double pr_ = pv.real(), pi_ = pv.imag();
        for (long long q = 0; q < run; ++q) {
          const double ar = a[q].real(), ai = a[q].imag(), br = b[q].real(), bi = b[q].imag();
          const double tr = ar * br - ai * bi, ti = ar * bi + ai * br;
          o[q] += cplx(pr_ * tr - pi_ * ti, pr_ * ti + pi_ * tr);
        }
        yy += run;
        cnt += run;
      }
    };
    if (D == 1) {
      inner(0, cplx(1, 0), 0);
    } else {
      // iterative odometer over d = 0 .. D-2
      std::vector<int> yv(D - 1);
      int d = 0;
      yv[0] = w[crd[0]].lo - 1;
      while (d >= 0) {
        ++yv[d];
        const Win& wk = w[crd[d]];
        // feasibility: S + y + (sum of the later windows) can reach TU - [dep window]
        if (yv[d] > wk.hi || sum[d] + yv[d] + slo[d + 1] + wd.lo > TUu) { --d; continue; }
        if (sum[d] + yv[d] + shi[d + 1] + wd.hi < TUu) continue;
        sum[d + 1] = sum[d] + yv[d];
        pr[d + 1] = cmul(pr[d], f[crd[d]][yv[d] - wk.lo]);
        idx[d + 1] = idx[d] + (long long)(yv[d] % M[d]) * stride[d];
        if (d + 1 == D - 1) {
          inner(sum[d + 1], pr[d + 1], idx[d + 1]);
          if ((cnt & 0xfffff) == 0) P->tick();
        } else {
          ++d;
          yv[d] = w[crd[d]].lo - 1;
        }
      }
    }
    P->work += cnt;
    P->tick();
  }

  // (1/n) sum_theta acc(theta) phase(theta) with Neumaier sums; sabs = (1/n)
  // sum of the moduli
  cplx dot(double& sabs) const {
    double sr = 0, cr = 0, si = 0, ci = 0, sa = 0;
    std::vector<int> yv(D, 0);
    for (long long q = 0; q < n; ++q) {
      cplx ph(1, 0);
      for (int d = 0; d < D; ++d) ph = cmul(ph, phase[d][yv[d]]);
      const cplx t = cmul(acc[q], ph);
      auto neu = [](double& s, double& c, double v) {
        const double tt = s + v;
        c += std::fabs(s) >= std::fabs(v) ? (s - tt) + v : (v - tt) + s;
        s = tt;
      };
      neu(sr, cr, t.real());
      neu(si, ci, t.imag());
      sa += std::abs(t);
      for (int d = D - 1; d >= 0; --d) {
        if (++yv[d] < M[d]) break;
        yv[d] = 0;
      }
    }
    sabs = sa / (double)n;
    return cplx(sr + cr, si + ci) / (double)n;
  }
};

// Result of one lattice evaluation: the periodized convolution at the
// totals is e^{shift} (val +- err), shift: see Factors
struct LatVal {
  cplx val;
  double err = 0;
};

// Cell factors at frequency w: exp(theta x - lf[x] - m_ij) e^{i w (g(x) -
// g(lo))}, with m_ij the largest log modulus of the cell. The constant phase
// e^{i w sum g(lo)} goes to phase. w = 0 gives the moduli.
struct Factors {
  std::vector<std::vector<std::vector<cplx>>> f;  // f[u][k][x - lo]
  double shift = 0, shift_err = 0;                // sum of the m_ij
  std::vector<double> relin;                      // per unit: bound of the relative error of each term
  double phase = 0, phase_err = 0;
};
inline Factors char_factors(const Prob& P, const Grid& G, const Tilt& t, double w, const View& V) {
  Factors F;
  const int U = V.U(), K = V.K();
  F.f.assign(U, std::vector<std::vector<cplx>>(K));
  F.relin.assign(U, 0);
  std::vector<double> lv;
  for (int u = 0; u < U; ++u) {
    double elog = 0, eph = 0;
    for (int k = 0; k < K; ++k) {
      const int i = V.ci(u, k), j = V.cj(u, k);
      const Win& wn = G.at(i, j);
      const double th = t.a[i] + t.b[j];
      const double g0 = P.G(i, j, wn.lo);
      double m = -kInf, emax = 0, amax = 0;
      lv.resize(wn.hi - wn.lo + 1);
      for (int x = wn.lo; x <= wn.hi; ++x) {
        const double l = P.L(x);
        lv[x - wn.lo] = th * x - l;
        m = std::max(m, lv[x - wn.lo]);
        emax = std::max(emax, std::fabs(th * x) + l);
      }
      auto& fk = F.f[u][k];
      fk.resize(lv.size());
      for (int x = wn.lo; x <= wn.hi; ++x) {
        const double a = w * (P.G(i, j, x) - g0);
        amax = std::max(amax, std::fabs(a));
        fk[x - wn.lo] = std::exp(lv[x - wn.lo] - m) * cplx(std::cos(a), std::sin(a));
      }
      F.shift += m;
      F.shift_err += kU * std::fabs(F.shift);
      F.phase += w * g0;
      F.phase_err += gam(2) * std::fabs(w * g0) + kU * std::fabs(F.phase);
      elog += (4 * kU + gam(4)) * emax * 1.01 + 2 * kU * (std::fabs(m) + 1);
      eph += gam(3) * amax + 2 * kU;  // the angle (two roundings, and those of g) and cos, sin
    }
    F.relin[u] = std::expm1(elog) + eph * 1.01 + 2 * kU * K;
  }
  return F;
}

// L1 and L2 norms (upper bounds) of the kernels of the moduli, per unit
struct Norms {
  std::vector<double> n1, n2;
};

// Lattice convolution of the units with the factors F. moduli: F is for
// w = 0, and the norms A are computed here; else A is an input.
inline LatVal lattice_conv(Lattice& L, const Grid& G, const Factors& F, Norms& A, bool moduli) {
  const int U = L.U;
  const double sqn = std::sqrt((double)L.n);
  L.acc.assign((size_t)L.n, cplx(1, 0));
  std::vector<double> dU(U), B(U);
  if (moduli) { A.n1.assign(U, 0); A.n2.assign(U, 0); }
  const double efft = L.fft.relerr();
  for (int u = 0; u < U; ++u) {
    double mterms = 1;
    L.build(G, u, F.f[u], mterms);
    // K + 1 complex products per term (each <= sqrt(2) gam(2)), then sums of mterms terms
    const double gb = (1 + F.relin[u]) * (1 + gam(3.0 * L.K + 6)) * (1 + gam(mterms + 2)) - 1;
    double s1 = 0, s2 = 0;
    for (const cplx& v : L.ker) { const double a = std::abs(v); s1 += a; s2 += a * a; }
    const double n2c = std::sqrt(s2) * (1 + gam((double)L.n + 4));  // ||computed kernel||_2, rounded up
    if (moduli) {
      A.n1[u] = s1 * (1 + gam((double)L.n + 2)) * (1 + 2 * gb);
      A.n2[u] = n2c * (1 + 2 * gb);
    }
    dU[u] = gb * A.n2[u] + efft * n2c;
    B[u] = A.n1[u] + sqn * dU[u];
    L.fft.run(L.ker.data(), L.P);
    for (long long q = 0; q < L.n; ++q) L.acc[q] = cmul(L.acc[q], L.ker[q]);
  }
  double sabs = 0;
  LatVal r;
  r.val = L.dot(sabs);
  // |exact - computed|: FFT and kernel errors (sum_u d_u prod_{v != u} B_v),
  // products and sum (relative error of each term <= gam(4 (U + D) + 8) + D mu)
  double eprod = 0;
  for (int u = 0; u < U; ++u) {
    double t = dU[u];
    for (int w = 0; w < U; ++w)
      if (w != u) t *= B[w];
    eprod += t;
  }
  // Neumaier sums: 2u |sum| + O(n u^2) sum of the moduli
  const double esum = (gam(4.0 * (U + L.D) + 8) + L.D * kMu + 4 * kU + 8 * (double)L.n * kU * kU) * sabs * 1.01;
  r.err = (eprod + esum) * 1.01 + 1e-300;
  return r;
}

// variances of the coordinate sums (other direction of V): each unit is a
// vector of independent cells conditioned on its total; its covariance is
// about diag(v) - v v' / sum(v) (Gaussian approximation), v = the variances
// of the tilted cell laws. Used only to choose the periods.
inline std::vector<double> coord_var(const Prob& P, const Grid& G, const Tilt& t, const View& V) {
  std::vector<double> var(V.K(), 0.0), v(V.K());
  for (int u = 0; u < V.U(); ++u) {
    double sv = 0;
    for (int k = 0; k < V.K(); ++k) {
      const int i = V.ci(u, k), j = V.cj(u, k);
      v[k] = cell_mom(P, i, j, G.at(i, j), t.a[i] + t.b[j], 0.0).var;
      sv += v[k];
    }
    for (int k = 0; k < V.K(); ++k) var[k] += sv > 0 ? v[k] - v[k] * v[k] / sv : 0.0;
  }
  return var;
}

// Number of the kernel terms of a view
inline double box_terms(const Grid& G, const View& V, int kdep) {
  double tot = 0;
  for (int u = 0; u < V.U(); ++u) {
    double b = 1;
    for (int k = 0; k < V.K(); ++k)
      if (k != kdep) {
        const Win& w = G.at(V.ci(u, k), V.cj(u, k));
        b *= w.hi - w.lo + 1;
      }
    tot += b;
  }
  return tot;
}

// The view and the periods with the smallest cost (n log n per unit plus the
// kernel terms) for the aliasing goal delta; false when no lattice fits nmax
inline bool plan_best(const Prob& P, const Grid& G, const Tilt& t, double delta, long long nmax, Lattice& L) {
  bool ok = false;
  for (bool rows : {true, false}) {
    const View V{&P, rows};
    Lattice T;
    if (!T.plan(P, G, rows, coord_var(P, G, t, V), delta, nmax)) continue;
    T.cost = (double)T.U * T.n * (std::log2((double)T.n) + 4) + box_terms(G, V, T.kdep);
    if (!ok || T.cost < L.cost) L = std::move(T);
    ok = true;
  }
  return ok;
}

// ---------------------------------------------------------------- Vaaler
// rho(x) = pi x (1 - x) cot(pi x) + x (0 < x < 1). Vaaler (1985): with
// V_H(y) = -sum_{h=1}^H rho(h / (H + 1)) sin(2 pi h y) / (pi h) and the Fejer
// kernel F_H(y) = sum_{|h| <= H} (1 - |h| / (H + 1)) e(h y),
// |psi(y) - V_H(y)| <= F_H(y) / (2H + 2), psi(y) = y - floor(y) - 1/2 (0 at
// the integers). For an arc [al, be] of R/Z,
// I(y) = be - al + psi(al - y) - psi(be - y) is 1 inside, 0 outside, 1/2 at
// the ends, and S+- = be - al + V(al - y) - V(be - y) +- (F(al - y) + F(be -
// y)) / (2H + 2) satisfy S- <= I <= S+.
inline double vaaler_rho(double x) { return kPi * x * (1 - x) / std::tan(kPi * x) + x; }

// coefficient m >= 1 of S+ (plus = true) or S- for the arc [al, be]
inline cplx vaaler_coef(int m, int H, double al, double be, bool plus) {
  const double rho = vaaler_rho((double)m / (H + 1));
  const cplx vneg = cplx(0, -rho / (2 * kPi * m));  // coefficient of e(-m y) in V: conj(i rho / (2 pi m))
  const cplx ea = std::exp(cplx(0, -2 * kPi * m * al)), eb = std::exp(cplx(0, -2 * kPi * m * be));
  const double fej = (1 - (double)m / (H + 1)) / (2.0 * H + 2);
  return vneg * (ea - eb) + (plus ? 1.0 : -1.0) * fej * (ea + eb);
}

// Bound of E[S(X) 1_G] from chi_0 .. chi_H (errors che): an upper bound for
// S = S+ (plus), a lower bound for S = S-, for the arc [al, be]. P(G) is in
// [1 - eps, 1].
inline double vaaler_mean(const std::vector<cplx>& chi, const std::vector<double>& che, int H, double al, double be,
                          bool plus, double eps) {
  const double s0 = be - al + (plus ? 1.0 : -1.0) / (H + 1);
  double v = s0 * (plus == (s0 >= 0) ? 1.0 : 1 - eps), err = 0;
  for (int q = 1; q <= H; ++q) {
    const cplx sq = vaaler_coef(q, H, al, be, plus);
    v += 2 * (sq * chi[q]).real();
    // the error of the computed coefficient: the angles 2 pi q al and 2 pi q be
    // (|error| <= 8u (2 pi q (|al| + |be|) + 4)), rho and the Fejer weight;
    // |chi_q| <= 1 + che[q]
    const double ecoef = 8 * kU * (2 * kPi * q * (std::fabs(al) + std::fabs(be)) + 4) *
                             (1 / (kPi * q) + 1.0 / (H + 1)) + 8 * kU * std::abs(sq);
    err += 2 * std::abs(sq) * che[q] + 2 * ecoef * (1 + che[q]);
  }
  err = err * 1.01 + gam(4.0 * H + 8) * (std::fabs(v) + 1);
  return plus ? v + err : v - err;
}

// ---------------------------------------------------------------- the two bounds
struct Options {
  long long nmax = 1LL << 25;  // largest lattice (memory 32 n bytes: 1 GB)
  int hmax = 4096;             // largest degree H of the polynomials
  double rel_goal = 0.02;      // stop when p_upper - p_lower <= rel_goal p_upper
  double fourier_min = 1e-5;   // no Fourier method when Young's bound is below this: its interval is too wide there
};

struct Bounds {
  double lo = 0, hi = 1;
  std::string how_lo = "none", how_hi = "none";  // the bound that gave each side
  void set_hi(double v, const char* how) {
    if (v < hi) { hi = v; how_hi = how; }
  }
  void set_lo(double v, const char* how) {
    if (v > lo) { lo = v; how_lo = how; }
  }
  bool tight(double rel) const { return hi - lo <= rel * hi; }
  std::string how() const { return "lower: " + how_lo + "; upper: " + how_hi; }
};

inline double depth(const Prob& P, double target) {  // window depth for eps_G about 1e-3 target
  const double cells = (double)P.r * P.c;
  return std::max(8.0, std::min(60.0, std::log(cells / (1e-3 * std::max(target, 1e-300))) + 1));
}

// Young's bound for the windows G: p_upper, or p_lower (lower = true). Each
// s gives a valid bound; the best one is kept in b.
inline void young_side(const Prob& P, const Grid& G, Tilt& t, Bounds& b, bool lower) {
  auto f = [&](double s) {
    const double z = lower ? -s : s;
    fit_tilt(P, G, z, t);
    const double v = young_log(P, G, t, z) - z * P.lim + s * P.margin;
    const double e = std::min(1.0, G.eps + std::exp(std::min(0.0, v)));
    if (lower) b.set_lo(1 - e, "young"); else b.set_hi(e, "young");
    return v;
  };
  minimize1(f, 1e-4, lower ? 8.0 : (P.chisq ? 0.5 : 1.0), 14, 18);
}

// Young's bound: deep windows, then windows for the size of the bound found.
// Stops at P.deadline and keeps the bounds found before.
inline void young_bounds(const Prob& P, Bounds& b) {
  try {
    Tilt t;
    const Grid G = make_windows(P, 40);
    for (bool lower : {false, true}) young_side(P, G, t, b, lower);
    const double du = depth(P, b.hi), dl = depth(P, 1 - b.lo);
    if (du < 38) young_side(P, make_windows(P, du), t, b, false);
    if (dl < 38) young_side(P, make_windows(P, dl), t, b, true);
  } catch (const Stop&) {
  }
}

// Windows, tilt and lattice of the Fourier method.
struct Plan {
  bool ok = false;         // the method can be used
  bool too_large = false;  // no lattice has at most nmax points
  double goal = 0;         // about the size of min(p, 1 - p)
  double seconds = 0;      // estimated time of one lattice sum
  Grid G;
  Tilt t;
  Lattice L;
};
constexpr double kOpSeconds = 1e-9;  // time per operation of Lattice::cost (measured: 0.5e-9 to 1e-9)

// Chooses the lattice for a method that runs for `seconds`. A small lattice
// is fast but has a large aliased mass delta. The error of the bounds is
// about 2 delta + goal / H, with H the number of sums in this time: the
// lattice with the smallest error is taken.
inline Plan fourier_plan(const Prob& P, const Bounds& b, const Options& opt, double seconds) {
  Plan F;
  if (b.hi < opt.fourier_min || b.tight(opt.rel_goal)) return F;
  F.goal = std::max(1e-12, std::min(b.hi, 1 - b.lo));
  try {
    F.G = make_windows(P, depth(P, 0.1 * F.goal));
    fit_tilt(P, F.G, 0.0, F.t);
    double best = kInf;
    for (double delta : {1e-5, 1e-4, 1e-3, 1e-2, 5e-2}) {
      Lattice T;
      if (!plan_best(P, F.G, F.t, delta, opt.nmax, T)) continue;
      const double H = std::min((double)opt.hmax, seconds / (kOpSeconds * T.cost));
      const double err = 2 * delta + F.goal / (H + 1);
      if (err < best) { best = err; F.L = std::move(T); F.ok = true; }
    }
  } catch (const Stop&) {
    F.ok = false;
    return F;
  }
  F.too_large = !F.ok;
  if (F.ok) F.seconds = kOpSeconds * F.L.cost;
  return F;
}

// The Fourier method. The bounds of degree H = m are computed after the
// frequency m = 1, 2, .., 16, then each time that m has increased by 1/16. The
// best ones are kept in b, so a stop at P.deadline gives valid bounds.
inline void fourier_run(const Prob& P, Plan& F, const Options& opt, Bounds& b) {
  const Grid& G = F.G;
  Lattice& L = F.L;
  const View V{&P, L.rows};
  auto t0 = Clock::now();
  // z = 0: the norms of the kernels, and the aliased mass (the sum at the
  // points that are not the totals, for the moduli)
  Norms A;
  const Factors F0 = char_factors(P, G, F.t, 0.0, V);
  const LatVal r0 = lattice_conv(L, G, F0, A, true);
  double ew = 0;
  const double lw0 = log_w0(P, F.t, &ew);
  const double scale = std::exp(F0.shift - lw0);
  const double scale_err = ew + F0.shift_err + 4 * kU * (std::fabs(F0.shift) + std::fabs(lw0)) + 1e-14;  // log error
  const double alias = std::max(0.0, scale * std::exp(scale_err) * (r0.val.real() + r0.err) - (1 - G.eps));
  auto dt = Clock::now() - t0;  // time of one lattice sum

  // The period. The phases use the computed cell values, so these tails are
  // those of the computed T (no margin). Tmin: the smallest T on G.
  double Tmin = 0;
  for (int i = 0; i < P.r; ++i)
    for (int j = 0; j < P.c; ++j) {
      const Win& w = G.at(i, j);
      double m = kInf;
      for (int x = w.lo; x <= w.hi; ++x) m = std::min(m, P.G(i, j, x));
      Tmin += m;
    }
  Tmin -= gam(2.0 * P.r * P.c) * std::fabs(Tmin) + 1e-300;
  if (P.lim - P.margin <= Tmin) {  // all the tables of G are in the tail
    b.set_lo(1 - G.eps, "fourier");
    return;
  }
  // Young's bound of P(sg T >= a, G) is dw at a = (log E - log dw) / s, with E
  // the bound of E[e^{sg s T} 1_G]. cut: (s, a) for the smallest a found.
  const double dw = 1e-4 * F.goal;
  Tilt tw;
  auto log_mgf = [&](double z) { fit_tilt(P, G, z, tw); return young_log(P, G, tw, z); };
  auto cut = [&](int sg) {
    return minimize1([&](double s) { return (log_mgf(sg * s) - std::log(dw)) / s; }, 1e-3,
                     sg < 0 ? 8.0 : (P.chisq ? 0.5 : 1.0), 10, 12);
  };
  auto mass = [&](int sg, double s, double a) { return std::exp(std::min(0.0, log_mgf(sg * s) - s * a)); };
  double T0 = Tmin, wrap = 0;  // wrap: bound of P(T outside [T0, T0 + per), G)
  const auto lo = cut(-1), hi = cut(+1);
  if (-lo.second > Tmin) {
    T0 = std::min(-lo.second, P.lim - P.margin - 1e-9 * (std::fabs(P.lim) + 1));
    wrap = mass(-1, lo.first, -T0);
  }
  const double per = std::max(hi.second - T0, (P.lim - T0) * 1.05 + 1e-9);
  wrap += mass(+1, hi.first, T0 + per - P.margin);

  // in units of the period, T >= lim is the arc [al, 1)
  const double da = 1e-12;
  const double alp = (P.lim - P.margin - T0) / per - da, alm = (P.lim + P.margin - T0) / per + da;
  std::vector<cplx> chi(1, cplx(1, 0));
  std::vector<double> che(1, 0.0);
  for (int m = 1, next = 1; m <= opt.hmax && !b.tight(opt.rel_goal); ++m) {
    t0 = Clock::now();
    if (P.has_deadline && t0 + dt > P.deadline) return;  // no time for one more sum
    const double w = 2 * kPi / per * m;
    const Factors Fm = char_factors(P, G, F.t, w, V);
    const LatVal r = lattice_conv(L, G, Fm, A, false);
    // chi_m = e^{i w (sum g(lo) - T0)} e^{shift - lw0} val
    const double ph = Fm.phase - w * T0;
    const cplx cv = scale * r.val * cplx(std::cos(ph), std::sin(ph));
    const double phe = Fm.phase_err + gam(3) * std::fabs(w * T0) + gam(2) * std::fabs(ph) + 4 * kU;
    chi.push_back(cv);
    che.push_back(scale * std::exp(scale_err) * r.err + alias + std::abs(cv) * (std::expm1(scale_err) + phe) + 1e-15);
    dt = Clock::now() - t0;
    if (m < next) continue;
    next = m + 1 + m / 16;
    b.set_hi(std::min(1.0, vaaler_mean(chi, che, m, alp, 1.0, true, G.eps) + wrap + G.eps), "fourier");
    b.set_lo(std::max(0.0, vaaler_mean(chi, che, m, alm, 1.0 - da, false, G.eps) - wrap), "fourier");
    RXCB_LOG("H=%d n=%lld T0=%.4g period=%.4g aliased=%.3g outside=%.3g bounds [%.6g, %.6g]\n", m, L.n, T0, per, alias,
             wrap, b.lo, b.hi);
  }
}
inline void fourier_bounds(const Prob& P, Plan& F, const Options& opt, Bounds& b) {
  try {
    fourier_run(P, F, opt, b);
  } catch (const Stop&) {
  }
}

// The two bounds without an exact search (for the tests and the tools).
inline Bounds tail_bounds(const Prob& P, const Options& opt = Options()) {
  Bounds b;
  young_bounds(P, b);
  const double left = P.has_deadline ? std::chrono::duration<double>(P.deadline - Clock::now()).count() : kInf;
  Plan F = fourier_plan(P, b, opt, std::max(0.0, left));
  if (F.ok) fourier_bounds(P, F, opt, b);
  return b;
}

}  // namespace detail_rxcb
}  // namespace exactcounts
