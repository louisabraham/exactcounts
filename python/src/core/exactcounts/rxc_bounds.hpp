// Certified bounds of the p-value of an r x c table from the conditional law
// of the statistic given both margins. Header-only, C++17. Used by table_rxc
// (rxc.hpp) when the exact search stops; experiments/bounds/README.md has
// the proofs.
//
// The statistic is T = sum_ij g_ij(x_ij) (Pearson X^2 or sum log x_ij!) and
// p = P(T >= lim | margins). The methods:
//
// 1. Windows. A cell x_ij has a hypergeometric law; G is the set of tables
//    with each cell in a window [l_ij, h_ij]. eps_G >= P(x not in G) is the
//    sum of the masses outside the windows (geometric bounds: the law is
//    log-concave).
// 2. Weights. With phi_ij(x) = exp(theta_ij x + z g_ij(x)) / x! (theta_ij =
//    a_i + b_j for any real a, b; z real or complex), W(z) = sum over the
//    tables of G with the margins of prod_ij phi_ij(x_ij). Then
//    E[e^{zT} 1_G] = W(z) / W0, W0 = e^{a.R + b.C} N! / (prod R_i! prod C_j!)
//    (closed form).
// 3. Hoelder. The lines of one direction ("units") are independent given
//    their totals, and W(s) is the convolution of the units at the other
//    margin. Young's inequality: W(s) <= prod_u ||U_u||_{p_u} with
//    sum_u (1 - 1/p_u) = 1; each norm is a 1-D convolution over the cells of
//    the unit. Chernoff: p <= eps_G + e^{-s (lim - margin)} W(s) / W0 and
//    1 - p <= eps_G + e^{s (lim + margin)} W(-s) / W0 (s > 0).
// 4. Lattice. The convolution of the units on the lattice of the partial
//    sums of the other direction (one coordinate dropped: it follows from
//    the totals), periodized with periods M (powers of 2), by FFT. The
//    periodized value is the sum of W over the points congruent to the
//    margin: for real s every term is >= 0, so it is an upper bound of W(s).
//    The rounding error of the FFT has the bound of Higham (2002, Thm 24.2).
// 5. Fourier. chi_m = E[e^{2 pi i m (T - T0) / P} 1_G] from the lattice with
//    complex weights; the aliased terms are bounded by those of z = 0
//    (computed, and W(0) restricted to G is >= W0 (1 - eps_G)). The
//    trigonometric polynomials of Vaaler (1985) above and below the
//    indicator of the arc {T >= lim} (degree H) give two-sided bounds, with
//    Chernoff bounds of T >= T0 + P and T < T0.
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
  double B = 0;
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
  G.r = P.r; G.c = P.c; G.B = B;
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
  double logZ = 0, mean = 0, var = 0;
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
  m.logZ = mx + std::log(S0);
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

// ---------------------------------------------------------------- Hoelder bound
// Hoelder weights q_u = 1 - 1/p_u: q_u = 1 - kappa / T_u on the k largest
// units (k >= 2, kappa = (k - 1) / sum 1/T_u, largest k with all q_u > 0),
// 0 on the others (the optimum for Gaussian units with covariances
// proportional to T_u). sum q_u = 1.
inline std::vector<double> holder_q(const std::vector<double>& T) {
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

// log of an upper bound of E[e^{sT} 1_G | margins] by Hoelder over the
// units of View V (rows or columns)
inline double holder_log(const Prob& P, const Grid& G, const Tilt& t, double s, bool rows) {
  const View V{&P, rows};
  const int U = V.U(), K = V.K();
  std::vector<double> T(U);
  for (int u = 0; u < U; ++u) T[u] = V.TU(u);
  const std::vector<double> q = holder_q(T);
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

// both orientations
inline double holder_log2(const Prob& P, const Grid& G, const Tilt& t, double s) {
  return std::min(holder_log(P, G, t, s, true), holder_log(P, G, t, s, false));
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
  void run(cplx* a, std::vector<cplx>& /*buf*/, const Prob* P) const {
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
  std::vector<cplx> acc, ker, buf;
  std::vector<std::vector<cplx>> phase;  // phase[d][y] = exp(2 pi i y tgt_d / M_d)

  // Plan for the variances var[k] of the coordinate sums. The periods
  // (powers of 2) are doubled, the one with the largest term first, until
  // the estimated aliased mass sum_k 2 exp(-M_k^2 / (2 var_k)) (Gaussian
  // law: the images are M_k away) is <= delta, or M_k exceeds the range of
  // coordinate k (then no image). false if n > nmax. The aliasing is not
  // assumed in the bounds (it is >= 0, or bounded with z = 0).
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
    for (int m : M) n *= m;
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
    if (n > nmax) return false;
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
// margin is e^{lscale} (val +- err)
struct LatVal {
  cplx val;
  double err = 0, lscale = 0;
};

// Lattice convolution of the units with the cell factors
// exp(theta x - lf[x] - shift_ij) * h_ij(x), where |h_ij(x)| = exp(s g(x))
// (real s) or exp(i w g(x)) times a constant phase. absA[u], absN2[u]: L1 and
// L2 norms (upper bounds) of the kernels of the moduli (for real s: the
// kernels themselves, computed here); relin[u]: bound of the relative
// error of each term of unit u from its inputs.
struct Factors {
  std::vector<std::vector<std::vector<cplx>>> f;  // f[u][k][x - lo]
  std::vector<double> shift;                      // per unit: sum of the cell shifts
  std::vector<double> relin;                      // per unit
};

inline LatVal lattice_conv(Lattice& L, const Grid& G, const Factors& F, std::vector<double>& absA,
                           std::vector<double>& absN2, bool compute_abs) {
  const int U = L.U;
  const double sqn = std::sqrt((double)L.n);
  L.acc.assign((size_t)L.n, cplx(1, 0));
  std::vector<double> dU(U), B(U);
  if (compute_abs) { absA.assign(U, 0); absN2.assign(U, 0); }
  const double efft = L.fft.relerr();
  double lscale = 0;
#ifdef RXCB_TRACE
  double tb = 0, tf = 0, tp = 0;
  auto now = [] { return Clock::now(); };
  auto el = [](Clock::time_point a) { return std::chrono::duration<double>(Clock::now() - a).count(); };
#endif
  for (int u = 0; u < U; ++u) {
    double mterms = 1;
#ifdef RXCB_TRACE
    auto t0 = now();
#endif
    L.build(G, u, F.f[u], mterms);
#ifdef RXCB_TRACE
    tb += el(t0);
#endif
    // K + 1 complex products per term (each <= sqrt(2) gam(2)), then sums of mterms terms
    const double gb = (1 + F.relin[u]) * (1 + gam(3.0 * L.K + 6)) * (1 + gam(mterms + 2)) - 1;
    double s1 = 0, s2 = 0;
    for (const cplx& v : L.ker) { const double a = std::abs(v); s1 += a; s2 += a * a; }
    const double n2c = std::sqrt(s2) * (1 + gam((double)L.n + 4));  // ||computed kernel||_2, rounded up
    if (compute_abs) {  // real kernels >= 0: the modulus kernel is the kernel, up to gb
      absA[u] = s1 * (1 + gam((double)L.n + 2)) * (1 + 2 * gb);
      absN2[u] = n2c * (1 + 2 * gb);
    }
    dU[u] = gb * absN2[u] + efft * n2c;
    B[u] = absA[u] + sqn * dU[u];
#ifdef RXCB_TRACE
    t0 = now();
#endif
    L.fft.run(L.ker.data(), L.buf, L.P);
#ifdef RXCB_TRACE
    tf += el(t0);
    t0 = now();
#endif
    for (long long q = 0; q < L.n; ++q) L.acc[q] = cmul(L.acc[q], L.ker[q]);
#ifdef RXCB_TRACE
    tp += el(t0);
#endif
    lscale += F.shift[u];
  }
  double sabs = 0;
#ifdef RXCB_TRACE
  auto t1 = now();
#endif
  const cplx v = L.dot(sabs);
#ifdef RXCB_TRACE
  RXCB_LOG("  times: build %.3f fft %.3f prod %.3f dot %.3f\n", tb, tf, tp, el(t1));
#endif
  RXCB_LOG("  lattice_conv: n=%lld U=%d D=%d work=%lld\n", L.n, U, L.D, L.P->work);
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
  LatVal r;
  r.val = v;
  r.err = (eprod + esum) * 1.01 + 1e-300;
  r.lscale = lscale;
  return r;
}

// cell factors for real s (h = e^{s g}) with a tilt; shift: max of the log
// factor on the window
inline Factors real_factors(const Prob& P, const Grid& G, const Tilt& t, double s, const View& V) {
  Factors F;
  const int U = V.U(), K = V.K();
  F.f.assign(U, std::vector<std::vector<cplx>>(K));
  F.shift.assign(U, 0); F.relin.assign(U, 0);
  for (int u = 0; u < U; ++u) {
    double elog = 0;
    for (int k = 0; k < K; ++k) {
      const int i = V.ci(u, k), j = V.cj(u, k);
      const Win& w = G.at(i, j);
      const double th = t.a[i] + t.b[j];
      double m = -kInf, emax = 0;
      std::vector<double> lv(w.hi - w.lo + 1);
      for (int x = w.lo; x <= w.hi; ++x) {
        const double gx = P.G(i, j, x), l = P.L(x);
        lv[x - w.lo] = th * x + s * gx - l;
        m = std::max(m, lv[x - w.lo]);
        emax = std::max(emax, std::fabs(th * x) + std::fabs(s * gx) + l);
      }
      auto& fk = F.f[u][k];
      fk.resize(lv.size());
      for (size_t x = 0; x < lv.size(); ++x) fk[x] = cplx(std::exp(lv[x] - m), 0);
      F.shift[u] += m;
      elog += (4 * kU + gam(6)) * emax * 1.01 + 2 * kU * (std::fabs(m) + 1);
    }
    F.relin[u] = std::expm1(elog) + 2 * kU * K;
  }
  return F;
}

// cell factors of the characteristic function at frequency w (shift and
// tilt of s = 0): exp(theta x - lf[x] - m) e^{i w (g(x) - g(lo))}; the
// constant phase e^{i w sum g(lo)} goes to cphase
inline Factors char_factors(const Prob& P, const Grid& G, const Tilt& t, double w, const View& V, double& cphase,
                            double& cphase_err) {
  Factors F;
  const int U = V.U(), K = V.K();
  F.f.assign(U, std::vector<std::vector<cplx>>(K));
  F.shift.assign(U, 0); F.relin.assign(U, 0);
  cphase = 0; cphase_err = 0;
  for (int u = 0; u < U; ++u) {
    double elog = 0, eph = 0;
    for (int k = 0; k < K; ++k) {
      const int i = V.ci(u, k), j = V.cj(u, k);
      const Win& wn = G.at(i, j);
      const double th = t.a[i] + t.b[j];
      const double g0 = P.G(i, j, wn.lo);
      double m = -kInf, emax = 0, amax = 0;
      std::vector<double> lv(wn.hi - wn.lo + 1);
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
      F.shift[u] += m;
      cphase += w * g0;
      cphase_err += gam(2) * std::fabs(w * g0) + kU * std::fabs(cphase);
      elog += (4 * kU + gam(4)) * emax * 1.01 + 2 * kU * (std::fabs(m) + 1);
      eph += gam(3) * amax + 2 * kU;  // the angle (two roundings, and those of g) and cos, sin
    }
    F.relin[u] = std::expm1(elog) + eph * 1.01 + 2 * kU * K;
  }
  return F;
}

// variances of the coordinate sums (other direction of V): each unit is a
// vector of independent cells conditioned on its total; its covariance is
// about diag(v) - v v' / sum(v) (Gaussian approximation), v = the variances
// of the tilted cell laws. Used only to choose the periods.
inline std::vector<double> coord_var(const Prob& P, const Grid& G, const Tilt& t, double s, const View& V) {
  std::vector<double> var(V.K(), 0.0), v(V.K());
  for (int u = 0; u < V.U(); ++u) {
    double sv = 0;
    for (int k = 0; k < V.K(); ++k) {
      const int i = V.ci(u, k), j = V.cj(u, k);
      v[k] = cell_mom(P, i, j, G.at(i, j), t.a[i] + t.b[j], s).var;
      sv += v[k];
    }
    for (int k = 0; k < V.K(); ++k) var[k] += sv > 0 ? v[k] - v[k] * v[k] / sv : 0.0;
  }
  return var;
}

// Lattice cost of a view: n of the plan and the number of kernel terms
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

// Choose the view and plan with the smallest cost (n log n per unit plus the
// kernel terms) for the aliasing goal delta
inline bool plan_best(const Prob& P, const Grid& G, const Tilt& t, double s, double delta, long long nmax,
                      Lattice& L) {
  double best = kInf;
  bool ok = false;
  for (int o = 0; o < 2; ++o) {
    const View V{&P, o == 0};
    const std::vector<double> var = coord_var(P, G, t, s, V);
    Lattice T;
    if (!T.plan(P, G, o == 0, var, delta, nmax)) continue;
    const double cost = (double)T.U * T.n * (std::log2((double)T.n) + 4) + box_terms(G, V, T.kdep);
    if (cost < best) { best = cost; L = std::move(T); ok = true; }
  }
  return ok;
}

// log of an upper bound of E[e^{sT} 1_G] from the lattice (real s)
inline double lattice_log_mgf(const Prob& P, const Grid& G, Lattice& L, const Tilt& t, double s) {
  const View V{&P, L.rows};
  const Factors F = real_factors(P, G, t, s, V);
  std::vector<double> A, N2;
  const LatVal r = lattice_conv(L, G, F, A, N2, true);
  const double up = r.val.real() + r.err;
  if (!(up > 0)) return -kInf;
  double ew = 0;
  const double lw0 = log_w0(P, t, &ew);
  return r.lscale + std::log(up) - lw0 + ew + 4 * kU * (std::fabs(r.lscale) + std::fabs(lw0)) + 1e-14;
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


// ---------------------------------------------------------------- driver
struct Options {
  long long nmax = 1LL << 25;  // largest lattice (complex values; memory 32 n bytes: 1 GB)
  int hmax = 4096;             // largest degree of the Vaaler polynomials
  bool lattice = true, fourier = true;
  double rel_goal = 0.02;      // stop when p_upper - p_lower <= rel_goal * p_upper
  double fourier_min = 1e-5;   // no Fourier method below this p_upper (its smoothing is too wide)
};
struct Bounds {
  double lo = 0, hi = 1;
  std::string how;  // the methods that gave the bounds
  long long work = 0;
};

namespace detail_drv {
struct State {
  Bounds res;
  std::string how_lo, how_hi;
  Tilt t;           // last tilt (warm start)
  double su = 0.1;  // s of the best upper Chernoff bound
  double sl = 0.1;  // s of the best lower one
  void set_hi(double v, const char* how) {
    if (v < res.hi) { res.hi = v; how_hi = how; }
  }
  void set_lo(double v, const char* how) {
    if (v > res.lo) { res.lo = v; how_lo = how; }
  }
  bool tight(double rel) const { return res.hi - res.lo <= rel * res.hi; }
};

inline double depth(const Prob& P, double target) {  // window depth for eps_G about 1e-3 target
  const double cells = (double)P.r * P.c;
  return std::max(8.0, std::min(60.0, std::log(cells / (1e-3 * std::max(target, 1e-300))) + 1));
}

// Chernoff with Hoelder for one grid: bound of p, or of 1 - p (lower =
// true); s* in sbest. Each value found is kept in st at once.
inline void holder_chernoff(const Prob& P, const Grid& G, State& st, bool lower) {
  const double smax = lower ? 8.0 : (P.chisq ? 0.5 : 1.0);
  auto f = [&](double s) {
    const double sz = lower ? -s : s;
    fit_tilt(P, G, sz, st.t);
    const double lm = holder_log2(P, G, st.t, sz);
    const double v = lower ? lm + s * (P.lim + P.margin) : lm - s * (P.lim - P.margin);
    const double b = std::min(1.0, G.eps + std::exp(std::min(0.0, v)));
    if (lower) { if (1 - b > st.res.lo) st.sl = s; st.set_lo(1 - b, "chernoff-hoelder"); }
    else { if (b < st.res.hi) st.su = s; st.set_hi(b, "chernoff-hoelder"); }
    return v;
  };
  minimize1(f, 1e-4, smax, 14, 18);
}

// Chernoff with the lattice: s0 (the Hoelder optimum), then steps of 8 %
// while the bound decreases
inline void lattice_chernoff(const Prob& P, const Options& opt, State& st, bool lower) {
  const double s0 = lower ? st.sl : st.su;
  const Grid G = make_windows(P, depth(P, lower ? 1 - st.res.lo : st.res.hi));
  Lattice L;
  Tilt tt = st.t;
  const double sz0 = lower ? -s0 : s0;
  fit_tilt(P, G, sz0 * 1.08, tt);
  if (!plan_best(P, G, tt, sz0 * 1.08, 0.02, opt.nmax, L)) return;
  RXCB_LOG("lattice chernoff (%s): rows=%d kdep=%d n=%lld B=%.1f\n", lower ? "lower" : "upper", (int)L.rows, L.kdep,
           L.n, G.B);
  auto f = [&](double s) {
    const double sz = lower ? -s : s;
    fit_tilt(P, G, sz, tt);
    const double lm = lattice_log_mgf(P, G, L, tt, sz);
    const double v = lower ? lm + s * (P.lim + P.margin) : lm - s * (P.lim - P.margin);
    const double b = std::min(1.0, G.eps + std::exp(std::min(0.0, v)));
    if (lower) st.set_lo(1 - b, "chernoff-lattice");
    else st.set_hi(b, "chernoff-lattice");
    return v;
  };
  double best = f(s0), sb = s0;
  const double smax = lower ? 8.0 : (P.chisq ? 0.5 : 1.0);
  for (double fac : {0.92, 1.08}) {
    double sc = sb * fac;
    for (int k = 0; k < 2 && sc < smax; ++k, sc *= fac) {
      const double v = f(sc);
      if (!(v < best)) break;
      best = v; sb = sc;
    }
    if (sb != s0) break;
  }
}

// Fourier method with the Vaaler polynomials (lattice at z = 0 and at the
// frequencies 2 pi m / per)
inline void fourier(const Prob& P, const Options& opt, State& st) {
  const double goal = std::max(1e-12, std::min(st.res.hi, 1 - st.res.lo));
  const Grid G = make_windows(P, depth(P, goal * 1e-1));
  Tilt t0;
  fit_tilt(P, G, 0.0, t0);
  // the plan: the smallest aliasing goal that fits nmax and leaves time for
  // about 9 lattice sums (else the smallest lattice that fits)
  Lattice L;
  bool planned = false;
  {
    const double left = P.has_deadline ? std::chrono::duration<double>(P.deadline - Clock::now()).count() : kInf;
    for (double delta : {1e-5, 1e-4, 1e-3, 3e-3}) {
      Lattice T;
      if (!plan_best(P, G, t0, 0.0, delta, opt.nmax, T)) continue;
      const double est = 9 * 1.5e-9 * T.U * (double)T.n * std::log2((double)T.n + 2);
      const bool fast = est <= left;
      if (!planned || fast || T.n < L.n) { L = std::move(T); planned = true; }
      if (fast) break;
    }
  }
  if (!planned) return;
  RXCB_LOG("fourier: rows=%d kdep=%d n=%lld B=%.1f eps=%.3g\n", (int)L.rows, L.kdep, L.n, G.B, G.eps);
  const View V{&P, L.rows};
  // z = 0: aliased value, norms of the modulus kernels, aliasing bound
  const Factors F0 = real_factors(P, G, t0, 0.0, V);
  std::vector<double> A, N2;
  const LatVal r0 = lattice_conv(L, G, F0, A, N2, true);
  double ew = 0;
  const double lw0 = log_w0(P, t0, &ew);
  const double scale = std::exp(r0.lscale - lw0);
  const double scale_err = ew + 4 * kU * (std::fabs(r0.lscale) + std::fabs(lw0)) + 1e-14;  // log error
  const double alias = std::max(0.0, scale * std::exp(scale_err) * (r0.val.real() + r0.err) - (1 - G.eps));
  // T0: the smallest T on G, or larger with P(T < T0, G) <= wlo (Chernoff of
  // the lower tail with Hoelder). The sums of the phases use the computed
  // cell values, so these tails are those of the computed T (no margin).
  double Tmin = 0;
  for (int i = 0; i < P.r; ++i)
    for (int j = 0; j < P.c; ++j) {
      const Win& w = G.at(i, j);
      double m = kInf;
      for (int x = w.lo; x <= w.hi; ++x) m = std::min(m, P.G(i, j, x));
      Tmin += m;
    }
  Tmin -= gam(2.0 * P.r * P.c) * std::fabs(Tmin) + 1e-300;
  const double dw = 1e-4 * goal;
  Tilt tw = st.t;
  const double smax = P.chisq ? 0.5 : 1.0;
  double T0 = Tmin, wlo = 0;
  {
    const auto r = minimize1([&](double s) {
                               fit_tilt(P, G, -s, tw);
                               return (holder_log2(P, G, tw, -s) - std::log(dw)) / s;  // = -(the threshold a)
                             },
                             1e-3, 8.0, 10, 12);
    const double a = -r.second;
    if (a > Tmin) {
      T0 = std::min(a, P.lim - P.margin - 1e-9 * (std::fabs(P.lim) + 1));
      fit_tilt(P, G, -r.first, tw);
      wlo = std::exp(std::min(0.0, r.first * T0 + holder_log2(P, G, tw, -r.first)));
      if (a > P.lim + P.margin)  // P(T < lim, G) <= P(T < a, G): the lower tail decides
        st.set_lo(std::max(0.0, 1 - G.eps - std::exp(std::min(0.0, r.first * a + holder_log2(P, G, tw, -r.first)))),
                  "fourier");
    }
  }
  if (P.lim - P.margin <= T0) {
    st.set_lo(1 - G.eps - wlo, "fourier");
    return;
  }
  const double Thi = minimize1([&](double s) {
                                 fit_tilt(P, G, s, tw);
                                 return (holder_log2(P, G, tw, s) - std::log(dw)) / s;
                               },
                               1e-3, smax, 10, 12).second;
  const double per = std::max(Thi - T0, (P.lim - T0) * 1.05 + 1e-9);
  // bound of P(T >= T0 + per, G) at this period
  const double wrap = std::exp(std::min(0.0, minimize1([&](double s) {
                                                  fit_tilt(P, G, s, tw);
                                                  return holder_log2(P, G, tw, s) - s * (T0 + per - P.margin);
                                                },
                                                1e-3, smax, 10, 12).second));
  // arcs in units of the period: T >= lim is the arc [al, 1)
  const double da = 1e-12;
  const double alp = (P.lim - P.margin - T0) / per - da, alm = (P.lim + P.margin - T0) / per + da;
  std::vector<cplx> chi(1, cplx(1, 0));
  std::vector<double> che(1, 0.0);
  const double w1 = 2 * kPi / per;
  for (int m = 1; m <= opt.hmax; ++m) {
    double cph = 0, cphe = 0;
    const double w = w1 * m;
    const Factors F = char_factors(P, G, t0, w, V, cph, cphe);
    const LatVal r = lattice_conv(L, G, F, A, N2, false);
    // chi_m = e^{i w (sum g(lo) - T0)} e^{lscale - lw0} val
    const double ph = cph - w * T0;
    const cplx cv = scale * r.val * cplx(std::cos(ph), std::sin(ph));
    const double phe = cphe + gam(3) * std::fabs(w * T0) + gam(2) * std::fabs(ph) + 4 * kU;
    const double e = scale * std::exp(scale_err) * r.err + alias + std::abs(cv) * (std::expm1(scale_err) + phe) + 1e-15;
    chi.push_back(cv);
    che.push_back(e);
    if ((m & (m - 1)) == 0 && m >= 4) {  // m a power of 2: bounds with H = m
      const int H = m;
      auto vsum = [&](double al, double be, bool plus) {
        const double s0 = be - al + (plus ? 1.0 : -1.0) / (H + 1);
        double v = s0 * ((plus == (s0 >= 0)) ? 1.0 : 1 - G.eps), err = 0;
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
        return std::make_pair(v, err * 1.01 + gam(4.0 * H + 8) * (std::fabs(v) + 1));
      };
      const auto up = vsum(alp, 1.0, true);
      const auto lo = vsum(alm, 1.0 - da, false);
      st.set_hi(std::min(1.0, up.first + up.second + wrap + wlo + G.eps), "fourier");
      st.set_lo(std::max(0.0, lo.first - lo.second - wrap - wlo), "fourier");
      RXCB_LOG("  H=%d T0=%.4g per=%.4g alias=%.3g wrap=%.3g+%.3g up=%.6g+%.3g lo=%.6g-%.3g -> [%.6g, %.6g]\n", H, T0, per, alias, wrap, wlo,
               up.first, up.second, lo.first, lo.second, st.res.lo, st.res.hi);
      if (st.tight(opt.rel_goal)) break;
    }
  }
}
}  // namespace detail_drv

// Certified bounds of p = P(T >= lim | margins). Stops at P.deadline (the
// bounds found so far are kept). Order: Chernoff with Hoelder (cheap), the
// Fourier method (for p_upper >= fourier_min), Chernoff with the lattice.
inline Bounds tail_bounds(const Prob& P, const Options& opt = Options()) {
  namespace dd = detail_drv;
  dd::State st;
  long long work = 0;
  auto phase = [&](double frac, auto&& body) {  // runs body with a deadline at frac of the time left
    Prob Q = P;
    Q.work = 0;
    if (P.has_deadline) {
      const auto now = Clock::now();
      if (now >= P.deadline) return false;
      Q.deadline = now + std::chrono::duration_cast<Clock::duration>((P.deadline - now) * frac);
    }
    try {
      body(Q);
    } catch (const Stop&) {
    }
    work += Q.work;
    return true;
  };
  phase(1.0, [&](const Prob& Q) {
    {
      const Grid G = make_windows(Q, 40);
      dd::holder_chernoff(Q, G, st, false);
      dd::holder_chernoff(Q, G, st, true);
    }
    const double Bu = dd::depth(Q, st.res.hi), Bl = dd::depth(Q, 1 - st.res.lo);
    if (Bu < 38) dd::holder_chernoff(Q, make_windows(Q, Bu), st, false);
    if (Bl < 38) dd::holder_chernoff(Q, make_windows(Q, Bl), st, true);
  });
  const bool want_fourier = opt.fourier && st.res.hi >= opt.fourier_min && !st.tight(opt.rel_goal);
  if (want_fourier) phase(opt.lattice ? 0.75 : 1.0, [&](const Prob& Q) { dd::fourier(Q, opt, st); });
  if (opt.lattice && !st.tight(opt.rel_goal)) {
    if (st.res.hi < 1) phase(st.res.lo > 0 ? 0.5 : 1.0, [&](const Prob& Q) { dd::lattice_chernoff(Q, opt, st, false); });
    if (st.res.lo > 0) phase(1.0, [&](const Prob& Q) { dd::lattice_chernoff(Q, opt, st, true); });
  }
  Bounds res = st.res;
  res.how = "lower: " + (st.how_lo.empty() ? std::string("none") : st.how_lo) + "; upper: " +
            (st.how_hi.empty() ? std::string("none") : st.how_hi);
  res.work = work;
  return res;
}

}  // namespace detail_rxcb
}  // namespace exactcounts
