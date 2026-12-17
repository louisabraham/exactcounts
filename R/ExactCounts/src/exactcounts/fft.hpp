// fft.hpp: a radix-2 FFT with a bound of its rounding error. Header-only, C++17.
// Used by the Fourier method of r x c tables (rxc_bounds.hpp) and by the FFT
// steps of binning (multinomial.hpp, ordered.hpp).
//
// Radix-2 Cooley-Tukey (decimation in time, bit reversal first). Weights
// w_k = exp(-2 pi i k / n) from cos and sin of an angle reduced to [0, pi/4]
// (error <= mu = 1e-15 assumed: 2.5u on the angle and one ulp of cos and
// sin). Higham (2002), Theorem 24.2: ||fl(F x) - F x||_2 <= t eta / (1 - t eta)
// ||F x||_2, t = log2 n, eta = mu + gam(4) (sqrt 2 + mu). F is the DFT with no
// scaling: ||F x||_2 = sqrt(n) ||x||_2.
//
// Copyright (c) 2026 Louis Abraham. MIT license.
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace exactcounts {
namespace detail_fft {

using cplx = std::complex<double>;

constexpr double kU = 1.1102230246251565e-16;  // unit roundoff 2^-53
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kMu = 1e-15;  // error of a weight (assumed)
inline double gam(double k) { return k * kU / (1 - k * kU); }
// complex product by the usual formula (no checks of infinities)
inline cplx cmul(cplx a, cplx b) {
  return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()};
}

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
  // (rows at a + q stride, st values each, with stride >= st: a block of
  // columns of a larger array)
  void run(cplx* a, long long st, long long stride = 0) const {
    if (stride == 0) stride = st;
    for (int k = 0; k < n; ++k)
      if (k < rev[k]) std::swap_ranges(a + (long long)k * stride, a + (long long)k * stride + st, a + (long long)rev[k] * stride);
    stages(a, st, stride);
  }
  // The same without the bit reversal: the rows must be in the order rev
  // (row k at position rev[k]). The operations are those of run.
  void stages(cplx* a, long long st, long long stride = 0) const {
    if (stride == 0) stride = st;
    double* d = reinterpret_cast<double*>(a);
    int len = 2;
    if (t % 2 == 1) {  // one stage alone, then the stages two by two
      stage(d, st, 2, stride);
      len = 4;
    }
    for (; len <= n; len <<= 2) stage2(d, st, len, stride);
  }
  // stage with blocks of len rows: rows i + j and i + j + len / 2, weight w_len^j
  void stage(double* d, long long st, int len, long long stride) const {
    const int half = len >> 1;
    const cplx* wl = sw.data() + (half - 1);
    for (int i = 0; i < n; i += len)
      for (int j = 0; j < half; ++j) {
        const double wr = wl[j].real(), wi = wl[j].imag();
        double* p = d + 2 * (long long)(i + j) * stride;
        double* q = d + 2 * (long long)(i + j + half) * stride;
        for (long long c = 0; c < 2 * st; c += 2) {
          const double vr = q[c] * wr - q[c + 1] * wi, vi = q[c] * wi + q[c + 1] * wr;
          const double ur = p[c], ui = p[c + 1];
          p[c] = ur + vr; p[c + 1] = ui + vi;
          q[c] = ur - vr; q[c + 1] = ui - vi;
        }
      }
  }
  // the stages len and 2 len in one pass over the rows (the same operations
  // as stage(len) then stage(2 len), so the same results)
  void stage2(double* d, long long st, int len, long long stride) const {
    if (2 * len > n) { stage(d, st, len, stride); return; }
    const int half = len >> 1;
    const cplx* w1 = sw.data() + (half - 1);  // stage len
    const cplx* w2 = sw.data() + (len - 1);   // stage 2 len
    for (int i = 0; i < n; i += 2 * len)
      for (int j = 0; j < half; ++j) {
        const double ar_ = w1[j].real(), ai_ = w1[j].imag();
        const double br_ = w2[j].real(), bi_ = w2[j].imag();
        const double cr_ = w2[j + half].real(), ci_ = w2[j + half].imag();
        double* pa = d + 2 * (long long)(i + j) * stride;
        double* pb = d + 2 * (long long)(i + j + half) * stride;
        double* pc = d + 2 * (long long)(i + j + len) * stride;
        double* pd = d + 2 * (long long)(i + j + len + half) * stride;
        for (long long c = 0; c < 2 * st; c += 2) {
          // stage len: (a, b) and (c, d) with w1[j]
          double vr = pb[c] * ar_ - pb[c + 1] * ai_, vi = pb[c] * ai_ + pb[c + 1] * ar_;
          const double a0r = pa[c] + vr, a0i = pa[c + 1] + vi;
          const double b0r = pa[c] - vr, b0i = pa[c + 1] - vi;
          vr = pd[c] * ar_ - pd[c + 1] * ai_; vi = pd[c] * ai_ + pd[c + 1] * ar_;
          const double c0r = pc[c] + vr, c0i = pc[c + 1] + vi;
          const double d0r = pc[c] - vr, d0i = pc[c + 1] - vi;
          // stage 2 len: (a, c) with w2[j], (b, d) with w2[j + half]
          vr = c0r * br_ - c0i * bi_; vi = c0r * bi_ + c0i * br_;
          pa[c] = a0r + vr; pa[c + 1] = a0i + vi;
          pc[c] = a0r - vr; pc[c + 1] = a0i - vi;
          vr = d0r * cr_ - d0i * ci_; vi = d0r * ci_ + d0i * cr_;
          pb[c] = b0r + vr; pb[c + 1] = b0i + vi;
          pd[c] = b0r - vr; pd[c + 1] = b0i - vi;
        }
      }
  }
  double relerr() const {  // Higham, Thm 24.2
    const double eta = kMu + gam(4) * (std::sqrt(2.0) + kMu);
    return t * eta / (1 - t * eta);
  }
};

}  // namespace detail_fft
}  // namespace exactcounts
