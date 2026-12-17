// The parts of the precise log-probabilities of Loader (2000), as in R's
// dbinom, for all the headers of exactcounts (header-only, C++17).
//
//   stirlerr(n) = log(n!) - log(sqrt(2 pi n) (n/e)^n), n >= 0 an integer;
//   bd0(x, m)   = x log(x / m) + m - x, without cancellation when x is near m;
//   hstir(n)    = log(n!) - n log n + n = log(2 pi n) / 2 + stirlerr(n), hstir(0) = 0;
//   log_factorial(n) = n log n - n + hstir(n).
//
// All terms are small, so a log-probability made of them has an absolute
// error of a few ulp. None needs a table: the cost of a value is O(1).
//
// Copyright (c) 2026 Louis Abraham. MIT license.
#pragma once

#include <cmath>
#include <limits>

namespace exactcounts {
namespace detail_lpmf {

inline double stirlerr(double n) {
  static constexpr double table[16] = {
      0.0, 0.08106146679532726, 0.0413406959554093, 0.02767792568499834,
      0.020790672103765093, 0.016644691189821193, 0.013876128823070748,
      0.01189670994589177, 0.010411265261972096, 0.009255462182712733,
      0.00833056343336287, 0.007573675487951841, 0.00694284010720953,
      0.006408994188004207, 0.0059513701127588475, 0.005554733551962801};
  if (n <= 15.0) {
    const int i = static_cast<int>(n);
    return i <= 0 ? 0.0 : table[i];
  }
  const double S0 = 1.0 / 12, S1 = 1.0 / 360, S2 = 1.0 / 1260,
               S3 = 1.0 / 1680, S4 = 1.0 / 1188;
  const double nn = n * n;
  if (n > 500) return (S0 - S1 / nn) / n;
  if (n > 80) return (S0 - (S1 - S2 / nn) / nn) / n;
  if (n > 35) return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
  return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
}

inline double bd0(double x, double np) {
  if (x == 0.0) return np;
  if (std::fabs(x - np) < 0.1 * (x + np)) {
    double v = (x - np) / (x + np);
    double s = (x - np) * v;
    if (std::fabs(s) < std::numeric_limits<double>::min()) return s;
    double ej = 2 * x * v;
    v = v * v;
    for (int j = 1; j < 1000; ++j) {
      ej *= v;
      const double s1 = s + ej / (2 * j + 1);
      if (s1 == s) return s1;
      s = s1;
    }
    return s;
  }
  return x * std::log(x / np) + np - x;
}

inline double hstir(double n) {
  return n > 0 ? 0.5 * std::log(6.283185307179586 * n) + stirlerr(n) : 0.0;
}

inline double log_factorial(double n) {
  return n > 0 ? n * std::log(n) - n + hstir(n) : 0.0;
}

}  // namespace detail_lpmf
}  // namespace exactcounts
