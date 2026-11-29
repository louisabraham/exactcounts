// Tails of a count law, updated from one point to the next (header-only,
// C++17). Part of the library exactcounts.
//
// Y_m is the number of successes in m draws: binomial (multinomial.hpp) or
// hypergeometric (table2k.hpp). The tail methods of these files need
// P(Y_m <= a) and P(Y_m >= b) for a sequence of points (m, a) and (m, b)
// that moves by small steps. TailTracker keeps the last tail and changes it
// by one term per step, with these identities (h(m, y) = probability that
// draw m + 1 is a success when Y_m = y, P_m(y) = P(Y_m = y)):
//   P(Y_m <= a + 1)  = P(Y_m <= a) + P_m(a + 1)
//   P(Y_{m+1} <= a)  = P(Y_m <= a) - h(m, a) P_m(a)
//   P(Y_{m+1} >= b)  = P(Y_m >= b) + h(m, b - 1) P_m(b - 1)
// and the same identities read in the other direction. Some steps subtract a
// term. A bound of the rounding error is kept; when the bound is more than
// kRelTol of the tail, or when the step count is more than the cost of a new
// sum, the tail is summed again from its end (as the direct method does).
//
// Law interface: lo(m), hi(m) (support of Y_m), h(m, y),
// ry(m, y) = P_m(y + 1) / P_m(y), rm(m, y) = P_{m+1}(y) / P_m(y),
// lpmf(m, y) = log P_m(y).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>

namespace exactcounts {

// Method of the tails of the rows (multinomial, k <= 4) and of the pairs
// (2 x k tables, k <= 3). Internal option for the tests and benchmarks:
// Auto uses the rule of each file, Direct sums each tail again from its end,
// Update changes the last tail (TailTracker).
enum class TailMethod { Auto = 0, Direct = 1, Update = 2 };
inline TailMethod tail_method_option = TailMethod::Auto;

namespace detail_tails {

constexpr double kRelTol = 1e-13;  // largest relative error bound of a tail
constexpr double kEps = 1.1102230246251565e-16;

template <class Law>
struct TailTracker {
  Law law;
  bool upper = false;  // false: P(Y_m <= e); true: P(Y_m >= e)
  bool valid = false;  // (m, e, acc, pm) hold a tail
  int m = 0, e = 0;
  double acc = 0.0;    // the tail
  double pm = 0.0;     // P_m(e), on the same scale as acc
  double err = 0.0;    // bound of the absolute error of acc
  double drift = 0.0;  // bound of the relative error of pm against acc
  int64_t last_cost = 0;  // terms of the last sum from the end
  int64_t sums = 0, steps = 0;  // counts (diagnostic)

  void reset() { valid = false; }

  // lo(m) < e < hi(m): every term that a step reads is in the support.
  bool inside(int mm, int ee) const {
    return mm >= 0 && law.lo(mm) < ee && ee < law.hi(mm);
  }

  // The tail at (mm, ee), summed from its end outward by ratios of terms
  // until the rest is below 1e-17 of the sum (log-concave law: the ratios
  // decrease). The log is computed again every 128 terms (no drift).
  double sum_from_end(int mm, int ee, int64_t &work) {
    ++sums;
    const int lo = law.lo(mm), hi = law.hi(mm);
    const double p0 = std::exp(law.lpmf(mm, ee));
    double total = 0.0, part = 0.0, base = p0, t = 1.0;
    int64_t cnt = 0;
    int y = ee;
    for (;;) {
      part += t;
      ++cnt;
      const int next = upper ? y + 1 : y - 1;
      if (next < lo || next > hi)
        break;
      const double r = upper ? law.ry(mm, y) : 1.0 / law.ry(mm, next);
      if ((cnt & 127) == 0) {
        total += base * part;
        part = 0.0;
        base = std::exp(law.lpmf(mm, next));
        t = 1.0;
      } else {
        t *= r;
      }
      y = next;
      if (r < 1.0 && base * t * r < (1.0 - r) * (total + base * part) * 1e-17) {
        part += t;
        ++cnt;
        break;
      }
    }
    work += cnt;
    last_cost = cnt;
    const double s = total + base * part;
    valid = inside(mm, ee) && p0 > 0.0 && s > 0.0;
    m = mm;
    e = ee;
    acc = s;
    pm = p0;
    err = 4.0 * kEps * s;
    drift = 0.0;
    return s;
  }

  // acc += sign * t
  void add(double t, bool plus) {
    const double before = acc;
    acc = plus ? acc + t : acc - t;
    err += kEps * (before + t) + t * drift;
  }

  // One step toward (mm, ee); returns false if it leaves the inside.
  bool step(int mm, int ee) {
    const bool lower = !upper;
    int dm = 0, de = 0;
    // Do an adding step first when both coordinates move.
    if (mm != m && ee != e) {
      const bool add_m = lower ? mm < m : mm > m;
      if (add_m)
        dm = mm > m ? 1 : -1;
      else
        de = ee > e ? 1 : -1;
    } else if (mm != m) {
      dm = mm > m ? 1 : -1;
    } else {
      de = ee > e ? 1 : -1;
    }
    if (!inside(m + dm, e + de))
      return false;
    ++steps;
    drift += 4.0 * kEps;
    if (de == 1) {
      const double nx = pm * law.ry(m, e);
      if (lower)
        add(nx, true);
      else
        add(pm, false);
      pm = nx;
      ++e;
    } else if (de == -1) {
      const double pv = pm / law.ry(m, e - 1);
      if (lower)
        add(pm, false);
      else
        add(pv, true);
      pm = pv;
      --e;
    } else if (dm == 1) {
      if (lower) {
        add(law.h(m, e) * pm, false);
      } else {
        const double pb = pm / law.ry(m, e - 1);  // P_m(e - 1)
        add(law.h(m, e - 1) * pb, true);
      }
      pm *= law.rm(m, e);
      ++m;
    } else {
      const double pn = pm / law.rm(m - 1, e);  // P_{m-1}(e)
      if (lower) {
        add(law.h(m - 1, e) * pn, true);
      } else {
        const double pb = pn / law.ry(m - 1, e - 1);  // P_{m-1}(e - 1)
        add(law.h(m - 1, e - 1) * pb, false);
      }
      pm = pn;
      --m;
    }
    return acc > 0.0 && err <= kRelTol * acc;
  }

  // lower: P(Y_mm <= ee); upper: P(Y_mm >= ee).
  double get(int mm, int ee, int64_t &work) {
    const int lo = law.lo(mm), hi = law.hi(mm);
    if (!upper) {
      if (ee < lo)
        return 0.0;
      if (ee >= hi)
        return 1.0;
    } else {
      if (ee > hi)
        return 0.0;
      if (ee <= lo)
        return 1.0;
    }
    if (valid) {
      const int64_t dist = std::abs(mm - m) + std::abs(ee - e);
      if (dist <= last_cost + 8) {
        bool ok = true;
        while (ok && (m != mm || e != ee))
          ok = step(mm, ee);
        work += dist;
        if (ok)
          return acc;
      }
    }
    return sum_from_end(mm, ee, work);
  }
};

}  // namespace detail_tails
}  // namespace exactcounts
