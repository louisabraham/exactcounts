// Tails of a count law, updated from one point to the next (header-only,
// C++17). Part of the library exactcounts.
//
// Y_m is the number of successes in m draws: binomial (multinomial.hpp) or
// hypergeometric (table2k.hpp, rxc.hpp). The tail methods of these files need
// P(Y_m <= a) and P(Y_m >= b) for a sequence of points (m, a) and (m, b)
// that moves by small steps. TailTracker keeps the last tail and changes it
// by one term per step, with these identities (h(m, y) = probability that
// draw m + 1 is a success when Y_m = y, P_m(y) = P(Y_m = y)):
//   P(Y_m <= a + 1)  = P(Y_m <= a) + P_m(a + 1)
//   P(Y_{m+1} <= a)  = P(Y_m <= a) - h(m, a) P_m(a)
//   P(Y_{m+1} >= b)  = P(Y_m >= b) + h(m, b - 1) P_m(b - 1)
// and the same identities read in the other direction. Some steps subtract a
// term, and the term P_m(y) follows from the last one by a ratio, so rounding
// errors add up. The numbers are therefore pairs of doubles (class DD, about
// 32 digits). A bound of the rounding error is kept; the tail is summed again
// from its end when the bound is more than kRelTol of the tail, which happens
// only after the tail has fallen by a factor of about 1e10 or more, or when
// the step count is more than the cost of a new sum (the turn of a loop).
// (With plain doubles, a new sum was necessary every 100 to 400 steps, and
// these sums dominated the time for large n.)
//
// Law interface: lo(m), hi(m) (support of Y_m), lpmf(m, y) = log P_m(y), and
// ratios as (numerator, a DD) / (denominator, a double): h(m, y),
// ry(m, y) = P_m(y + 1) / P_m(y), rm(m, y) = P_{m+1}(y) / P_m(y), and the
// inverses ryi = 1 / ry, rmi = 1 / rm. ratio_eps(): relative error of the
// numerators and denominators (0 when they are exact).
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

// ---- Pairs of doubles: the value is hi + lo, |lo| <= ulp(hi) / 2. The
// relative error of each operation below is at most kEpsDD, except for a sum
// of two numbers of opposite signs, where it is at most kEpsDD times the sum
// of their sizes. The operations are those of Dekker (1971) and of Joldes,
// Muller and Popescu (2017: at most 15 * 2^-106), except times(), with one
// division: at most 25 * 2^-106 (the largest error seen is 16.3 * 2^-106).
constexpr double kEpsDD = 4e-31;  // above 32 * 2^-106

struct DD {
  double hi = 0.0, lo = 0.0;
};
inline DD two_sum(double a, double b) {
  const double s = a + b, bb = s - a;
  return {s, (a - (s - bb)) + (b - bb)};
}
inline DD fast_two_sum(double a, double b) {  // |a| >= |b|
  const double s = a + b;
  return {s, b - (s - a)};
}
// a * b exactly. Without a fast FMA: the split of Dekker (no overflow here:
// the factors are below 1e16).
inline DD two_prod(double a, double b) {
  const double p = a * b;
#if defined(FP_FAST_FMA) || defined(__FMA__) || defined(__aarch64__) || defined(_M_ARM64)
  return {p, std::fma(a, b, -p)};
#else
  constexpr double kSplit = 134217729.0;  // 2^27 + 1
  const double ta = kSplit * a, tb = kSplit * b;
  const double ah = ta - (ta - a), al = a - ah;
  const double bh = tb - (tb - b), bl = b - bh;
  double e = ah * bh;
  e -= p;
  const double x1 = ah * bl, x2 = al * bh, x3 = al * bl;
  e += x1;
  e += x2;
  e += x3;
  return {p, e};
#endif
}
inline DD add(DD a, DD b) {
  DD s = two_sum(a.hi, b.hi);
  const DD t = two_sum(a.lo, b.lo);
  s = fast_two_sum(s.hi, s.lo + t.hi);
  return fast_two_sum(s.hi, s.lo + t.lo);
}
inline DD neg(DD a) { return {-a.hi, -a.lo}; }
inline DD mul(DD a, DD b) {
  const DD p = two_prod(a.hi, b.hi);
  const double c1 = a.hi * b.lo, c2 = a.lo * b.hi;
  return fast_two_sum(p.hi, p.lo + (c1 + c2));
}
inline DD mul(DD a, double b) {
  const DD p = two_prod(a.hi, b);
  const double c = a.lo * b;
  return fast_two_sum(p.hi, p.lo + c);
}
inline DD div(DD a, double b) {
  const double q = a.hi / b;
  const DD p = two_prod(q, b);
  const double d1 = a.hi - p.hi, d2 = d1 - p.lo;
  return fast_two_sum(q, (d2 + a.lo) / b);
}
inline DD div(DD a, DD b) {  // a / b, for the constants of a law
  const double q1 = a.hi / b.hi;
  const DD r1 = add(a, neg(mul(b, q1)));
  const double q2 = r1.hi / b.hi;
  const DD r2 = add(r1, neg(mul(b, q2)));
  return add(fast_two_sum(q1, q2), DD{r2.hi / b.hi, 0.0});
}

struct Ratio {  // num / den
  DD num;
  double den;
  double value() const { return num.hi / den; }
};
inline DD times(DD a, const Ratio &r) {  // a * num / den with one division
  const double inv = 1.0 / r.den;
  const DD p = two_prod(a.hi, r.num.hi);
  const double pl = p.lo + (a.hi * r.num.lo + a.lo * r.num.hi);
  const double q = p.hi * inv;
  const DD b = two_prod(q, r.den);
  return fast_two_sum(q, (((p.hi - b.hi) - b.lo) + pl) * inv);
}

// Below this value, the second double of a pair can lose digits: no update.
constexpr double kTinyDD = 1e-270;

template <class Law>
struct TailTracker {
  Law law;
  bool upper = false;  // false: P(Y_m <= e); true: P(Y_m >= e)
  bool valid = false;  // (m, e, acc, pm) hold a tail
  int m = 0, e = 0;
  DD acc;              // the tail
  DD pm;               // P_m(e), on the same scale as acc
  double err = 0.0;    // bound of the absolute error of acc, on this scale
  double drift = 0.0;  // bound of the relative error of pm, on this scale
  int64_t last_cost = 0;  // terms of the last sum from the end
  int64_t sums = 0, steps = 0;  // counts (diagnostic)

  void reset() { valid = false; }

  // lo(m) < e < hi(m): every term that a step reads is in the support.
  bool inside(int mm, int ee) const {
    return mm >= 0 && law.lo(mm) < ee && ee < law.hi(mm);
  }

  // The tail at (mm, ee), summed from its end outward by ratios of terms
  // until the rest is below kCut of the sum (log-concave law: the ratios
  // decrease). All the terms have the scale of P_mm(ee): the error of its
  // logarithm is one common factor, which the updates do not change.
  double sum_from_end(int mm, int ee, int64_t &work) {
    constexpr double kCut = 1e-30;
    ++sums;
    const int lo = law.lo(mm), hi = law.hi(mm);
    const double p0 = std::exp(law.lpmf(mm, ee));
    DD total{1.0, 0.0}, t{1.0, 0.0};
    double rest = 0.0, u = 0.0;  // terms below 1e-16 of the sum: one double is enough
    int64_t cnt = 1;
    for (int y = ee;;) {
      const int next = upper ? y + 1 : y - 1;
      if (next < lo || next > hi)
        break;
      const Ratio q = upper ? law.ry(mm, y) : law.ryi(mm, next);
      const double r = q.value();  // the ratios decrease: the rest is below (last term) r / (1 - r)
      if (u > 0.0) {
        if (r < 1.0 && u * r < (1.0 - r) * total.hi * kCut)
          break;
        u *= r;
        rest += u;
      } else {
        t = times(t, q);
        total = add(total, t);
        if (r < 1.0 && t.hi < 1e-16 * total.hi)
          u = t.hi;
      }
      ++cnt;
      y = next;
      if (u > 0.0 && u * r == 0.0)
        break;
    }
    total = add(total, DD{rest, 0.0});
    work += cnt;
    last_cost = cnt;
    m = mm;
    e = ee;
    acc = mul(total, p0);
    pm = DD{p0, 0.0};
    valid = inside(mm, ee) && p0 > kTinyDD;
    err = (kCut + (2.0 * kEpsDD + 2.0 * law.ratio_eps()) * static_cast<double>(cnt + 2)) * acc.hi +
          4.5e-16 * static_cast<double>(cnt) * rest * p0;  // the terms kept in one double
    drift = 0.0;
    return acc.hi;
  }

  // acc += sign * t
  void change(DD t, bool plus) {
    err += kEpsDD * (acc.hi + t.hi) + t.hi * drift;
    acc = add(acc, plus ? t : neg(t));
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
    drift += 8.0 * kEpsDD + 6.0 * law.ratio_eps();  // at most 3 ratios from the old pm to a term
    if (de == 1) {
      const DD nx = times(pm, law.ry(m, e));
      if (lower)
        change(nx, true);
      else
        change(pm, false);
      pm = nx;
      ++e;
    } else if (de == -1) {
      const DD pv = times(pm, law.ryi(m, e - 1));
      if (lower)
        change(pm, false);
      else
        change(pv, true);
      pm = pv;
      --e;
    } else if (dm == 1) {
      if (lower) {
        change(times(pm, law.h(m, e)), false);
      } else {
        const DD pb = times(pm, law.ryi(m, e - 1));  // P_m(e - 1)
        change(times(pb, law.h(m, e - 1)), true);
      }
      pm = times(pm, law.rm(m, e));
      ++m;
    } else {
      const DD pn = times(pm, law.rmi(m - 1, e));  // P_{m-1}(e)
      if (lower) {
        change(times(pn, law.h(m - 1, e)), true);
      } else {
        const DD pb = times(pn, law.ryi(m - 1, e - 1));  // P_{m-1}(e - 1)
        change(times(pb, law.h(m - 1, e - 1)), false);
      }
      pm = pn;
      --m;
    }
    return pm.hi > kTinyDD && acc.hi > 0.0 && err <= kRelTol * acc.hi;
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
          return acc.hi;
      }
    }
    return sum_from_end(mm, ee, work);
  }
};

// Hypergeometric law: Y_m = white balls in m draws from c0 white and c1 black
// balls. Lpmf: a function object (y, c0, c1, m) -> log P.
template <class Lpmf>
struct HypergeometricLaw {
  int c0 = 0, c1 = 0;
  Lpmf logp{};
  int lo(int m) const { return std::max(0, m - c1); }
  int hi(int m) const { return std::min(c0, m); }
  // Each product below has two factors with a sum of at most c0 + c1 + 2, so it
  // is an exact double for c0 + c1 < 1.8e8.
  double ratio_eps() const { return double(c0) + c1 < 1.8e8 ? 0.0 : 2.3e-16; }
  Ratio h(int m, int y) const { return {{double(c0 - y), 0.0}, double(c0) + c1 - m}; }
  Ratio ry(int m, int y) const { return {{double(c0 - y) * (m - y), 0.0}, (y + 1.0) * (double(c1) - m + y + 1)}; }
  Ratio ryi(int m, int y) const { return {{(y + 1.0) * (double(c1) - m + y + 1), 0.0}, double(c0 - y) * (m - y)}; }
  Ratio rm(int m, int y) const {
    return {{(double(c1) - m + y) * (m + 1.0), 0.0}, (m + 1.0 - y) * (double(c0) + c1 - m)};
  }
  Ratio rmi(int m, int y) const {
    return {{(m + 1.0 - y) * (double(c0) + c1 - m), 0.0}, (double(c1) - m + y) * (m + 1.0)};
  }
  double lpmf(int m, int y) const { return logp(y, c0, c1, m); }
};

}  // namespace detail_tails
}  // namespace exactcounts
