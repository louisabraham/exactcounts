// Common result type of the exactcounts library (header-only, C++17).
#pragma once
#include <cstdint>
#include <string>

#include "control.hpp"

namespace exactcounts {

// Result of a test. For an exact method, p_lower == p_upper == pvalue.
// For a method that gives certified bounds, p_lower <= true p-value <=
// p_upper, exact = false, and pvalue == p_upper (a valid, conservative
// p-value).
//
// method: the algorithm, with the names of the paper: "bypass" (last-level
// bypass), "mitm" (meet in the middle), "dp" (dynamic programming over the
// cumulative counts, with exact lists or a grid), "fourier" (bounds of r x c
// tables), "chernoff" (a certified upper bound), "trivial" (p = 1 with no
// computation). Barnard's and Boschloo's tests use "bypass" for each value of
// the nuisance parameter.
// note: why the result is not exact ("time limit", "memory limit", ...), or
// details of the method; empty when there is nothing to say.
struct TestResult {
  double statistic = 0.0;
  double pvalue = 0.0;
  double p_lower = 0.0;
  double p_upper = 0.0;
  bool exact = true;
  std::int64_t work = 0;    // points, nodes or states visited (diagnostic)
  std::string method;       // short name of the algorithm used
  std::string note;         // reason of a stop, or details
};

inline TestResult exact_result(double stat, double p, std::int64_t work,
                               const std::string &method,
                               const std::string &note = "") {
  TestResult r;
  r.statistic = stat;
  r.pvalue = r.p_lower = r.p_upper = p;
  r.exact = true;
  r.work = work;
  r.method = method;
  r.note = note;
  return r;
}

inline TestResult bounds_result(double stat, double lo, double hi,
                                std::int64_t work, const std::string &method,
                                const std::string &note = "") {
  TestResult r;
  r.statistic = stat;
  r.p_lower = lo;
  r.p_upper = hi;
  r.pvalue = hi;
  r.exact = false;
  r.work = work;
  r.method = method;
  r.note = note;
  return r;
}

}  // namespace exactcounts
