// Common result type of the exactcounts library (header-only, C++17).
#pragma once
#include <cstdint>
#include <string>

namespace exactcounts {

// Result of a test. For an exact method, p_lower == p_upper == pvalue.
// For a method that gives certified bounds (CvM, Anderson-Darling, Watson),
// p_lower <= true p-value <= p_upper, and pvalue == p_upper (a valid,
// conservative p-value).
struct TestResult {
  double statistic = 0.0;
  double pvalue = 0.0;
  double p_lower = 0.0;
  double p_upper = 0.0;
  bool exact = true;
  std::int64_t work = 0;    // points, nodes or states visited (diagnostic)
  std::string method;       // short name of the algorithm used
};

inline TestResult exact_result(double stat, double p, std::int64_t work,
                               const std::string &method) {
  TestResult r;
  r.statistic = stat;
  r.pvalue = r.p_lower = r.p_upper = p;
  r.exact = true;
  r.work = work;
  r.method = method;
  return r;
}

inline TestResult bounds_result(double stat, double lo, double hi,
                                std::int64_t work, const std::string &method) {
  TestResult r;
  r.statistic = stat;
  r.p_lower = lo;
  r.p_upper = hi;
  r.pvalue = hi;
  r.exact = false;
  r.work = work;
  r.method = method;
  return r;
}

}  // namespace exactcounts
