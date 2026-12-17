// Hooks for the tests and the benchmarks (nanobind): not part of the API of
// exactcounts, and they can change in any version.
//   set_tail_method   method of the tail sums ("auto", "direct", "update"),
//                     tail_update.hpp; a global setting
//   maxz_counts       largest |z| of multinomial counts (exact, Levin)
//   box_multinomial, box_hypergeometric   P(X_i <= b_i for all i)
#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "exactcounts/exactcounts.hpp"

namespace nb = nanobind;
namespace ec = exactcounts;

NB_MODULE(_testing, m) {
  m.def("set_tail_method", [](const std::string &s) {
    if (s == "auto") ec::tail_method_option = ec::TailMethod::Auto;
    else if (s == "direct") ec::tail_method_option = ec::TailMethod::Direct;
    else if (s == "update") ec::tail_method_option = ec::TailMethod::Update;
    else throw std::invalid_argument("tail method must be auto, direct or update");
  });
  m.def("maxz_counts", [](const std::vector<int> &x, const std::vector<double> &p, bool cc) {
    const ec::TestResult r = ec::maxz_counts(x, p, cc);
    nb::dict d;
    d["statistic"] = r.statistic;
    d["pvalue"] = r.pvalue;
    d["method"] = r.method;
    return d;
  });
  m.def("box_multinomial", &ec::box_multinomial);
  m.def("box_hypergeometric", &ec::box_hypergeometric);
}
