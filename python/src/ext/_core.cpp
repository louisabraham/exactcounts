// Python bindings (nanobind) of the C++ core in src/core/fastmultinomial.hpp.
#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "fastmultinomial.hpp"

namespace nb = nanobind;
namespace fm = fastmultinomial;

NB_MODULE(_core, m) {
  m.def(
      "pvalue",
      [](const std::vector<double> &p, const std::vector<int> &x,
         const std::string &stat, double lam, const std::string &method,
         double theta, double rtol) {
        fm::PValueResult r = fm::pvalue(p, x, stat, lam, method, theta, rtol);
        nb::dict d;
        d["pvalue"] = r.pvalue;
        d["below_theta"] = r.below_theta;
        d["outcomes"] = r.outcomes;
        d["evaluations"] = r.evaluations;
        return d;
      },
      nb::arg("p"), nb::arg("x"), nb::arg("stat"), nb::arg("lam"),
      nb::arg("method"), nb::arg("theta"), nb::arg("rtol"));
  m.def("cdf", &fm::cdf, nb::arg("p"), nb::arg("n"), nb::arg("t"),
        nb::arg("stat"), nb::arg("lam"));
  m.def("critical_value", &fm::critical_value, nb::arg("p"), nb::arg("n"),
        nb::arg("alpha"), nb::arg("stat"), nb::arg("lam"));
  m.def("power", &fm::power, nb::arg("p"), nb::arg("q"), nb::arg("n"),
        nb::arg("t"), nb::arg("stat"), nb::arg("lam"));
  m.def(
      "high_mass",
      [](const std::vector<double> &p, int n, double eps, int64_t max_outcomes) {
        fm::HighMassResult r = fm::high_mass(p, n, eps, max_outcomes);
        nb::dict d;
        d["x"] = r.x;
        d["prob"] = r.prob;
        d["mass"] = r.mass;
        d["level"] = r.level;
        d["passes"] = r.passes;
        return d;
      },
      nb::arg("p"), nb::arg("n"), nb::arg("eps"), nb::arg("max_outcomes"));
}
