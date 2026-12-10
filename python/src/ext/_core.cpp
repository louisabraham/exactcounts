// Python bindings (nanobind) of the C++ core in src/core/exactcounts/.
#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "exactcounts/exactcounts.hpp"

namespace nb = nanobind;
namespace ec = exactcounts;
namespace mn = exactcounts::multinomial;

using IVec = std::vector<int>;
using DVec = std::vector<double>;
using ITable = std::vector<std::vector<int>>;

static nb::dict to_dict(const ec::TestResult &r) {
  nb::dict d;
  d["statistic"] = r.statistic;
  d["pvalue"] = r.pvalue;
  d["p_lower"] = r.p_lower;
  d["p_upper"] = r.p_upper;
  d["exact"] = r.exact;
  d["work"] = r.work;
  d["method"] = r.method;
  return d;
}

NB_MODULE(_core, m) {
  // ---- goodness of fit (multinomial)
  m.def(
      "pvalue",
      [](const DVec &p, const IVec &x, const std::string &stat, double lam,
         const std::string &method, double theta, double rtol,
         double max_seconds, double tol) {
        mn::PValueResult r = mn::pvalue(p, x, stat, lam, method, theta,
                                        rtol, max_seconds, tol);
        nb::dict d;
        d["pvalue"] = r.pvalue;
        d["below_theta"] = r.below_theta;
        d["outcomes"] = r.outcomes;
        d["evaluations"] = r.evaluations;
        d["exact"] = r.exact;
        d["p_lower"] = r.p_lower;
        d["p_upper"] = r.p_upper;
        d["method"] = r.method;
        d["grid"] = r.grid;
        return d;
      },
      nb::arg("p"), nb::arg("x"), nb::arg("stat"), nb::arg("lam"),
      nb::arg("method"), nb::arg("theta"), nb::arg("rtol"),
      nb::arg("max_seconds") = 0.0, nb::arg("tol") = 1e-3);
  m.def("cdf", &mn::cdf, nb::arg("p"), nb::arg("n"), nb::arg("t"),
        nb::arg("stat"), nb::arg("lam"), nb::arg("method") = "auto");
  m.def("critical_value", &mn::critical_value, nb::arg("p"), nb::arg("n"),
        nb::arg("alpha"), nb::arg("stat"), nb::arg("lam"),
        nb::arg("method") = "auto");
  m.def("power", &mn::power, nb::arg("p"), nb::arg("q"), nb::arg("n"),
        nb::arg("t"), nb::arg("stat"), nb::arg("lam"),
        nb::arg("method") = "auto");
  m.def(
      "high_mass",
      [](const DVec &p, int n, double eps, int64_t max_outcomes) {
        mn::HighMassResult r = mn::high_mass(p, n, eps, max_outcomes);
        nb::dict d;
        d["x"] = r.x;
        d["prob"] = r.prob;
        d["mass"] = r.mass;
        d["level"] = r.level;
        d["passes"] = r.passes;
        return d;
      },
      nb::arg("p"), nb::arg("n"), nb::arg("eps"), nb::arg("max_outcomes"));

  // ---- tables and ranks
  m.def("table_2xk", [](const IVec &x, const IVec &y, const std::string &stat, double max_seconds) {
    ec::TestResult r;
    {
      nb::gil_scoped_release g;
      r = ec::table_2xk(x, y, stat, max_seconds);
    }
    return to_dict(r);
  }, nb::arg("x"), nb::arg("y"), nb::arg("stat"), nb::arg("max_seconds") = 0.0);
  m.def("table_rxc", [](const ITable &t, const std::string &stat, int threads,
                        double max_seconds) {
    ec::TestResult r;
    {
      nb::gil_scoped_release g;
      r = ec::table_rxc(t, stat, threads, max_seconds);
    }
    return to_dict(r);
  });
  m.def("rank_sum_ties", [](const IVec &x, const IVec &y, const std::string &alt) {
    return to_dict(ec::rank_sum_ties(x, y, alt));
  });
  m.def("barnard", [](const ITable &t, const std::string &alt, bool pooled, int n) {
    return to_dict(ec::barnard(t, alt, pooled, n));
  });
  m.def("boschloo", [](const ITable &t, const std::string &alt, int n) {
    return to_dict(ec::boschloo(t, alt, n));
  });

  // ---- ordered categories
  m.def("ks_1sample", [](const IVec &x, const DVec &p) { return to_dict(ec::ks_1sample(x, p)); });
  m.def("ks_2sample", [](const IVec &x, const IVec &y) { return to_dict(ec::ks_2sample(x, y)); });
  m.def("cvm_1sample", [](const IVec &x, const DVec &p, const std::string &stat,
                          const std::string &w, int grid, const std::string &method) {
    return to_dict(ec::cvm_1sample(x, p, stat, w, grid, method));
  }, nb::arg("x"), nb::arg("p"), nb::arg("stat"), nb::arg("weights"), nb::arg("grid"),
     nb::arg("method") = "auto");
  m.def("cvm_2sample", [](const IVec &x, const IVec &y, int grid, const std::string &method) {
    return to_dict(ec::cvm_2sample(x, y, grid, method));
  }, nb::arg("x"), nb::arg("y"), nb::arg("grid"), nb::arg("method") = "auto");
  m.def("watson_1sample", [](const IVec &x, const DVec &p, double cells, const std::string &method,
                             const std::string &variant) {
    return to_dict(ec::watson_1sample(x, p, cells, method, variant));
  }, nb::arg("x"), nb::arg("p"), nb::arg("cells"), nb::arg("method") = "auto",
     nb::arg("variant") = "choulakian");
  m.def("maxz_1sample", [](const IVec &x, const DVec &p, bool cc) {
    return to_dict(ec::maxz_1sample(x, p, cc));
  });
  // Internal: method of the tail sums ("auto", "direct" or "update"), for the
  // tests and benchmarks (see tail_update.hpp).
  m.def("_set_tail_method", [](const std::string &s) {
    if (s == "auto") ec::tail_method_option = ec::TailMethod::Auto;
    else if (s == "direct") ec::tail_method_option = ec::TailMethod::Direct;
    else if (s == "update") ec::tail_method_option = ec::TailMethod::Update;
    else throw std::invalid_argument("tail method must be auto, direct or update");
  });
  m.def("box_multinomial", &ec::box_multinomial);
  m.def("box_hypergeometric", &ec::box_hypergeometric);
}
