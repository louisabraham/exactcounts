// Python bindings (nanobind) of the C++ core in src/core/exactcounts/.
//
// Each function releases the GIL during the computation, and checks for
// Ctrl-C about every 0.1 s (PyErr_CheckSignals, with the GIL). The public API
// is in the Python package (exactcounts/*.py); the hooks for the tests and the
// benchmarks are in the module _testing.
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

// Called by the core about every 0.1 s, without the GIL.
static bool py_interrupted() {
  nb::gil_scoped_acquire g;
  return PyErr_CheckSignals() != 0;
}

// Runs f() without the GIL; Ctrl-C raises KeyboardInterrupt.
template <class F>
static auto run(F f) -> decltype(f()) {
  {
    nb::gil_scoped_release r;
    ec::InterruptScope scope(&py_interrupted);
    try {
      return f();
    } catch (const ec::Interrupted &) {
    }
  }
  // the error that PyErr_CheckSignals set (KeyboardInterrupt)
  if (PyErr_Occurred())
    throw nb::python_error();
  throw std::runtime_error("computation interrupted by the user");
}

static nb::dict to_dict(const ec::TestResult &r) {
  nb::dict d;
  d["statistic"] = r.statistic;
  d["pvalue"] = r.pvalue;
  d["p_lower"] = r.p_lower;
  d["p_upper"] = r.p_upper;
  d["exact"] = r.exact;
  d["work"] = r.work;
  d["method"] = r.method;
  d["note"] = r.note;
  return d;
}

NB_MODULE(_core, m) {
  // ---- multinomial tests and the multinomial law
  m.def(
      "multinomial_test",
      [](const DVec &p, const IVec &x, const std::string &stat, double lam,
         const std::string &method, double theta, double rtol,
         double max_seconds, double tol) {
        const mn::PValueResult r = run([&] {
          return mn::pvalue(p, x, stat, lam, method, theta, rtol, max_seconds, tol);
        });
        nb::dict d;
        d["pvalue"] = r.pvalue;
        d["p_lower"] = r.p_lower;
        d["p_upper"] = r.p_upper;
        d["exact"] = r.exact;
        d["method"] = r.method;
        d["note"] = r.note;
        d["grid"] = r.grid;
        d["below_theta"] = r.below_theta;
        d["outcomes"] = r.outcomes;
        d["evaluations"] = r.evaluations;
        return d;
      },
      nb::arg("p"), nb::arg("x"), nb::arg("stat"), nb::arg("lam"),
      nb::arg("method"), nb::arg("theta"), nb::arg("rtol"),
      nb::arg("max_seconds"), nb::arg("tol"));
  m.def("cdf", [](const DVec &p, int n, double t, const std::string &stat, double lam,
                  const std::string &method) {
    return run([&] { return mn::cdf(p, n, t, stat, lam, method); });
  });
  m.def("critical_value", [](const DVec &p, int n, double alpha, const std::string &stat,
                             double lam, const std::string &method) {
    return run([&] { return mn::critical_value(p, n, alpha, stat, lam, method); });
  });
  m.def("power", [](const DVec &p, const DVec &q, int n, double t, const std::string &stat,
                    double lam, const std::string &method) {
    return run([&] { return mn::power(p, q, n, t, stat, lam, method); });
  });
  m.def("high_mass", [](const DVec &p, int n, double eps, int64_t max_outcomes) {
    const mn::HighMassResult r = run([&] { return mn::high_mass(p, n, eps, max_outcomes); });
    nb::dict d;
    d["x"] = r.x;
    d["prob"] = r.prob;
    d["mass"] = r.mass;
    d["level"] = r.level;
    d["passes"] = r.passes;
    return d;
  });

  // ---- tables and ranks
  m.def("table_2xk", [](const IVec &x, const IVec &y, const std::string &stat, double max_seconds,
                        const std::string &alternative) {
    return to_dict(run([&] { return ec::table_2xk(x, y, stat, max_seconds, alternative); }));
  });
  m.def("table_rxc", [](const ITable &t, const std::string &stat, int threads, double max_seconds) {
    return to_dict(run([&] { return ec::table_rxc(t, stat, threads, max_seconds); }));
  });
  // Benchmarks only (not public): the memory budgets of the search of tables
  // (transitions, bytes of the nodes, entries of the lists; defaults 3e7, 5e8, 3e7).
  m.def("_set_table_budgets", [](double transitions, double node_bytes, double entries) {
    ec::detail_rxc::max_transitions = (size_t)transitions;
    ec::detail_rxc::kMaxNodeBytes = node_bytes;
    ec::detail_rxc::kMaxEntries = entries;
  });
  m.def("rank_sum_ties", [](const IVec &x, const IVec &y, const std::string &alt, double max_seconds,
                            double max_memory_gb) {
    return to_dict(run([&] { return ec::rank_sum_ties(x, y, alt, max_seconds, max_memory_gb); }));
  });
  m.def("barnard", [](const ITable &t, const std::string &alt, bool pooled, int n, double max_seconds) {
    return to_dict(run([&] { return ec::barnard(t, alt, pooled, n, max_seconds); }));
  });
  m.def("boschloo", [](const ITable &t, const std::string &alt, int n, double max_seconds) {
    return to_dict(run([&] { return ec::boschloo(t, alt, n, max_seconds); }));
  });

  // ---- ordered categories
  m.def("ks_counts", [](const IVec &x, const DVec &p, double max_seconds) {
    return to_dict(run([&] { return ec::ks_counts(x, p, max_seconds); }));
  });
  m.def("ks_table", [](const IVec &x, const IVec &y, double max_seconds) {
    return to_dict(run([&] { return ec::ks_table(x, y, max_seconds); }));
  });
  m.def("cvm_counts", [](const IVec &x, const DVec &p, const std::string &stat, const std::string &w,
                         int grid, const std::string &method, double max_seconds) {
    return to_dict(run([&] { return ec::cvm_counts(x, p, stat, w, grid, method, max_seconds); }));
  });
  m.def("cvm_table", [](const IVec &x, const IVec &y, int grid, const std::string &method,
                        double max_seconds) {
    return to_dict(run([&] { return ec::cvm_table(x, y, grid, method, max_seconds); }));
  });
  m.def("watson_counts", [](const IVec &x, const DVec &p, double cells, const std::string &method,
                            const std::string &variant, double max_seconds) {
    return to_dict(run([&] { return ec::watson_counts(x, p, cells, method, variant, max_seconds); }));
  });
}
