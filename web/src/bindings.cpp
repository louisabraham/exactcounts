// WebAssembly bindings (embind) of the C++ core in core/exactcounts/.
//
// One function for each function of the Python module _core
// (python/src/ext/_core.cpp), with the same arguments. The public API, with
// the checks of the inputs and the defaults of the options, is in
// exactcounts.js.
//
// Each function returns a JavaScript object: the result, or
// {error: kind, message}, with kind "invalid_argument", "time_limit",
// "memory_limit", "interrupted" or "error". No C++ exception goes to
// JavaScript.
//
// Interrupts: about every 0.1 s, the core calls Module.shouldInterrupt(), if
// it is set; when it returns true, the computation stops with the error
// "interrupted". A worker cannot read a message during a computation, so the
// page stops a computation when it terminates its worker; the hook is for a
// shared flag (SharedArrayBuffer) and for the tests.
//
// One thread: the build has no threads, and table_rxc must have threads = 1.
#include <emscripten.h>
#include <emscripten/bind.h>
#include <emscripten/heap.h>
#include <emscripten/val.h>

#include <cstdint>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>

#include "exactcounts/exactcounts.hpp"

using emscripten::val;
namespace ec = exactcounts;
namespace mn = exactcounts::multinomial;

using IVec = std::vector<int>;
using DVec = std::vector<double>;
using ITable = std::vector<std::vector<int>>;

// clang-format off
EM_JS(int, js_should_interrupt, (), {
  return (typeof Module["shouldInterrupt"] === "function" && Module["shouldInterrupt"]()) ? 1 : 0;
});
// clang-format on

static bool wasm_interrupted() { return js_should_interrupt() != 0; }

static IVec ivec(const val &a) { return emscripten::vecFromJSArray<int>(a); }
static DVec dvec(const val &a) { return emscripten::convertJSArrayToNumberVector<double>(a); }
static ITable itable(const val &t) {
  const unsigned r = t["length"].as<unsigned>();
  ITable out(r);
  for (unsigned i = 0; i < r; ++i) out[i] = ivec(t[i]);
  return out;
}

static val error(const char *kind, const std::string &message) {
  val o = val::object();
  o.set("error", std::string(kind));
  o.set("message", message);
  return o;
}

static val to_obj(const ec::TestResult &r) {
  val o = val::object();
  o.set("statistic", r.statistic);
  o.set("pvalue", r.pvalue);
  o.set("p_lower", r.p_lower);
  o.set("p_upper", r.p_upper);
  o.set("exact", r.exact);
  o.set("work", static_cast<double>(r.work));
  o.set("method", r.method);
  o.set("note", r.note);
  return o;
}

static val number(double v) {
  val o = val::object();
  o.set("value", v);
  return o;
}

static const char *kNoMemory =
    "not enough memory: the computation needs more than the memory that the page can use (2 GB)";

// Runs f with the interrupt hook; a C++ exception becomes an error object.
template <class F>
static val guard(F f) {
  ec::InterruptScope scope(&wasm_interrupted);
  try {
    return f();
  } catch (const ec::Interrupted &e) {
    return error("interrupted", e.what());
  } catch (const ec::TimeLimit &e) {
    return error("time_limit", e.what());
  } catch (const ec::MemoryLimit &e) {
    return error("memory_limit", e.what());
  } catch (const std::bad_alloc &) {
    return error("memory_limit", kNoMemory);
  } catch (const std::length_error &) {  // an array larger than the 32-bit memory
    return error("memory_limit", kNoMemory);
  } catch (const std::invalid_argument &e) {
    return error("invalid_argument", e.what());
  } catch (const std::exception &e) {
    return error("error", e.what());
  }
}

// ---- multinomial tests and the multinomial law

static val multinomial_test(val p, val x, std::string stat, double lam, std::string method,
                            double theta, double rtol, double max_seconds, double tol) {
  return guard([&] {
    const mn::PValueResult r =
        mn::pvalue(dvec(p), ivec(x), stat, lam, method, theta, rtol, max_seconds, tol);
    val o = val::object();
    o.set("pvalue", r.pvalue);
    o.set("p_lower", r.p_lower);
    o.set("p_upper", r.p_upper);
    o.set("exact", r.exact);
    o.set("method", r.method);
    o.set("note", r.note);
    o.set("grid", r.grid);
    o.set("below_theta", r.below_theta);
    o.set("outcomes", static_cast<double>(r.outcomes));
    o.set("evaluations", static_cast<double>(r.evaluations));
    return o;
  });
}

static val cdf(val p, int n, double t, std::string stat, double lam, std::string method) {
  return guard([&] { return number(mn::cdf(dvec(p), n, t, stat, lam, method)); });
}

static val critical_value(val p, int n, double alpha, std::string stat, double lam,
                          std::string method) {
  return guard([&] { return number(mn::critical_value(dvec(p), n, alpha, stat, lam, method)); });
}

static val power(val p, val q, int n, double t, std::string stat, double lam,
                 std::string method) {
  return guard([&] { return number(mn::power(dvec(p), dvec(q), n, t, stat, lam, method)); });
}

static val high_mass(val p, int n, double eps, double max_outcomes) {
  return guard([&] {
    const mn::HighMassResult r = mn::high_mass(dvec(p), n, eps, static_cast<int64_t>(max_outcomes));
    val o = val::object();
    // copies of the arrays (slice), so that they do not depend on the memory of the module
    o.set("x", val(emscripten::typed_memory_view(r.x.size(), r.x.data())).call<val>("slice"));
    o.set("prob", val(emscripten::typed_memory_view(r.prob.size(), r.prob.data())).call<val>("slice"));
    o.set("mass", r.mass);
    o.set("level", r.level);
    o.set("passes", r.passes);
    return o;
  });
}

// ---- tables and ranks

static val table_2xk(val x, val y, std::string stat, double max_seconds, std::string alternative) {
  return guard([&] { return to_obj(ec::table_2xk(ivec(x), ivec(y), stat, max_seconds, alternative)); });
}

static val table_rxc(val t, std::string stat, int threads, double max_seconds) {
  return guard([&] {
    if (threads != 1)
      throw std::invalid_argument("table_test: threads must be 1 in WebAssembly (one thread)");
    return to_obj(ec::table_rxc(itable(t), stat, 1, max_seconds));
  });
}

static val rank_sum_ties(val x, val y, std::string alternative, double max_seconds) {
  return guard([&] { return to_obj(ec::rank_sum_ties(ivec(x), ivec(y), alternative, max_seconds)); });
}

static val barnard(val t, std::string alternative, bool pooled, int n, double max_seconds) {
  return guard([&] { return to_obj(ec::barnard(itable(t), alternative, pooled, n, max_seconds)); });
}

static val boschloo(val t, std::string alternative, int n, double max_seconds) {
  return guard([&] { return to_obj(ec::boschloo(itable(t), alternative, n, max_seconds)); });
}

// ---- ordered categories

static val ks_counts(val x, val p, double max_seconds) {
  return guard([&] { return to_obj(ec::ks_counts(ivec(x), dvec(p), max_seconds)); });
}

static val ks_table(val x, val y, double max_seconds) {
  return guard([&] { return to_obj(ec::ks_table(ivec(x), ivec(y), max_seconds)); });
}

static val cvm_counts(val x, val p, std::string stat, std::string weights, int grid,
                      std::string method, double max_seconds) {
  return guard([&] {
    return to_obj(ec::cvm_counts(ivec(x), dvec(p), stat, weights, grid, method, max_seconds));
  });
}

static val cvm_table(val x, val y, int grid, std::string method, double max_seconds) {
  return guard([&] { return to_obj(ec::cvm_table(ivec(x), ivec(y), grid, method, max_seconds)); });
}

static val watson_counts(val x, val p, double cells, std::string method, std::string variant,
                         double max_seconds) {
  return guard([&] {
    return to_obj(ec::watson_counts(ivec(x), dvec(p), cells, method, variant, max_seconds));
  });
}

// ---- the module

// Size of the memory of the module, in bytes (it grows, and never shrinks).
static double heap_bytes() { return static_cast<double>(emscripten_get_heap_size()); }

EMSCRIPTEN_BINDINGS(exactcounts) {
  emscripten::function("multinomial_test", &multinomial_test);
  emscripten::function("cdf", &cdf);
  emscripten::function("critical_value", &critical_value);
  emscripten::function("power", &power);
  emscripten::function("high_mass", &high_mass);
  emscripten::function("table_2xk", &table_2xk);
  emscripten::function("table_rxc", &table_rxc);
  emscripten::function("rank_sum_ties", &rank_sum_ties);
  emscripten::function("barnard", &barnard);
  emscripten::function("boschloo", &boschloo);
  emscripten::function("ks_counts", &ks_counts);
  emscripten::function("ks_table", &ks_table);
  emscripten::function("cvm_counts", &cvm_counts);
  emscripten::function("cvm_table", &cvm_table);
  emscripten::function("watson_counts", &watson_counts);
  emscripten::function("heap_bytes", &heap_bytes);
}
