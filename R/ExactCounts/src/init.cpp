// R bindings (.Call) of the C++ core in exactcounts/.
//
// Each call checks for an interrupt (Ctrl-C, Esc) about every 0.1 s:
// R_CheckUserInterrupt runs in R_ToplevelExec, so that its jump does not cross
// the C++ frames; the C++ code then stops (Interrupted) and the call ends with
// an R error. The hooks for the tests (maxz, boxes) are compiled only with
// -DEXACTCOUNTS_TESTING.
#include <string>
#include <vector>

#include "exactcounts/exactcounts.hpp"

#define R_NO_REMAP
#include <R.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>
#include <Rinternals.h>

namespace fm = exactcounts::multinomial;
namespace ec = exactcounts;

static std::vector<double> dvec(SEXP s) {
  return std::vector<double>(REAL(s), REAL(s) + XLENGTH(s));
}
static std::vector<int> ivec(SEXP s) {
  return std::vector<int>(INTEGER(s), INTEGER(s) + XLENGTH(s));
}
static std::string str(SEXP s) { return std::string(CHAR(STRING_ELT(s, 0))); }


static std::vector<std::vector<int>> imat(SEXP s) {  // R matrix -> rows
  SEXP dim = Rf_getAttrib(s, R_DimSymbol);
  const int r = INTEGER(dim)[0], c = INTEGER(dim)[1];
  std::vector<std::vector<int>> t(r, std::vector<int>(c));
  for (int i = 0; i < r; ++i)
    for (int j = 0; j < c; ++j) t[i][j] = INTEGER(s)[i + j * r];
  return t;
}

// statistic, p-value, lower, upper, exact (1/0), work, method, note: a list
static SEXP rlist(const ec::TestResult &r) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 8));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(r.statistic));
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(r.pvalue));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(r.p_lower));
  SET_VECTOR_ELT(out, 3, Rf_ScalarReal(r.p_upper));
  SET_VECTOR_ELT(out, 4, Rf_ScalarLogical(r.exact ? 1 : 0));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(static_cast<double>(r.work)));
  SET_VECTOR_ELT(out, 6, Rf_mkString(r.method.c_str()));
  SET_VECTOR_ELT(out, 7, Rf_mkString(r.note.c_str()));
  UNPROTECT(1);
  return out;
}

static void check_interrupt_fn(void *) { R_CheckUserInterrupt(); }

// Called by the core about every 0.1 s: true when the user asked to stop.
static bool r_interrupted() { return R_ToplevelExec(check_interrupt_fn, nullptr) == FALSE; }

// Runs f; a C++ exception becomes an R error (after the C++ objects are gone).
template <typename F> static SEXP guard(F f) {
  std::string err;
  SEXP out = R_NilValue;
  {
    ec::InterruptScope scope(&r_interrupted);
    try {
      out = f();
    } catch (const std::exception &e) {
      err = e.what();
    }
  }
  if (!err.empty())
    Rf_error("%s", err.c_str());
  return out;
}

extern "C" {

// list: p-value, lower, upper, exact, method, note, grid, below_theta,
// outcomes, evaluations
SEXP ec_pvalue(SEXP p, SEXP x, SEXP stat, SEXP lam, SEXP method, SEXP theta,
               SEXP rtol, SEXP max_seconds, SEXP tol) {
  return guard([&] {
    fm::PValueResult r =
        fm::pvalue(dvec(p), ivec(x), str(stat), Rf_asReal(lam), str(method),
                   Rf_asReal(theta), Rf_asReal(rtol), Rf_asReal(max_seconds),
                   Rf_asReal(tol));
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 10));
    SET_VECTOR_ELT(out, 0, Rf_ScalarReal(r.pvalue));
    SET_VECTOR_ELT(out, 1, Rf_ScalarReal(r.p_lower));
    SET_VECTOR_ELT(out, 2, Rf_ScalarReal(r.p_upper));
    SET_VECTOR_ELT(out, 3, Rf_ScalarLogical(r.exact ? 1 : 0));
    SET_VECTOR_ELT(out, 4, Rf_mkString(r.method.c_str()));
    SET_VECTOR_ELT(out, 5, Rf_mkString(r.note.c_str()));
    SET_VECTOR_ELT(out, 6, Rf_ScalarInteger(r.grid));
    SET_VECTOR_ELT(out, 7, Rf_ScalarLogical(r.below_theta ? 1 : 0));
    SET_VECTOR_ELT(out, 8, Rf_ScalarReal(static_cast<double>(r.outcomes)));
    SET_VECTOR_ELT(out, 9, Rf_ScalarReal(static_cast<double>(r.evaluations)));
    UNPROTECT(1);
    return out;
  });
}

SEXP ec_cdf(SEXP p, SEXP n, SEXP t, SEXP stat, SEXP lam, SEXP method) {
  return guard([&] {
    return Rf_ScalarReal(fm::cdf(dvec(p), Rf_asInteger(n), Rf_asReal(t),
                                 str(stat), Rf_asReal(lam), str(method)));
  });
}

SEXP ec_critical_value(SEXP p, SEXP n, SEXP alpha, SEXP stat, SEXP lam,
                       SEXP method) {
  return guard([&] {
    return Rf_ScalarReal(fm::critical_value(dvec(p), Rf_asInteger(n),
                                            Rf_asReal(alpha), str(stat),
                                            Rf_asReal(lam), str(method)));
  });
}

SEXP ec_power(SEXP p, SEXP q, SEXP n, SEXP t, SEXP stat, SEXP lam,
              SEXP method) {
  return guard([&] {
    return Rf_ScalarReal(fm::power(dvec(p), dvec(q), Rf_asInteger(n),
                                   Rf_asReal(t), str(stat), Rf_asReal(lam),
                                   str(method)));
  });
}

SEXP ec_high_mass(SEXP p, SEXP n, SEXP eps, SEXP max_outcomes) {
  return guard([&] {
    fm::HighMassResult r =
        fm::high_mass(dvec(p), Rf_asInteger(n), Rf_asReal(eps),
                      static_cast<int64_t>(Rf_asReal(max_outcomes)));
    const R_xlen_t m = static_cast<R_xlen_t>(r.prob.size());
    const int d = static_cast<int>(XLENGTH(p));
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
    SEXP X = PROTECT(Rf_allocMatrix(INTSXP, static_cast<int>(m), d));
    int *xp = INTEGER(X);
    for (R_xlen_t i = 0; i < m; ++i)  // column-major
      for (int c = 0; c < d; ++c)
        xp[i + c * m] = r.x[i * d + c];
    SEXP P = PROTECT(Rf_allocVector(REALSXP, m));
    for (R_xlen_t i = 0; i < m; ++i)
      REAL(P)[i] = r.prob[i];
    SET_VECTOR_ELT(out, 0, X);
    SET_VECTOR_ELT(out, 1, P);
    SET_VECTOR_ELT(out, 2, Rf_ScalarReal(r.mass));
    UNPROTECT(3);
    return out;
  });
}

SEXP ec_table_2xk(SEXP x, SEXP y, SEXP stat, SEXP max_seconds, SEXP alt) {
  return guard([&] {
    return rlist(ec::table_2xk(ivec(x), ivec(y), str(stat), Rf_asReal(max_seconds), str(alt)));
  });
}
SEXP ec_table_rxc(SEXP t, SEXP stat, SEXP threads, SEXP max_seconds) {
  return guard([&] {
    return rlist(ec::table_rxc(imat(t), str(stat), Rf_asInteger(threads), Rf_asReal(max_seconds)));
  });
}
SEXP ec_rank_sum_ties(SEXP x, SEXP y, SEXP alt, SEXP max_seconds, SEXP max_memory_gb) {
  return guard([&] {
    return rlist(ec::rank_sum_ties(ivec(x), ivec(y), str(alt), Rf_asReal(max_seconds), Rf_asReal(max_memory_gb)));
  });
}
SEXP ec_barnard(SEXP t, SEXP alt, SEXP pooled, SEXP n, SEXP max_seconds) {
  return guard([&] {
    return rlist(ec::barnard(imat(t), str(alt), Rf_asLogical(pooled) == 1, Rf_asInteger(n),
                             Rf_asReal(max_seconds)));
  });
}
SEXP ec_boschloo(SEXP t, SEXP alt, SEXP n, SEXP max_seconds) {
  return guard([&] {
    return rlist(ec::boschloo(imat(t), str(alt), Rf_asInteger(n), Rf_asReal(max_seconds)));
  });
}
SEXP ec_ks_counts(SEXP x, SEXP p, SEXP max_seconds) {
  return guard([&] { return rlist(ec::ks_counts(ivec(x), dvec(p), Rf_asReal(max_seconds))); });
}
SEXP ec_ks_table(SEXP x, SEXP y, SEXP max_seconds) {
  return guard([&] { return rlist(ec::ks_table(ivec(x), ivec(y), Rf_asReal(max_seconds))); });
}
SEXP ec_cvm_counts(SEXP x, SEXP p, SEXP stat, SEXP w, SEXP grid, SEXP method, SEXP max_seconds) {
  return guard([&] {
    return rlist(ec::cvm_counts(ivec(x), dvec(p), str(stat), str(w), Rf_asInteger(grid),
                                str(method), Rf_asReal(max_seconds)));
  });
}
SEXP ec_cvm_table(SEXP x, SEXP y, SEXP grid, SEXP method, SEXP max_seconds) {
  return guard([&] {
    return rlist(ec::cvm_table(ivec(x), ivec(y), Rf_asInteger(grid), str(method), Rf_asReal(max_seconds)));
  });
}
SEXP ec_watson_counts(SEXP x, SEXP p, SEXP cells, SEXP method, SEXP variant, SEXP max_seconds) {
  return guard([&] {
    return rlist(ec::watson_counts(ivec(x), dvec(p), Rf_asReal(cells), str(method), str(variant),
                                   Rf_asReal(max_seconds)));
  });
}

#ifdef EXACTCOUNTS_TESTING
SEXP ec_maxz_counts(SEXP x, SEXP p, SEXP cc) {
  return guard([&] { return rlist(ec::maxz_counts(ivec(x), dvec(p), Rf_asLogical(cc) == 1)); });
}
SEXP ec_box_multinomial(SEXP b, SEXP p, SEXP n) {
  return guard([&] { return Rf_ScalarReal(ec::box_multinomial(ivec(b), dvec(p), Rf_asInteger(n))); });
}
SEXP ec_box_hypergeometric(SEXP b, SEXP K, SEXP n) {
  return guard([&] { return Rf_ScalarReal(ec::box_hypergeometric(ivec(b), ivec(K), Rf_asInteger(n))); });
}
#endif

static const R_CallMethodDef call_methods[] = {
    {"ec_pvalue", (DL_FUNC)&ec_pvalue, 9},
    {"ec_cdf", (DL_FUNC)&ec_cdf, 6},
    {"ec_critical_value", (DL_FUNC)&ec_critical_value, 6},
    {"ec_power", (DL_FUNC)&ec_power, 7},
    {"ec_high_mass", (DL_FUNC)&ec_high_mass, 4},
    {"ec_table_2xk", (DL_FUNC)&ec_table_2xk, 5},
    {"ec_table_rxc", (DL_FUNC)&ec_table_rxc, 4},
    {"ec_rank_sum_ties", (DL_FUNC)&ec_rank_sum_ties, 5},
    {"ec_barnard", (DL_FUNC)&ec_barnard, 5},
    {"ec_boschloo", (DL_FUNC)&ec_boschloo, 4},
    {"ec_ks_counts", (DL_FUNC)&ec_ks_counts, 3},
    {"ec_ks_table", (DL_FUNC)&ec_ks_table, 3},
    {"ec_cvm_counts", (DL_FUNC)&ec_cvm_counts, 7},
    {"ec_cvm_table", (DL_FUNC)&ec_cvm_table, 5},
    {"ec_watson_counts", (DL_FUNC)&ec_watson_counts, 6},
#ifdef EXACTCOUNTS_TESTING
    {"ec_maxz_counts", (DL_FUNC)&ec_maxz_counts, 3},
    {"ec_box_multinomial", (DL_FUNC)&ec_box_multinomial, 3},
    {"ec_box_hypergeometric", (DL_FUNC)&ec_box_hypergeometric, 3},
#endif
    {NULL, NULL, 0}};

void R_init_ExactCounts(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}

}  // extern "C"
