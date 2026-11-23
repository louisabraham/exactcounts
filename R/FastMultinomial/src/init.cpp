// R bindings (.Call) of the C++ core in fastmultinomial.hpp.
#include <string>
#include <vector>

#include "fastmultinomial.h"

#define R_NO_REMAP
#include <R.h>
#include <R_ext/Rdynload.h>
#include <Rinternals.h>

namespace fm = fastmultinomial;

static std::vector<double> dvec(SEXP s) {
  return std::vector<double>(REAL(s), REAL(s) + XLENGTH(s));
}
static std::vector<int> ivec(SEXP s) {
  return std::vector<int>(INTEGER(s), INTEGER(s) + XLENGTH(s));
}
static std::string str(SEXP s) { return std::string(CHAR(STRING_ELT(s, 0))); }

// Runs f; a C++ exception becomes an R error (after the C++ objects are gone).
template <typename F> static SEXP guard(F f) {
  std::string err;
  SEXP out = R_NilValue;
  try {
    out = f();
  } catch (const std::exception &e) {
    err = e.what();
  }
  if (!err.empty())
    Rf_error("%s", err.c_str());
  return out;
}

extern "C" {

SEXP fm_pvalue(SEXP p, SEXP x, SEXP stat, SEXP lam, SEXP method, SEXP theta,
               SEXP rtol) {
  return guard([&] {
    fm::PValueResult r =
        fm::pvalue(dvec(p), ivec(x), str(stat), Rf_asReal(lam), str(method),
                   Rf_asReal(theta), Rf_asReal(rtol));
    SEXP out = PROTECT(Rf_allocVector(REALSXP, 4));
    REAL(out)[0] = r.pvalue;
    REAL(out)[1] = r.below_theta ? 1.0 : 0.0;
    REAL(out)[2] = static_cast<double>(r.outcomes);
    REAL(out)[3] = static_cast<double>(r.evaluations);
    UNPROTECT(1);
    return out;
  });
}

SEXP fm_cdf(SEXP p, SEXP n, SEXP t, SEXP stat, SEXP lam) {
  return guard([&] {
    return Rf_ScalarReal(fm::cdf(dvec(p), Rf_asInteger(n), Rf_asReal(t),
                                 str(stat), Rf_asReal(lam)));
  });
}

SEXP fm_critical_value(SEXP p, SEXP n, SEXP alpha, SEXP stat, SEXP lam) {
  return guard([&] {
    return Rf_ScalarReal(fm::critical_value(dvec(p), Rf_asInteger(n),
                                            Rf_asReal(alpha), str(stat),
                                            Rf_asReal(lam)));
  });
}

SEXP fm_power(SEXP p, SEXP q, SEXP n, SEXP t, SEXP stat, SEXP lam) {
  return guard([&] {
    return Rf_ScalarReal(fm::power(dvec(p), dvec(q), Rf_asInteger(n),
                                   Rf_asReal(t), str(stat), Rf_asReal(lam)));
  });
}

SEXP fm_high_mass(SEXP p, SEXP n, SEXP eps, SEXP max_outcomes) {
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

static const R_CallMethodDef call_methods[] = {
    {"fm_pvalue", (DL_FUNC)&fm_pvalue, 7},
    {"fm_cdf", (DL_FUNC)&fm_cdf, 5},
    {"fm_critical_value", (DL_FUNC)&fm_critical_value, 5},
    {"fm_power", (DL_FUNC)&fm_power, 6},
    {"fm_high_mass", (DL_FUNC)&fm_high_mass, 4},
    {NULL, NULL, 0}};

void R_init_FastMultinomial(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}

}  // extern "C"
