// R bindings (.Call) of the C++ core in exactcounts/.
#include <string>
#include <vector>

#include "exactcounts/exactcounts.hpp"

#define R_NO_REMAP
#include <R.h>
#include <R_ext/Rdynload.h>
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

// statistic, p-value, lower, upper, exact (1/0), work
static SEXP rvec(const ec::TestResult &r) {
  SEXP out = PROTECT(Rf_allocVector(REALSXP, 6));
  REAL(out)[0] = r.statistic;
  REAL(out)[1] = r.pvalue;
  REAL(out)[2] = r.p_lower;
  REAL(out)[3] = r.p_upper;
  REAL(out)[4] = r.exact ? 1.0 : 0.0;
  REAL(out)[5] = static_cast<double>(r.work);
  UNPROTECT(1);
  return out;
}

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

// p-value, below_theta, outcomes, evaluations, exact (1/0), lower, upper,
// method (0 rows, 1 mitm, 2 bb, 3 chain, 4 chernoff), grid
SEXP ec_pvalue(SEXP p, SEXP x, SEXP stat, SEXP lam, SEXP method, SEXP theta,
               SEXP rtol, SEXP max_seconds, SEXP tol) {
  return guard([&] {
    fm::PValueResult r =
        fm::pvalue(dvec(p), ivec(x), str(stat), Rf_asReal(lam), str(method),
                   Rf_asReal(theta), Rf_asReal(rtol), Rf_asReal(max_seconds),
                   Rf_asReal(tol));
    const char *names[] = {"rows", "mitm", "bb", "chain", "chernoff"};
    double code = -1.0;
    for (int i = 0; i < 5; ++i)
      if (r.method == names[i]) code = i;
    SEXP out = PROTECT(Rf_allocVector(REALSXP, 9));
    REAL(out)[0] = r.pvalue;
    REAL(out)[1] = r.below_theta ? 1.0 : 0.0;
    REAL(out)[2] = static_cast<double>(r.outcomes);
    REAL(out)[3] = static_cast<double>(r.evaluations);
    REAL(out)[4] = r.exact ? 1.0 : 0.0;
    REAL(out)[5] = r.p_lower;
    REAL(out)[6] = r.p_upper;
    REAL(out)[7] = code;
    REAL(out)[8] = r.grid;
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

SEXP ec_table_2xk(SEXP x, SEXP y, SEXP stat, SEXP max_seconds) {
  return guard([&] { return rvec(ec::table_2xk(ivec(x), ivec(y), str(stat), Rf_asReal(max_seconds))); });
}
SEXP ec_table_rxc(SEXP t, SEXP stat, SEXP threads, SEXP max_seconds) {
  return guard([&] {
    return rvec(ec::table_rxc(imat(t), str(stat), Rf_asInteger(threads), Rf_asReal(max_seconds)));
  });
}
SEXP ec_rank_sum_ties(SEXP x, SEXP y, SEXP alt) {
  return guard([&] { return rvec(ec::rank_sum_ties(ivec(x), ivec(y), str(alt))); });
}
SEXP ec_barnard(SEXP t, SEXP alt, SEXP pooled, SEXP n) {
  return guard([&] {
    return rvec(ec::barnard(imat(t), str(alt), Rf_asLogical(pooled) == 1, Rf_asInteger(n)));
  });
}
SEXP ec_boschloo(SEXP t, SEXP alt, SEXP n) {
  return guard([&] { return rvec(ec::boschloo(imat(t), str(alt), Rf_asInteger(n))); });
}
SEXP ec_ks_1sample(SEXP x, SEXP p) {
  return guard([&] { return rvec(ec::ks_1sample(ivec(x), dvec(p))); });
}
SEXP ec_ks_2sample(SEXP x, SEXP y) {
  return guard([&] { return rvec(ec::ks_2sample(ivec(x), ivec(y))); });
}
SEXP ec_cvm_1sample(SEXP x, SEXP p, SEXP stat, SEXP w, SEXP grid, SEXP method) {
  return guard([&] {
    return rvec(ec::cvm_1sample(ivec(x), dvec(p), str(stat), str(w), Rf_asInteger(grid),
                                str(method)));
  });
}
SEXP ec_cvm_2sample(SEXP x, SEXP y, SEXP grid, SEXP method) {
  return guard([&] {
    return rvec(ec::cvm_2sample(ivec(x), ivec(y), Rf_asInteger(grid), str(method)));
  });
}
SEXP ec_watson_1sample(SEXP x, SEXP p, SEXP cells, SEXP method, SEXP variant) {
  return guard([&] {
    return rvec(ec::watson_1sample(ivec(x), dvec(p), Rf_asReal(cells), str(method), str(variant)));
  });
}
SEXP ec_maxz_1sample(SEXP x, SEXP p, SEXP cc) {
  return guard([&] { return rvec(ec::maxz_1sample(ivec(x), dvec(p), Rf_asLogical(cc) == 1)); });
}
SEXP ec_box_multinomial(SEXP b, SEXP p, SEXP n) {
  return guard([&] { return Rf_ScalarReal(ec::box_multinomial(ivec(b), dvec(p), Rf_asInteger(n))); });
}
SEXP ec_box_hypergeometric(SEXP b, SEXP K, SEXP n) {
  return guard([&] { return Rf_ScalarReal(ec::box_hypergeometric(ivec(b), ivec(K), Rf_asInteger(n))); });
}

static const R_CallMethodDef call_methods[] = {
    {"ec_pvalue", (DL_FUNC)&ec_pvalue, 9},
    {"ec_cdf", (DL_FUNC)&ec_cdf, 6},
    {"ec_critical_value", (DL_FUNC)&ec_critical_value, 6},
    {"ec_power", (DL_FUNC)&ec_power, 7},
    {"ec_high_mass", (DL_FUNC)&ec_high_mass, 4},
    {"ec_table_2xk", (DL_FUNC)&ec_table_2xk, 4},
    {"ec_table_rxc", (DL_FUNC)&ec_table_rxc, 4},
    {"ec_rank_sum_ties", (DL_FUNC)&ec_rank_sum_ties, 3},
    {"ec_barnard", (DL_FUNC)&ec_barnard, 4},
    {"ec_boschloo", (DL_FUNC)&ec_boschloo, 3},
    {"ec_ks_1sample", (DL_FUNC)&ec_ks_1sample, 2},
    {"ec_ks_2sample", (DL_FUNC)&ec_ks_2sample, 2},
    {"ec_cvm_1sample", (DL_FUNC)&ec_cvm_1sample, 6},
    {"ec_cvm_2sample", (DL_FUNC)&ec_cvm_2sample, 4},
    {"ec_watson_1sample", (DL_FUNC)&ec_watson_1sample, 5},
    {"ec_maxz_1sample", (DL_FUNC)&ec_maxz_1sample, 3},
    {"ec_box_multinomial", (DL_FUNC)&ec_box_multinomial, 3},
    {"ec_box_hypergeometric", (DL_FUNC)&ec_box_hypergeometric, 3},
    {NULL, NULL, 0}};

void R_init_ExactCounts(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}

}  // extern "C"
