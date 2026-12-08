// SPEC 32.10: frf()'s ranger fields r.squared and confusion.matrix, in one call (tiny fits
// pay for every R-level allocation).  The arithmetic is R's: sums accumulate in long double
// as R's sum() does, and each square is rounded to double first (R's x^2 then sum()).  (On
// arm64 long double is software quad: about 1.5 us of the fit at n = 100, the price of
// r.squared being R's own value bit for bit.)
#include "fpcontract.h"  // first: see the header
#include <cpp11.hpp>

#include <cstddef>

// Regression (lev = NULL): 1 - pe / var(y) with var = sum((y - m)^2) / (n - 1),
// m = sum(y) / n.  Classification: the K x (K [+ 1]) integer table(true = y, predicted =
// oob) with ranger's dimnames and class "table" (oob 1-based, NA: never out of bag, as a
// final NA column when present).
namespace {
// the table's constant attributes, made once (and marked not mutable, so a fit that
// modifies its copy duplicates first)
SEXP dnn_names() {
  static SEXP v = R_NilValue;
  if (v == R_NilValue) {
    v = Rf_allocVector(STRSXP, 2);
    R_PreserveObject(v);
    SET_STRING_ELT(v, 0, Rf_mkChar("true"));
    SET_STRING_ELT(v, 1, Rf_mkChar("predicted"));
    MARK_NOT_MUTABLE(v);
  }
  return v;
}
SEXP table_class() {
  static SEXP v = R_NilValue;
  if (v == R_NilValue) {
    v = Rf_mkString("table");
    R_PreserveObject(v);
    MARK_NOT_MUTABLE(v);
  }
  return v;
}
}  // namespace

[[cpp11::register]]
SEXP cpp_fit_extras(SEXP y, SEXP oob, SEXP lev, double pe) {
  const R_xlen_t n = Rf_xlength(y);
  if (lev == R_NilValue) {
    if (TYPEOF(y) != REALSXP || n < 2) cpp11::stop("frf: bad r.squared inputs");
    const double* yp = REAL(y);
    long double s = 0.0L;
    for (R_xlen_t i = 0; i < n; ++i) s += yp[i];
    const double m = static_cast<double>(s) / static_cast<double>(n);
    long double ss = 0.0L;
    for (R_xlen_t i = 0; i < n; ++i) {
      const double d = yp[i] - m;
      const double sq = d * d;
      ss += sq;
    }
    const double v = static_cast<double>(ss) / static_cast<double>(n - 1);
    return Rf_ScalarReal(1.0 - pe / v);
  }
  if (TYPEOF(y) != INTSXP || TYPEOF(oob) != INTSXP || TYPEOF(lev) != STRSXP ||
      Rf_xlength(oob) != n)
    cpp11::stop("frf: bad confusion inputs");
  const int K = static_cast<int>(Rf_xlength(lev));
  const int* yp = INTEGER(y);
  const int* op = INTEGER(oob);
  bool na = false;
  for (R_xlen_t i = 0; i < n; ++i)
    if (op[i] == NA_INTEGER) { na = true; break; }
  const int nc = K + (na ? 1 : 0);
  SEXP cm = PROTECT(Rf_allocMatrix(INTSXP, K, nc));
  int* c = INTEGER(cm);
  for (R_xlen_t e = 0; e < static_cast<R_xlen_t>(K) * nc; ++e) c[e] = 0;
  for (R_xlen_t i = 0; i < n; ++i) {
    const int p = op[i] == NA_INTEGER ? K + 1 : op[i];
    ++c[static_cast<R_xlen_t>(p - 1) * K + yp[i]];
  }
  SEXP pred = lev;
  if (na) {
    pred = PROTECT(Rf_allocVector(STRSXP, nc));
    for (int k = 0; k < K; ++k) SET_STRING_ELT(pred, k, STRING_ELT(lev, k));
    SET_STRING_ELT(pred, K, NA_STRING);
  }
  SEXP dn = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(dn, 0, lev);
  SET_VECTOR_ELT(dn, 1, pred);
  Rf_setAttrib(dn, R_NamesSymbol, dnn_names());
  Rf_setAttrib(cm, R_DimNamesSymbol, dn);
  Rf_setAttrib(cm, R_ClassSymbol, table_class());
  UNPROTECT(na ? 3 : 2);
  return cm;
}
