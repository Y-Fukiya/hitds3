/* Thin .Call shim: R vectors in, plain pointers to Rust, R matrix out. */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern int hitds3_ncol(void);
extern int hitds3_screen(
    int n, int p, int m, int nseed, const int *treat, const double *ps, const double *lps,
    const int *key, const double *fu, const double *xt, const int *ev_ptr, const int *ev_id,
    const double *ev_time, const int *pv_ptr, const int *pv_id, double caliper,
    int order, int trim_mode, double trim_lo, double trim_hi, int threads,
    const double *coef, int refit, double *out, double *extra);
extern int hitds3_match(int n, const int *treat, const double *lps, const int *key, double caliper,
                        int order, int *out);

SEXP C_screen(SEXP treat, SEXP ps, SEXP lps, SEXP key, SEXP fu, SEXP xt, SEXP p,
              SEXP ev_ptr, SEXP ev_id, SEXP ev_time, SEXP pv_ptr, SEXP pv_id,
              SEXP caliper, SEXP order, SEXP trim_mode, SEXP trim, SEXP threads,
              SEXP coef, SEXP refit) {
  int m = LENGTH(ev_ptr) - 1, n = LENGTH(treat);
  if (m < 0 || asInteger(p) < 0 || LENGTH(trim) != 2 || (double)n * ncols(key) > R_XLEN_T_MAX || LENGTH(pv_ptr) != m + 1 || LENGTH(ps) != n || LENGTH(lps) != n ||
      ncols(key) < 1 || XLENGTH(key) != (R_xlen_t)n * ncols(key) || LENGTH(fu) != n || LENGTH(coef) != asInteger(p) + 1 ||
      XLENGTH(xt) != (R_xlen_t)n * asInteger(p) || LENGTH(ev_time) != LENGTH(ev_id) ||
      INTEGER(ev_ptr)[m] != LENGTH(ev_id) || INTEGER(pv_ptr)[m] != LENGTH(pv_id))
    error("Input lengths do not agree");
  int ns = ncols(key);
  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SEXP out = allocMatrix(REALSXP, hitds3_ncol(), m);
  SET_VECTOR_ELT(res, 0, out);
  SEXP extra = allocMatrix(REALSXP, 2 * (ns - 1), m);
  SET_VECTOR_ELT(res, 1, extra);
  int rc = hitds3_screen(LENGTH(treat), asInteger(p), m, ns, INTEGER(treat), REAL(ps),
      REAL(lps), INTEGER(key), REAL(fu), REAL(xt), INTEGER(ev_ptr), INTEGER(ev_id), REAL(ev_time),
      INTEGER(pv_ptr), INTEGER(pv_id), asReal(caliper), asInteger(order),
      asInteger(trim_mode), REAL(trim)[0], REAL(trim)[1], asInteger(threads), REAL(coef),
      asInteger(refit), REAL(out), REAL(extra));
  UNPROTECT(1);
  if (rc != 0) error("Rust core failed (code %d)", rc);
  return res;
}

SEXP C_match(SEXP treat, SEXP lps, SEXP key, SEXP caliper, SEXP order) {
  if (LENGTH(lps) != LENGTH(treat) || LENGTH(key) != LENGTH(treat)) error("Input lengths do not agree");
  SEXP out = PROTECT(allocVector(INTSXP, LENGTH(treat)));
  int rc = hitds3_match(LENGTH(treat), INTEGER(treat), REAL(lps), INTEGER(key), asReal(caliper),
                        asInteger(order), INTEGER(out));
  UNPROTECT(1);
  if (rc != 0) error("Rust core failed (code %d)", rc);
  return out;
}

static const R_CallMethodDef calls[] = {
  {"C_screen", (DL_FUNC) &C_screen, 19},
  {"C_match", (DL_FUNC) &C_match, 5},
  {NULL, NULL, 0}};

void R_init_hitds3(DllInfo *dll) {
  R_registerRoutines(dll, NULL, calls, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
