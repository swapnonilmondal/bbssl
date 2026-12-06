// Handwritten Rcpp registration wrapper for bbssl_optimize_cpp.
#include <Rcpp.h>
#include <R_ext/Rdynload.h>
using namespace Rcpp;

Rcpp::List bbssl_optimize_cpp(Rcpp::NumericVector y,
                              Rcpp::NumericMatrix X,
                              Rcpp::NumericVector weights,
                              double sigma2,
                              double lambda0,
                              double lambda1,
                              double theta,
                              Rcpp::NumericVector mu,
                              int maxit,
                              double tol, bool intercept);

RcppExport SEXP _bbssl_bbssl_optimize_cpp(SEXP ySEXP, SEXP XSEXP,
                                          SEXP weightsSEXP, SEXP sigma2SEXP,
                                          SEXP lambda0SEXP, SEXP lambda1SEXP,
                                          SEXP thetaSEXP, SEXP muSEXP,
                                          SEXP maxitSEXP, SEXP tolSEXP,
                                          SEXP interceptSEXP) {
  BEGIN_RCPP
  Rcpp::traits::input_parameter<Rcpp::NumericVector>::type y(ySEXP);
  Rcpp::traits::input_parameter<Rcpp::NumericMatrix>::type X(XSEXP);
  Rcpp::traits::input_parameter<Rcpp::NumericVector>::type weights(weightsSEXP);
  Rcpp::traits::input_parameter<double>::type sigma2(sigma2SEXP);
  Rcpp::traits::input_parameter<double>::type lambda0(lambda0SEXP);
  Rcpp::traits::input_parameter<double>::type lambda1(lambda1SEXP);
  Rcpp::traits::input_parameter<double>::type theta(thetaSEXP);
  Rcpp::traits::input_parameter<Rcpp::NumericVector>::type mu(muSEXP);
  Rcpp::traits::input_parameter<int>::type maxit(maxitSEXP);
  Rcpp::traits::input_parameter<double>::type tol(tolSEXP);
  Rcpp::traits::input_parameter<bool>::type intercept(interceptSEXP);
  return Rcpp::wrap(bbssl_optimize_cpp(y, X, weights, sigma2, lambda0,
                                      lambda1, theta, mu, maxit, tol, intercept));
  END_RCPP
}

static const R_CallMethodDef CallEntries[] = {
  {"_bbssl_bbssl_optimize_cpp", (DL_FUNC) &_bbssl_bbssl_optimize_cpp, 11},
  {NULL, NULL, 0}
};

RcppExport void R_init_bbssl(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
