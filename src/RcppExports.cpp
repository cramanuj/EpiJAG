// Native interface for the historical score kernel.
// Regenerate with Rcpp::compileAttributes() if signatures change.
#include <RcppArmadillo.h>
#include <R_ext/Rdynload.h>

// joint_test1
SEXP joint_test1(const arma::mat Yhat, const arma::mat Z,
                 const arma::mat MG, const arma::mat B,
                 const arma::mat C, const arma::mat V);
RcppExport SEXP _EpiJAG_joint_test1(SEXP y, SEXP z, SEXP mg, SEXP b, SEXP c, SEXP v) {
    BEGIN_RCPP
    Rcpp::RNGScope scope;
    return joint_test1(Rcpp::as<arma::mat>(y), Rcpp::as<arma::mat>(z),
                       Rcpp::as<arma::mat>(mg), Rcpp::as<arma::mat>(b),
                       Rcpp::as<arma::mat>(c), Rcpp::as<arma::mat>(v));
    END_RCPP
}

static const R_CallMethodDef CallEntries[] = {
    {"_EpiJAG_joint_test1", (DL_FUNC) &_EpiJAG_joint_test1, 6},
    {NULL, NULL, 0}
};
RcppExport void R_init_EpiJAG(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
