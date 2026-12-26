#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// [[Rcpp::init]]
void my_package_init(DllInfo *dll) {
    R_forceSymbols(dll, TRUE);
}
