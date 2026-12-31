#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
NumericMatrix checked_matrix(SEXP g){
  if(!Rf_isMatrix(g)) stop("Expected matrix");
  if(TYPEOF(g)==INTSXP){
    IntegerMatrix x(g);
    NumericMatrix out(x.nrow(),x.ncol());
    for(R_xlen_t i=0;i<x.size();++i){
      int v=x[i];
      if(v<0||v>2) stop("Invalid genotype");
      out[i]=v;
    }
    return out;
  }
  if(TYPEOF(g)!=REALSXP) stop("Invalid type");
  NumericMatrix x(g);
  for(double v:x) if(v!=0 && v!=1 && v!=2) stop("Invalid genotype");
  return x;
}
