// [[Rcpp::depends(RcppParallel)]]
#include <Rcpp.h>
#include <RcppParallel.h>
using namespace Rcpp;
using namespace RcppParallel;
// Workers access only preallocated numeric buffers; no R API or RNG in threads.
struct SNPWorker : public Worker {
  const RMatrix<double> x,g,a;
  const RVector<double> w,r;
  RMatrix<double> out;
  int mode;
  SNPWorker(NumericMatrix x_,NumericMatrix g_,NumericMatrix a_,NumericVector w_,NumericVector r_,NumericMatrix o_,int m)
    :x(x_),g(g_),a(a_),w(w_),r(r_),out(o_),mode(m) {}
  void operator()(std::size_t begin,std::size_t end) {
    for(std::size_t j=begin;j<end;++j) {
      if(mode==0) {
        for(std::size_t k=0;k<x.ncol();++k) {
          double s=0; for(std::size_t i=0;i<g.nrow();++i) s+=x(i,k)*w[i]*g(i,j);
          out(k,j)=s;
        }
      } else {
        double s=0;
        for(std::size_t i=0;i<g.nrow();++i) {
          if(mode==2) s+=g(i,j)*r[i];
          else {
            double u=g(i,j);
            for(std::size_t k=0;k<x.ncol();++k) u-=x(i,k)*a(k,j);
            s+=w[i]*u*u;
          }
        }
        out(0,j)=s;
      }
    }
  }
};
// [[Rcpp::export]]
NumericMatrix fm_parallel_local(NumericMatrix x,NumericVector w,NumericMatrix g,
                                NumericMatrix a,NumericVector r,int mode) {
  if(mode<0||mode>2||g.nrow()<1||g.ncol()<1) stop("Invalid mode/genotype dimensions");
  if(mode!=2 && (x.nrow()!=g.nrow()||w.size()!=g.nrow()||x.ncol()<1)) stop("Invalid weighted design");
  if(mode==1 && (a.nrow()!=x.ncol()||a.ncol()!=g.ncol())) stop("Invalid projection matrix");
  if(mode==2 && r.size()!=g.nrow()) stop("Invalid residual length");
  for(double v:g) if(!R_finite(v)) stop("Nonfinite genotype");
  if(mode!=2) {
    for(double v:x) if(!R_finite(v)) stop("Nonfinite design");
    for(double v:w) if(!R_finite(v)||v<=0) stop("Invalid weights");
  }
  if(mode==1) for(double v:a) if(!R_finite(v)) stop("Nonfinite projection");
  if(mode==2) for(double v:r) if(!R_finite(v)) stop("Nonfinite residual");
  NumericMatrix out(mode==0?x.ncol():1,g.ncol());
  SNPWorker worker(x,g,a,w,r,out,mode);
  parallelFor(0,g.ncol(),worker,8);
  return out;
}
