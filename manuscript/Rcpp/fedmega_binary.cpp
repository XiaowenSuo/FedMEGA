#define ARMA_64BIT_WORD
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;

// Matrix-free binary Step 2 kernel. No N x N matrix is formed.
// [[Rcpp::export]]
List fm_step2_cpp(const List& X, const List& Y, const List& W, NumericVector tau) {
  int J = X.size();
  if (J < 1 || Y.size()!=J || W.size()!=J || tau.size()!=2) stop("Invalid Step 2 lists.");
  arma::mat H;
  arma::vec b;
  std::vector<arma::vec> D(J), yy(J);
  std::vector<arma::mat> xx(J);
  for (int j=0;j<J;++j) {
    xx[j] = as<arma::mat>(X[j]); yy[j] = as<arma::vec>(Y[j]);
    arma::vec w = as<arma::vec>(W[j]);
    if ((int)yy[j].n_elem != (int)xx[j].n_rows || (int)w.n_elem != (int)xx[j].n_rows) stop("Inconsistent Step 2 dimensions.");
    D[j] = 1.0 / arma::clamp(tau[1] + tau[0] / w, 1e-4, arma::datum::inf);
    arma::mat xd = xx[j].each_col() % D[j];
    arma::mat hj = xx[j].t() * xd;
    arma::vec bj = xx[j].t() * (D[j] % yy[j]);
    if (j==0) { H=hj; b=bj; } else { H+=hj; b+=bj; }
  }
  H = arma::symmatu(H);
  arma::vec alpha = arma::solve(H,b,arma::solve_opts::likely_sympd);
  arma::mat K = arma::zeros<arma::mat>(H.n_rows,H.n_cols);
  double ypapy=0.0, trace_sum=0.0;
  std::vector<arma::vec> r(J), eta(J);
  for (int j=0;j<J;++j) {
    r[j] = D[j] % (yy[j] - xx[j]*alpha);
    ypapy += arma::dot(r[j],r[j]);
    trace_sum += arma::accu(D[j]);
    arma::mat xd2 = xx[j].each_col() % arma::square(D[j]);
    K += xx[j].t()*xd2;
  }
  arma::mat HinvK = arma::solve(H,K,arma::solve_opts::likely_sympd);
  double tr = trace_sum - arma::trace(HinvK);
  arma::vec t = arma::zeros<arma::vec>(H.n_rows);
  for (int j=0;j<J;++j) t += xx[j].t()*(D[j]%r[j]);
  arma::vec a = arma::solve(H,t,arma::solve_opts::likely_sympd);
  double ai=0.0;
  List d_out(J), r_out(J), eta_out(J);
  for (int j=0;j<J;++j) {
    arma::vec e = r[j]-xx[j]*a;
    ai += arma::dot(D[j]%e,e);
    arma::vec et = yy[j] - tau[0]*(r[j]/as<arma::vec>(W[j]));
    d_out[j]=wrap(D[j]); r_out[j]=wrap(r[j]); eta_out[j]=wrap(et);
  }
  return List::create(_["alpha"]=alpha, _["eta"]=eta_out, _["D"]=d_out,
                      _["PY"]=r_out, _["trace"]=tr, _["YPAPY"]=ypapy,
                      _["score"]=ypapy-tr, _["AI"]=ai);
}


// Single-client kernels: never combine sites or bypass the aggregation layer.
static void check_design(const arma::mat& x, const arma::vec& w) {
  if (!x.n_rows || !x.n_cols || w.n_elem != x.n_rows ||
      !x.is_finite() || !w.is_finite() || arma::any(w <= 0))
    stop("Invalid local weighted design.");
}
// [[Rcpp::export]]
arma::mat fm_step3_design_cpp(const arma::mat& x, const arma::vec& w) {
  check_design(x,w);
  return x.t() * (x.each_col() % w);
}
// [[Rcpp::export]]
arma::mat fm_step3_cross_cpp(const arma::mat& x, const arma::vec& w,
                            const arma::mat& g) {
  check_design(x,w);
  if (g.n_rows != x.n_rows || !g.n_cols || !g.is_finite())
    stop("Invalid local genotype block.");
  return x.t() * (g.each_col() % w);
}
// a is p x block_size, including when block_size is one.
// [[Rcpp::export]]
arma::vec fm_step3_quadratic_cpp(const arma::mat& x, const arma::vec& w,
                                const arma::mat& g, const arma::mat& a) {
  check_design(x,w);
  if (g.n_rows != x.n_rows || !g.n_cols || a.n_rows != x.n_cols ||
      a.n_cols != g.n_cols || !g.is_finite() || !a.is_finite())
    stop("Invalid local projection dimensions or values.");
  arma::mat u = g - x*a;
  return arma::sum(u % (u.each_col() % w),0).t();
}
// [[Rcpp::export]]
arma::vec fm_step3_score_cpp(const arma::mat& g, const arma::vec& rho) {
  if (!g.n_rows || !g.n_cols || rho.n_elem != g.n_rows ||
      !g.is_finite() || !rho.is_finite()) stop("Invalid local score inputs.");
  return g.t()*rho;
}
