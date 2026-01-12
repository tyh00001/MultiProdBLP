
#include <RcppArmadillo.h>
// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
arma::mat myMNL4(arma::mat x, Rcpp::List att, arma::mat z){
  int n = x.n_rows;
  int p = z.n_cols;
  arma::mat out(n,p);
  for (int i=0; i < n; i++) {
    arma::mat tmp_y = att[i];
    out.row(i) = x.row(i)*tmp_y + z;
  }
  return(exp(out));
}


