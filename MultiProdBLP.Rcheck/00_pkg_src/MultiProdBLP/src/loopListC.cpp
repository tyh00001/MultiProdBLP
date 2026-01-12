
#include <RcppArmadillo.h>
// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
Rcpp::List loopListC(arma::mat x, Rcpp::List att, int n,int l){
  //int n = x.n_rows;
  int p = l - 1;
  Rcpp::List att2 = clone(att);
  for (int i=0; i < n; i++) {
    arma::mat tmp_y = att[i];
    tmp_y.row(p) = x;
    att2[i] = tmp_y;
  }
  return(att2);
}


