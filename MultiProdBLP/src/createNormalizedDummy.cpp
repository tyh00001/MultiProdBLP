
#include <RcppArmadillo.h>
// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
arma::mat createNormalizedDummy(arma::mat x, int p){
  int n = x.n_rows;
  arma::mat out(n, p);
  out.zeros();
  for (int i=0; i < n; i++) {
    for (int j=1; j < p; j++) {
      int  l = j + 1;
      if (x.at(i,0) == l){
        out.at(i,j) = 1;
        //break;
    }
   }
  }

  return(out);
}


