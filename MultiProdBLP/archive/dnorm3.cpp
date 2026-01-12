#include <RcppArmadillo.h>

// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
arma::vec dmvnrm_arma3(arma::mat x,  
                      arma::mat mean,  
                      arma::mat sigma, 
                      bool logd = true) { 
  int n = x.n_rows;
  arma::vec out(n);
  arma::mat rooti = arma::trans(arma::inv(trimatu(arma::chol(sigma))));
 
  for (int i=0; i < n; i++) {
    arma::vec z = rooti * arma::trans( x.row(i) - mean.row(i)) ;    
    out(i)      =  - 0.5 * arma::sum(z%z) ;     
    
  }  
  
  if (logd == false) {
    out = exp(out);
  }
  return(out);
}
