
#include <RcppArmadillo.h>
// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
double  movingAvg(double  m, double  x, double  n){
  return(m + (x-m)/n);
}


