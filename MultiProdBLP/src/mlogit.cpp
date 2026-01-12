#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]

NumericVector mnl(NumericVector const& y, NumericMatrix const& Xbeta){

  // Adapted from llmnl in Bayesm & Wayne Taylor 9/7/2014
  // Evaluates the multinomial logit model of chosen alternatives.

  int n = y.size();
  NumericVector xby(n);

  for(int i = 0; i<n;i++){
    int yint = y[i] - 1;
    xby[i] = Xbeta(i,yint);
  }
  return(xby);
}
