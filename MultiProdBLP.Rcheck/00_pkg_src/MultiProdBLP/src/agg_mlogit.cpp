#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]

NumericMatrix AggMNL(NumericVector const& y, NumericMatrix const& Xbeta){

  // Adapted from llmnl in Bayesm & Wayne Taylor 9/7/2014
  // Evaluates the multinomial logit model of chosen alternatives.
  // Import a vector of firm index and choice probs.
  // Result is the aggregated prob. over firms.
  int k = y.size();
  int n = Xbeta.nrow();
  int firm = max(y);
  NumericMatrix Axb(n,firm);

  for(int i = 0; i<n;i++){
    for(int j = 0; j<k;j++){
    int yint = y[j] - 1;
    Axb(i,yint) = Axb(i,yint) + Xbeta(i,j);
    }
  }
  return(Axb);
}
