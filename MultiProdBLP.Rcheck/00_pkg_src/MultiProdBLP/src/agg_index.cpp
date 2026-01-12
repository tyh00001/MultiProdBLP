#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]

NumericVector AggChoiceIndex(NumericVector const& y, NumericVector const& z){

  // Adapted from llmnl in Bayesm & Wayne Taylor 9/7/2014
  // Evaluates the multinomial logit model of chosen alternatives.
  // Import a vector of firm index and choice probs.
  // Result is the aggregated prob. over firms.
  int n = z.size();
  NumericVector Axb(n);
  for(int i = 0; i<n;i++){
    int zint = z[i] - 1;
    Axb[i] = y[zint];
  }
  return(Axb);
}
