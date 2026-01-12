
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]

NumericVector  swapCpp(NumericVector x, NumericVector y, NumericVector z, LogicalVector q) {
  int n = q.size();
//  NumericVector  out = x;
  for(int i = 0; i < n; ++i) {
    if (q[i]==true){
      int a =  x[z[i]-1];
      int b =  x[y[i]-1];
      x[y[i]-1] = a;
      x[z[i]-1] = b;
    } 
  }
  return x;
}
