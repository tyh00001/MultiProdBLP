
#include "RcppArmadillo.h"
#include <Rcpp.h>
using namespace Rcpp;

// via the depends attribute we tell Rcpp to create hooks for
// RcppArmadillo so that the build process will know what to do
//
// [[Rcpp::depends(RcppArmadillo)]]

// simple example of creating two matrices and
// returning the result of an operatioon on them
//
// via the exports attribute we tell Rcpp to make this function
// available from R
//
// [[Rcpp::export]]
arma::mat myMNL1(arma::mat x, arma::mat y, arma::mat z){
  int n = x.n_rows;
  int p = y.n_cols;
  arma::mat tmp_out = x*y;
  arma::mat out(x.n_rows,p);
  for (int i=0; i < n; i++) {
    for (int j=0; j < p; j++) {
        out.at(i, j) = tmp_out(i, j)   + z(0,j);
    }
  }
  return(exp(out));
}
