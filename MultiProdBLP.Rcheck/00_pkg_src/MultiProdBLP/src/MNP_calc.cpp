// -*- mode: C++; c-indent-level: 4; c-basic-offset: 4; indent-tabs-mode: nil; -*-

// we only include RcppArmadillo.h which pulls Rcpp.h in for us
#include "RcppArmadillo.h"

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
arma::mat myMNL(arma::mat x, arma::mat y, arma::mat z){
  //int n = x.n_rows;
  //int p = y.n_cols;
  arma::mat tmp_out = x*y;
  arma::mat out(x.n_rows,y.n_cols);

  // Add z (broadcast row-wise)
  out.each_row() += z.row(0);

  // Softmax stabilization: subtract row-wise max
  arma::colvec row_max = arma::max(out, 1);   // n × 1
  out.each_col() -= row_max;

  // Exponentiate
  out = arma::exp(out);


  //for (int i=0; i < n; i++) {
  //  for (int j=0; j < p; j++) {
  //      out.at(i, j) = tmp_out(i, j)   + z(0,j);
  //  }
  //}
  //return(exp(out));
  // Normalize to get probabilities
  //arma::colvec row_sum = arma::sum(out, 1);   // n × 1
  //out.each_col() /= row_sum;


  return out;
}


