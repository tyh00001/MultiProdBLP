
#include <RcppArmadillo.h>
// [[Rcpp::depends("RcppArmadillo")]]
// [[Rcpp::export]]
arma::mat myMNL2(arma::mat x, Rcpp::List att, arma::mat z){
  int n = x.n_rows;
  int p = z.n_cols;
  arma::mat out(n,p);
  for (int i=0; i < n; i++) {
    arma::mat tmp_y = att[i];
    out.row(i) = x.row(i)*tmp_y + z;
  }
  for(int i = 0; i < n; ++i) {
    // Armadillo's .max() and subtraction are efficient
    out.row(i) -= out.row(i).max();
  }


  // Fast Element-wise Exponentiation
  out = arma::exp(out);

  // Normalize to get probabilities using row sums
  // Calculate a column vector where each element is the sum of a row
  arma::colvec row_sums = arma::sum(out, 1);

  // Divide each row of 'out' by its corresponding sum in 'row_sums'
  out.each_col() /= row_sums;

  return out;
}


