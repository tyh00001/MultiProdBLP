// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::export]]
arma::mat myMNL_bak1(const arma::mat& x, const arma::mat& y, const arma::mat& z) {
  // 1. Pass by reference (const &) avoids copying input data
  // 2. Matrix multiplication is handled by high-performance BLAS (like OpenBLAS or MKL)
  arma::mat out = x * y;

  // 3. Broadcast addition
  out.each_row() += z.row(0);

  // 4. Parallelized Softmax Stabilization
  int n = out.n_rows;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n > 1000)
#endif
  for(int i = 0; i < n; ++i) {
    // Armadillo's .max() and subtraction are efficient
    out.row(i) -= out.row(i).max();
  }

  // 5. Fast Element-wise Exponentiation
  // Instead of 'out = arma::exp(out)', using 'arma::exp' directly on the
  // existing matrix can sometimes be further optimized by the compiler
  // via template expressions.

  return arma::exp(out);

    // Normalize to get probabilities
  //arma::colvec row_sum = arma::sum(out, 1);   // n × 1
  //out.each_col() /= row_sum;

}

