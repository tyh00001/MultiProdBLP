#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

//' Optimized Batch Wrapper for drawBeta
//' This replaces the nested lapply(1:markets, function(m) lapply(1:dim_T, ...))
// [[Rcpp::export]]
List fast_drawBeta_batch(List coeff_randomBeta, // Nested list [[m]][[t]]
                         List choice0,          // Nested list [[m]][[t]]
                         List llPr0,            // Nested list [[m]][[t]]
                         List alpha_j0,         // Nested list [[m]][[t]]
                         List attributes_X,     // Nested list [[m]][[t]]
                         List menus,            // Nested list [[m]][[t]]
                         double rho_val,        // rho[6]
                         arma::mat largeX, 
                         arma::mat largeZ,
                         arma::mat mu,          // pre-converted matrix
                         arma::mat fixedBeta,
                         arma::mat bigD,
                         int runs,
                         int case_val,          // integer/logical case
                         bool Adaptive) {

    int markets = coeff_randomBeta.size();
    List out_theta_draw(markets);

    for (int m = 0; m < markets; ++m) {
        List sub_coeff = coeff_randomBeta[m];
        int dim_T = sub_coeff.size();
        List out_market_m(dim_T);

        for (int t = 0; t < dim_T; ++t) {
            // 1. Extract the specific elements for this market-time pair
            // We use as<>() to convert R objects to Armadillo types
            arma::mat current_coeff = as<arma::mat>(sub_coeff[t]);
            arma::mat current_choice = as<arma::mat>(choice0[m][t]);
            arma::mat current_Ly = as<arma::mat>(llPr0[m][t]);
            arma::mat current_Xi = as<arma::mat>(alpha_j0[m][t]);
            arma::mat current_attr = as<arma::mat>(attributes_X[m][t]);
            arma::mat current_menu = as<arma::mat>(menus[m][t]);

            // 2. Call the core DrawBeta logic
            // NOTE: Replace 'MultiProdBLP::drawBeta_internal' with the actual 
            // name of the C++ function in your source code.
            out_market_m[t] = MultiProdBLP::drawBeta(
                current_coeff,
                current_choice,
                current_Ly,
                current_Xi,
                1.0,           // temperature
                rho_val,
                largeX,
                largeZ,
                (t + 1),       // dim_T (compensating for 0-indexing)
                current_menu,
                mu,
                fixedBeta,
                bigD,
                (m + 1),       // markets (compensating for 0-indexing)
                current_attr,
                case_val,
                Adaptive,
                runs
            );
        }
        out_theta_draw[m] = out_market_m;
    }

    return out_theta_draw;
}