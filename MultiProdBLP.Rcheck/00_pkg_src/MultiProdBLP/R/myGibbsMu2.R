
myGibbsMu2.draw =
  function(bigD, y, prior_mu){
    #We know D, have draws of betas and priors.

    #My variance function.

    #library(MCMCpack)

    D = bigD
    #Y is a matrix.
    dx = dim(y)
    K = dx[2]
    N = dx[1]

    ### Prior for mu

    S = diag(10^2,K)
    mu_h = prior_mu

    #      S_1 = solve(chol2inv(chol(S)) + N*solve(D))

    S_1 = solve(solve(S) + N*solve(D))

    #mu_1 = S_1%*%(chol2inv(chol(S))%*%mu_h + N*solve(D)%*%(colMeans(y)))
    #mu_1 = S_1%*%(chol2inv(chol(S))%*%mu_h + N*solve(D)%*%(colMeans(y)))
    mu_1 = S_1%*%(solve(S)%*%mu_h + N*solve(D)%*%(colMeans(y)))
    #mu_1 = S_1%*%(solve(D)%*%(colSums(y)))

    Mu = mvrnorm(1, mu = mu_1, Sigma = S_1)

    return(Mu)
  }
