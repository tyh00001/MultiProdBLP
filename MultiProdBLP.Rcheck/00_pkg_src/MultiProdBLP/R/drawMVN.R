myGibbsMu.draw =
  function(bigD, y, priorD = 10^2, priorMu = 0 ){
    #We know D, have draws of betas and priors.
    #My variance function.
    #library(MCMCpack)
    #library(MASS)
    D = bigD
    #Y is a matrix.
    dx = dim(y)
    K = dx[2]
    N = dx[1]

    ### Prior for mu

    S = diag(priorD,K)
    mu_h = rep(priorMu,K)

    #      S_1 = solve(chol2inv(chol(S)) + N*solve(D))
    invD = solve(D)
    S_1 = solve(solve(S) + N*invD)

    #mu_1 = S_1%*%(chol2inv(chol(S))%*%mu_h + N*solve(D)%*%(colMeans(y)))
    #mu_1 = S_1%*%(chol2inv(chol(S))%*%mu_h + N*solve(D)%*%(colMeans(y)))
    #mu_1 = S_1%*%(solve(S)%*%mu_h + N*solve(D)%*%(colMeans(y)))
    mu_1 = S_1%*%(invD%*%(colSums(y)))

    dMu = dmvnrm(x = X, mean = mu_1, sigma = S_1)
    #return(Mu)
  }
#myGibbsD.draw = cmpfun(myGibbsMu.draw)
