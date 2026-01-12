myGibbsMu.draw =
  function(bigD, y, priorD = NULL, priorMu = NULL ){
    #We know D, have draws of betas and priors.
    #My variance function.
    #library(MCMCpack)
    #library(MASS)
    D = bigD
    #Y is a matrix.
    dx = dim(y)
    K = dx[2]
    N = dx[1]

    ### Prior for mu by default.
    if (is.null(priorMu)){
      mu_h = rep(0,K)
    } else mu_h = priorMu
    if (is.null(priorD)){
      S = diag(10^2,K)
    } else S = priorD
    #      S_1 = solve(chol2inv(chol(S)) + N*solve(D))
    #invD = solve(D)
    #S_1 = solve(solve(S) + N*invD)

    invD = cholSolve(D)
    S_1 = cholSolve(cholSolve(S) + N*invD)

    #mu_1 = S_1%*%(chol2inv(chol(S))%*%mu_h + N*solve(D)%*%(colMeans(y)))
    #mu_1 = S_1%*%(chol2inv(chol(S))%*%mu_h + N*solve(D)%*%(colMeans(y)))
    #mu_1 = S_1%*%(solve(S)%*%mu_h + N*solve(D)%*%(colMeans(y)))

    #If mu_h is a zero vector, then mu_1 is reduced to the one below.
    mu_1 = S_1%*%(invD%*%(colSums(y)))

    mvrnormArma(1, mu = mu_1, Sigma = S_1)
    #return(Mu)
  }
#myGibbsD.draw = cmpfun(myGibbsMu.draw)
