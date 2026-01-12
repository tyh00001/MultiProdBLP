#Pass Epsilon and return epsilon.
# Draw unobs. demand shocks. The variables are indexed as Xi_{jtm}.
# Prior is N(0,10^2)
# Don't normalize outside option.
# Include dimk1 = total products.
drawAlpha4 = function( runs = l, temperature = 1, dimk1,
                       beta0,  Xi0,  choice = choice,  Sigma_J0 =matrix(10^2), rho,
                       attributes.X, menu0, mixture = .05,Adaptive = F,
                       case = 0){
  accept.rule = runif(n = 1)
  #accept.rule =AcceptXi
  dimK =  length(Xi0)
  #library(MASS)
  #  print(Sigma_J0[1,1])
  #  accept.rule = runif(n = dimK)
  Xi1 =  matrix( rnorm(n = dimK,mean = 0,sd = 1), nrow = 1)

  # VarX = 10^2
  #Proposal.
  if (Adaptive == TRUE){
    if (runs<= 2*dimk1){
            Xi1 =  Xi0  +  sqrt(0.1^2/dimK )*Xi1
      #Xi1 = Xi0   +  mvrnorm(1, mu = rep(0,dimK), Sigma =(diag(0.1^2/dimk1,dimK)))
    } else if (runs> 2*dimk1){
      random.mix = runif(1)
      #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
      if (random.mix>= mixture){
        Xi1 =  Xi0  +  sqrt(2.38^2/dimK *Sigma_J0[1,1])*Xi1
        #Xi1 = Xi0  +  mvrnorm(1, mu = rep(0,dimK),  Sigma = diag(2.38^2/dimk1* Sigma_J0[1,1],dimK))
      } else{
        Xi1 =  Xi0  +  sqrt(0.1^2/dimK )*Xi1
        # Xi1 = Xi0  +  mvrnorm(1, mu = rep(0,dimK),  Sigma = diag(0.1^2/dimk1,dimK))

        }
    }
  } #else if (Adaptive != TRUE){
  else{
    # Xi1 =   Xi0  +   Xi1 *sqrt(Sigma_J0[1,1])*rho
    Xi1 =   Xi0  +   Xi1 *sqrt(Sigma_J0[1,1]*rho)
    #Xi1 =  Xi0 +  matrix(mvrnorm(1, mu = rep(0,dimK), Sigma =diag(Sigma_J0[1,1]*rho,dimK)),nrow=1)
  }


  #  alpha1 = alpha0  - matrix(Xi0 ,nrow=1)  + matrix(Xi1 ,nrow = 1)
  #Might exist some errors here...
  choice.prob = function(a){
    exp_U = myMNL(x = beta0,y = attributes.X ,z = a)
    #exp_U = exp(b%*%attributes.X + alphaj)
    Ly.b = exp_U/rowSums(exp_U)
    #print(head(Ly.b))
    if (case == 3){
      #Use aggregated prob. by a vector mapping products to firms.
      #debug(agg.share.prob)
      Ly.b = AggMNL(y = menu0, Xbeta = Ly.b)
      #print(head(Ly.b))
    }
    #Chosen prob.
    Ly.b = mnl(Xbeta = Ly.b, y = choice)
    return(log(Ly.b))
  }
  Ly.b1 = choice.prob(matrix(Xi1,nrow=1))

  #Why the LL passed as llPr0 is different from the same calculation here?
  Ly.b0 = choice.prob(matrix(Xi0,nrow=1))
  #Update as a block.
  dxi = -.5*((sum(Xi1^2)-sum(Xi0^2)))/Sigma_J0[1,1]

  # dxi = -.5*(Xi1^2-Xi0^2)/Sigma_J0[1,1]
  # dxi = -.5*(Xi1^2-Xi0^2)/100
  #F = sum((Ly.b1 )) -sum((llPr0 )) + dxi
  F = sum(Ly.b1 ) -sum(Ly.b0 ) + dxi
   F = ifelse(is.infinite(F) | is.na(F) | is.nan(F), -1e8, no = F)
  TrueOrFalse =   (log(accept.rule)<=temperature*F)
  #print(do.call(sum,TrueOrFalse))
  #print( F)
  #Update beta0 if accept new draws.
  #acc.rate =   sum(TrueOrFalse ))/dim_T)
  #print(unlist(acc.rate))
  acc.rate = mean(TrueOrFalse)
  #print(acc.rate)
  #How to rewrite this?
  # alpha0 = lapply(1:dim_T, function(i)
  #   swaps(alpha0[[i]],alpha1[[i]],TrueOrFalse[[i]]))
  #
  # print(dim(alpha0[[1]]))


  newXi0 =   swaps(Xi0 ,Xi1 ,TrueOrFalse)
  epsilon_J0 =   matrix(c(newXi0),nrow=1)
  #  alpha0 = alpha0  - matrix(Xi0,nrow=1)  + epsilon_J0
  #  Ly.b0 = choice.prob(newXi0)

  return(list(Xi0 = newXi0, epsilon_J0=epsilon_J0, llPr0 = Ly.b0, acc.rate = acc.rate))
}
