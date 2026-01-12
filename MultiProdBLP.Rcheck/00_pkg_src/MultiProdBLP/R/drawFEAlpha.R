#Pass Epsilon and return epsilon.
# Draw unobs. demand shocks. The variables are indexed as Xi_{jtm}.
# Prior is N(0,10^2)
# Don't normalize outside option.
#This version includes Lapply over time and mkt.
# Xi1 will also draw the outside option.
#  Use largeX = TRUE if the matrix of attributes varies by individuals.

drawFEAlpha = function( runs = l, temperature = 1, dummyVar, alpha0, normPrior = F,
                       beta0,  Xi0,  choice = choice,  Sigma_J0 =matrix(10^2), rho,
                       attributes.X, menu0, mixture = .05,Adaptive = T, largeX = FALSE,
                       case = 0, constrained = T, llPr0 ,tuneAda = 0.1){
  accept.rule = runif(n = 1)
  #accept.rule =AcceptXi
  dimK =   length(Xi0)
  #Proposal.
  if (Adaptive == TRUE){
    if (runs<= 2*dimK){
      #      Xi1 =  Xi0  +  sqrt(0.1^2/dimK )*Xi1
      Xi1 = Xi0 + rnorm(dimK, mean = 0, sd =sqrt(tuneAda^2/dimK))
    } else if (runs> 2*dimK){
      random.mix = runif(1)
      #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
      if (random.mix>= mixture){
        #Xi1 =  Xi0  +  sqrt(2.38^2/dimK *Sigma_J0[1,1])*Xi1
        Xi1 = Xi0 + rnorm(dimK, mean = 0, sd =sqrt(2.38^2/dimK* Sigma_J0[1,1]))
      } else{
        Xi1 = Xi0 + rnorm(dimK, mean = 0, sd =sqrt(tuneAda^2/dimK))
      }
    }
  } #else if (Adaptive != TRUE){
  else{
    # Xi1 =   Xi0  +   Xi1 *sqrt(Sigma_J0[1,1])*rho
     Xi1 =   Xi0  +   rnorm(dimK, mean = 0, sd =1)*sqrt(Sigma_J0[1,1]*rho)
  }
 if (constrained) Xi1[1,1] = Xi0[1,1] = 0

    alpha1 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i)
        alpha0[[k]][[i]]  + (matrix(Xi1 ,nrow=1)  -
                    matrix(Xi0 ,nrow = 1)) %*%dummyVar[[k]][[i]]))
  #Might exist some errors here...
  choice.prob = function(a,b,ch,X,m){
#    exp_U = myMNL(x = b,y = X ,z = a)

  if (largeX == FALSE) exp_U = myMNL(x = b,y = X ,z = a)
    else exp_U = myMNL2(x = b, att =  X ,z = a)


    #exp_U = exp(b%*%attributes.X + alphaj)
    Ly.b = exp_U/rowSums(exp_U)
    #print(head(Ly.b))
    if (case == 3){
      #Use aggregated prob. by a vector mapping products to firms.
      #debug(agg.share.prob)
      Ly.b = AggMNL(y = m, Xbeta = Ly.b)
      #print(head(Ly.b))
    }
    #Chosen prob.
    Ly.b = mnl(Xbeta = Ly.b, y = ch)
    return(log(Ly.b))
  }
  Ly.b1 =   lapply(1:markets, function(k)
    lapply(1:dim_T, function(i) choice.prob(a = matrix(alpha1[[k]][[i]],nrow=1), m = menu0[[k]][[i]],
           b = beta0[[k]][[i]], ch = choice[[k]][[i]], X = attributes.X[[k]][[i]])))

  #Why the LL passed as llPr0 is different from the same calculation here?
  # Ly.b0 =  lapply(1:markets, function(k)
  #   lapply(1:dim_T, function(i) choice.prob(a = matrix(alpha0[[k]][[i]],nrow=1), m = menu0[[k]][[i]],
  #     b = beta0[[k]][[i]], ch = choice[[k]][[i]], X = attributes.X[[k]][[i]])))
  #
  # #Update as a block.
  #tmp1 = unlist(Xi1)
  #tmp0 = unlist(Xi0)
  #dxi = -.5*((sum(tmp1^2)-sum(tmp0^2)))/Sigma_J0[1,1]
  if (normPrior & constrained) dxi = -.5*((sum(Xi1[-1]^2)-sum(Xi0[-1]^2)))/100
  else if (normPrior & !constrained) dxi = -.5*((sum(Xi1^2)-sum(Xi0^2)))/100
  else dxi = 0
  # dxi = -.5*(Xi1^2-Xi0^2)/Sigma_J0[1,1]
  # dxi = -.5*(Xi1^2-Xi0^2)/100
  #F = sum((Ly.b1 )) -sum((llPr0 )) + dxi
  F = sum(unlist(Ly.b1)) -sum(unlist( llPr0 )) + dxi
   F = ifelse(is.infinite(F) | is.na(F) | is.nan(F), -1e8, no = F)
  TrueOrFalse =   (log(accept.rule)<=temperature*F)
  #print(do.call(sum,TrueOrFalse))
  #print( F)
  #Update beta0 if accept new draws.
  #acc.rate =   sum(TrueOrFalse ))/dim_T)
  #print(unlist(acc.rate))
  acc.rate = mean(TrueOrFalse)
  if (TrueOrFalse ==T){
    return(list(alpha0 = alpha1, Xi0=Xi1, ll =  Ly.b1,acc.rate = acc.rate))
  } else {
    return(list(alpha0 = alpha0, Xi0=Xi0, ll =  llPr0,acc.rate = 0))
  }
}
