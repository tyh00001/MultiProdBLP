#Pass Epsilon and return epsilon.
# Draw unobs. demand shocks. The variables are indexed as Xi_{jtm}.
# Prior is N(0,10^2)
# Don't normalize outside option.
#This version includes Lapply over time and mkt.
# Xi1 will also draw the outside option.
#  Use largeX = TRUE if the matrix of attributes varies by individuals.

drawFE_IV = function( runs = l, temperature = 1, dummyVar, alpha0, normPrior = F,
                       beta0,  Xi0,  choice = choice,  Sigma_J0 =matrix(10^2), rho,
                       attributes.X, menu0, mixture = .05, colZ,
                       Adaptive = T, largeX = FALSE, matrixZ, res0,
                       llPr0 = llPr0,
                       case = 0, constrained = T, tuneAda = 0.1){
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
# if (constrained) Xi1[1,1] = Xi0[1,1] = 0

  res1 = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i)
      (matrixZ[[k]][[i]][,1] - Xi1%*%t(matrixZ[[k]][[i]][,2:colZ[[k]][[i]]]))))

 attributes.X1 = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l)
      loopListC(x = matrix(c(0,res1[[j]][[l]]),nrow = 1)
                ,att = attributes.X[[j]][[l]], n = dim_N,
                l = nrow(attributes.X[[1]][[1]][[1]]) )))

    # alpha1 =  lapply(1:markets, function(k)
    #   lapply(1:dim_T, function(i)
    #     alpha0[[k]][[i]]  + (matrix(Xi1 ,nrow=1)  -
    #                 matrix(Xi0 ,nrow = 1)) %*%dummyVar[[k]][[i]]))
  #Might exist some errors here...
  choice.prob = function(a,b,ch,X,m){
#    Ly.b =  myMNL(x = b,y = X ,z = a)

  if (largeX == FALSE) Ly.b =  myMNL(x = b,y = X ,z = a)
    else Ly.b =  myMNL2(x = b, att =  X ,z = a)

    #exp_U = exp(b%*%attributes.X + alphaj)
    ##Ly.b = exp_U/rowSums(exp_U)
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
    lapply(1:dim_T, function(i)
      choice.prob(a = matrix(alpha0[[k]][[i]],nrow=1),
                  m = menu0[[k]][[i]],
                  b = beta0[[k]][[i]],
                  ch = choice[[k]][[i]],
                  X = attributes.X1[[k]][[i]])))

  #Why the LL passed as llPr0 is different from the same calculation here?
  # Ly.b0 =  lapply(1:markets, function(k)
  #   lapply(1:dim_T, function(i) choice.prob(a = matrix(alpha0[[k]][[i]],nrow=1), m = menu0[[k]][[i]],
  #     b = beta0[[k]][[i]], ch = choice[[k]][[i]], X = attributes.X[[k]][[i]])))

  ###Contributions from new etas.
  ### Coefficients of instruments are updated by improper uniform priors.
  dxi = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i)
      -.5*((sum(res1[[k]][[i]]^2)-sum(res0[[k]][[i]]^2)))/Sigma_J0[1,1]))
  F = sum(unlist(Ly.b1)) -sum(unlist(llPr0 )) + sum(unlist(dxi))

  F = ifelse(is.infinite(F) | is.na(F) | is.nan(F), -1e8, no = F)

  TrueOrFalse =   (log(accept.rule)<=temperature*F)
  acc.rate = mean(TrueOrFalse)

  if (TrueOrFalse ==T | sum(TrueOrFalse)!= 0){
    sigma_eta = MultiProdBLP::myGibbsD.draw(c(rep(0,1)),matrix(unlist(res1), ncol = 1))
    return(list(res0 = res1, Xi0=Xi1, acc.rate = acc.rate,
                newEta = matrix(sigma_eta),
                newX = attributes.X1, ll = Ly.b1))
  } else {
    return(list(res0 = res0, Xi0=Xi0, acc.rate = 0,
                newEta = matrix(Sigma_J0[1,1]) ,
                newX = attributes.X, ll = llPr0))
  }
}
