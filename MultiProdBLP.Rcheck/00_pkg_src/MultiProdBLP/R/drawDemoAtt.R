#Draw individual characteristics from known empirical distribution
# or parametric distributions.
# Z_i ~ some distribution with prior Z_i.
# Z_i only matter for beta_i = theta*Z_i + v_i.
# Posterior of Z_i | theta, v_i, beta_i, prior Z_i.
# ONLY SLOPE TERMS ARE UPDATED!!!!!

drawDemosAtt = function(
  coeff_theta0 , Z_0 , dim_T = Ts, rho = .23, alpha0, choice, att0,
  oldX, temperature = 1, varZ, largeX = largeX, menu0 = menus[[m]][[t]] ,
  case = 0, Adaptive = TRUE, runs = 0, mixture = .05){
  # print(var(coeff_theta0))
  accept.rule = runif(n = 1)
  # Z is a n x l matrix.
  #Proposed distribution.
  dm = dim(Z_0)
  dimN = dm[1]
  dimK = dm[2]

  #Current value.
  Z0 = Z_0

  #Proposed new draw.
  Z1 =  matrix(rnorm(dimN*dimK), ncol = dimK)
 # Z1 =  Z0 +  Z1
  # Update mu_1

  ###Random walk.
  ###08202017 Add adaptive MH here. See Roberts and Rosenthal (2008), p.3.
  #print(varZ)
  if (Adaptive == TRUE){
    if (runs<= 2*dimK) Z1 =  Z0 +  sqrt(0.1^2/dimK)*Z1
    if (runs> 2*dimK){
      random.mix = runif(1)
      if (random.mix>= mixture) Z1 =  Z0 +  sqrt(2.38^2/dimK)*Z1%*%chol(varZ)
     # if (random.mix>= mixture) Z1 =  Z0 +  sqrt(2.38^2/dimK)*Z1%*%chol(bigD)
      else  Z1 =  Z0 +  sqrt(0.1^2/dimK)*Z1
    }
  }
  else{
    #Andres's paper (2007) suggests draws around the mean value.
    # if (largeZ!= TRUE) Z1 =  Z0 +  sqrt(rho)*Z1%*%chol(bigD)
    # else Z1 =   mu + sqrt(rho)*Z1%*%chol(bigD) #Mu is a matrix.
  #  Z1 =  Z0 +  sqrt(rho)*Z1%*%chol(bigD)
    Z1 =  Z0 +  sqrt(rho)*Z1%*%chol(varZ)
  }
  # att0 =  lapply(1:dimN, function(n)
  #   rbind(oldX,
  #         rbind(Z0[n,1]*oldX[1,],
  #               Z0[n,1]*oldX[2,],
  #               Z0[n,2]*oldX[1,],
  #               Z0[n,2]*oldX[2,])))

    att1 =lapply(1:dimN, function(n)
          rbind(oldX,
                rbind(Z1[n,1]*oldX[1,],
                      Z1[n,1]*oldX[2,],
                      Z1[n,2]*oldX[1,],
                      Z1[n,2]*oldX[2,])))
  # #alphaj = t(matrix(rep(Xi0,dimN),dim_product,dimN))
  # #alphaj = rep.row(Xi0,dimN)
#Change in N(mu_i,D)
    # dnorm.b0 =  as.vector(dmvnrm_arma3(x = coeff_theta0,
    #                                    mean = mu_0, sigma = bigD, logd=T))
    # dnorm.b1 =  as.vector(dmvnrm_arma3(x = coeff_theta0,
    #                                    mean = mu_1, sigma = bigD, logd=T))

    choice.prob = function(a,b,ch,X,m){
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

    #MNL Probs.
    Ly.b1 =  choice.prob(a = matrix(alpha0,nrow=1),
                         m = menu0,
                         b = coeff_theta0,
                         ch = choice,
                         X = att1)
    Ly.b0 =  choice.prob(a = matrix(alpha0,nrow=1),
                         m = menu0,
                         b = coeff_theta0,
                         ch = choice,
                         X = att0)


  #F = Ly.b1+dnorm.b1 - (Ly.b0 + dnorm.b0)
    dxi = -.5*((rowSums(Z1^2)-rowSums(Z0^2)))/1
    #R will recycle a vector by columns
    #  dxi = -.5*(((Z1^2)-(Z0^2)))/1
  #Assume the priors of demographic are uniform distributions
    # where the mean is zero. So dprior = 0.
  F = Ly.b1 - Ly.b0 + dxi
  F = temperature*F
   F = ifelse(is.infinite(F) | is.na(F) | is.nan(F), -1e8, no = F)
  TrueOrFalse = (log(accept.rule)<F)

  #Update beta0 if accept new draws.
  acc.rate = TrueOrFalse

  Z0 =  swaps(Z0,Z1,TrueOrFalse)
  att0 =  lapply(1:dimN, function(n)
    rbind(oldX,
          rbind(Z0[n,1]*oldX[1,],
                Z0[n,1]*oldX[2,],
                Z0[n,2]*oldX[1,],
                Z0[n,2]*oldX[2,])))
  return(list(Z =cbind(1,Z0), att0 = att0, acc.rate = mean(acc.rate)))
}


