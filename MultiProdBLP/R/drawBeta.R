#Draw individual spec. coefficents.
# beta_i ~ N(mu, D)
# Pass the set of random coefficients to coeff_theta0.
drawBeta = function(markets = markets,
  coeff_theta0 = theta0, choice = choice, dim_T = Ts, rho = .23,
  bigD = bigD, mu = theta_mu0, Xi0 , attributes.X, menu0, Ly.b0 = NULL,
  temperature = 1, largeX = FALSE, largeZ = FALSE, fixedBeta = NULL,
  case = 0, Adaptive = TRUE, runs = 0, mixture = .05, tuneAda = 0.1){
  # print(var(coeff_theta0))
  accept.rule = runif(n = 1)
#print(c(markets,dim_T))
#
#   if (!is.null(fixedBeta)){
#     #lng_fixeBeta = length(fixedBeta)
#     #lng_randomBeta = ncol(coeff_theta0) - lng_fixeBeta
#     coeff_theta0 = coeff_theta0[,1:ncol(coeff_theta0)]
#   }

  #Proposed distribution.
  dm = dim(coeff_theta0)
  dimN = dm[1]
  dimK = dm[2]

  #Current value.
  bigBeta0 = coeff_theta0

  #Proposed new draw.

 # bigBeta1 = mvrnorm(dimN, mu = rep(0,dimK),
#                     Sigma = diag(1,dimK))
  bigBeta1 =  matrix(rnorm(dimN*dimK),ncol = dimK)
  ###Random walk.
  ###08202017 Add adaptive MH here. See Roberts and Rosenthal (2008), p.3.
  #  if (Adaptive == TRUE){
  if (Adaptive == TRUE){
    if (runs<= 2*dimK) bigBeta1 =  bigBeta0 +  sqrt(tuneAda^2/dimK)*bigBeta1
    if (runs> 2*dimK){
      random.mix = runif(1)
      #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
      if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(bigD)
      else  bigBeta1 =  bigBeta0 +  sqrt(tuneAda^2/dimK)*bigBeta1
    }
  }
  else{
    #Andres's paper (2007) suggests draws around the mean value.
    # if (largeZ!= TRUE) bigBeta1 =  bigBeta0 +  sqrt(rho)*bigBeta1%*%chol(bigD)
    # else bigBeta1 =   mu + sqrt(rho)*bigBeta1%*%chol(bigD) #Mu is a matrix.
    bigBeta1 =  bigBeta0 +  sqrt(rho)*bigBeta1%*%chol(bigD)
  }

  #alphaj = t(matrix(rep(Xi0,dimN),dim_product,dimN))
  #alphaj = rep.row(Xi0,dimN)

  choice.prob = function(b){

    #Ly.b =  myMNL(x = b,y = attributes.X ,z = Xi0)
    #exp_U = exp(b%*%attributes.X + alphaj)

    if (largeX == FALSE) Ly.b =  myMNL(x = b,y = attributes.X ,z = Xi0)
    else Ly.b =  myMNL2(x = b, att = attributes.X ,z = Xi0)

    #Ly.b = exp_U/rowSums(exp_U)
    #print(head(Ly.b))
    if (case == 3){
      #Use aggregated prob. by a vector mapping products to firms.
      #debug(agg.share.prob)
      Ly.b = AggMNL(y = menu0, Xbeta = Ly.b)
      #print(head(Ly.b))
    }
    # if (case == 4){
    #   #Use aggregated prob.
    #   Ly.b = agg.share.prob2(Ly.b)
    # }
    #Chosen prob.
    Ly.b = mnl(Xbeta = Ly.b, y = choice)
    return(log(Ly.b))
  }
  if (is.null(fixedBeta)){
    b1 = bigBeta1
    b0 = bigBeta0
  }
  else{
    b0 = cbind(bigBeta0, MultiProdBLP::rep.row(fixedBeta,dimN))
    b1 = cbind(bigBeta1, MultiProdBLP::rep.row(fixedBeta,dimN))
  }
  Ly.b1 = choice.prob(b1)
  if (is.null(Ly.b0)) Ly.b0 = choice.prob(b0)

  if (largeZ == FALSE){
  dnorm.b0 =  as.vector(dmvnrm_arma2(x = bigBeta0,
                                    mean = mu, sigma = bigD, logd=T))
  dnorm.b1 =  as.vector(dmvnrm_arma2(x = bigBeta1,
                                    mean = mu, sigma = bigD, logd=T))
  } else{
    dnorm.b0 =  as.vector(dmvnrm_arma3(x = bigBeta0,
                                       mean = mu, sigma = bigD, logd=T))
    dnorm.b1 =  as.vector(dmvnrm_arma3(x = bigBeta1,
                                       mean = mu, sigma = bigD, logd=T))

  }
  # if (runs>=2){
  #   stopifnot(all.equal(choice.prob(b0), Ly.b0))
  #   cat("Iteration " , runs ," update From RE ", sum(choice.prob(b0) - Ly.b0), "\n")
  #
  # }
  F = Ly.b1+dnorm.b1 - (Ly.b0 + dnorm.b0)
  F = temperature*F
  F = ifelse(is.infinite(F) | is.na(F) | is.nan(F), -1e8, no = F)
  TrueOrFalse = (log(accept.rule)<F)

  #Update beta0 if accept new draws.
  #acc.rate = mean(do.call(rbind,acc.rate))
  acc.rate = mean(TrueOrFalse)
  beta0 = swaps(bigBeta0,bigBeta1,TrueOrFalse)
  llPr0 = swaps(Ly.b0,Ly.b1,TrueOrFalse)
  if (!is.null(fixedBeta)){
    list(theta = cbind(beta0, MultiProdBLP::rep.row(fixedBeta,dimN)),
          randomBetas = beta0, LoglogitP = llPr0, acc.rate=acc.rate)
  }  else   list(theta = beta0, LoglogitP = llPr0, acc.rate=acc.rate)

}


