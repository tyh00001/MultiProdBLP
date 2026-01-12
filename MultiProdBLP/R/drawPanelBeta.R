#Draw individual spec. coefficents.
# beta_i ~ N(mu, D)
# Pass the set of random coefficients to coeff_theta0.
drawPanelBeta = function(
  coeff_theta0 = theta0, choice = choice, dim_T = Ts, rho = .23,
  bigD = bigD, mu = theta_mu0, Xi0 , attributes.X, menu0, Ly.b0 = NULL,
  temperature = 1, largeX = FALSE, largeZ = FALSE, fixedBeta = NULL,
  case = 0, Adaptive = TRUE, runs = 0, mixture = .05, tuneAda = 0.1){
  # print(var(coeff_theta0))
  accept.rule = runif(n = 1)

  #Proposed distribution.
  dm = dim(coeff_theta0[[1]][[1]])
  dimN = dm[1]
  dimK = dm[2]

  #Current value.
  bigBeta0 = coeff_theta0

  #Proposed new draw.
  bigBeta1 =  lapply(1:markets, function(m)
    matrix(rnorm(dimN*dimK),ncol = dimK))

  #Reshape.
  bigBeta1 =  lapply(1:markets, function(m)
    lapply(1:dim_T, function(t) bigBeta1[[m]]))
  ###Random walk.
  ###08202017 Add adaptive MH here. See Roberts and Rosenthal (2008), p.3.
  #  if (Adaptive == TRUE){
  if (Adaptive == TRUE){
    if (runs<= 2*dimK) bigBeta1 =  lapply(1:markets, function(m)
      lapply(1:dim_T, function(t) bigBeta0[[m]][[t]] +  sqrt(tuneAda^2/dimK)*bigBeta1[[m]][[t]]))
    if (runs> 2*dimK){
      random.mix = runif(1)
      #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
      if (random.mix>= mixture) bigBeta1 =  lapply(1:markets, function(m)
        lapply(1:dim_T, function(t) bigBeta0[[m]][[t]] +  sqrt(2.38^2/dimK)*bigBeta1[[m]][[t]]%*%chol(bigD)))
      else  bigBeta1 =  lapply(1:markets, function(m)
        lapply(1:dim_T, function(t) bigBeta0[[m]][[t]] +  sqrt(tuneAda^2/dimK)*bigBeta1[[m]][[t]]))
    }
  }
  else{
    #Andres's paper (2007) suggests draws around the mean value.
    # if (largeZ!= TRUE) bigBeta1 =  bigBeta0 +  sqrt(rho)*bigBeta1%*%chol(bigD)
    # else bigBeta1 =   mu + sqrt(rho)*bigBeta1%*%chol(bigD) #Mu is a matrix.
    bigBeta1 =  lapply(1:markets, function(m)
      lapply(1:dim_T, function(t) bigBeta0[[m]][[t]] +  sqrt(rho)*bigBeta1[[m]][[t]]%*%chol(bigD)))
  }

  #alphaj = t(matrix(rep(Xi0,dimN),dim_product,dimN))
  #alphaj = rep.row(Xi0,dimN)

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


  if (is.null(fixedBeta)){
    b1 = bigBeta1
    b0 = bigBeta0
  }
  else{
    b0 = lapply(1:markets, function(m)
      lapply(1:dim_T, function(t) cbind(bigBeta0[[m]][[t]], MultiProdBLP::rep.row(fixedBeta,dimN))))
    b1 = lapply(1:markets, function(m)
      lapply(1:dim_T, function(t) cbind(bigBeta1[[m]][[t]], MultiProdBLP::rep.row(fixedBeta,dimN))))
  }
  #MNL Probs.
  Ly.b1 =   lapply(1:markets, function(k)
    lapply(1:dim_T, function(i) choice.prob(a =
  matrix(Xi0[[k]][[i]],nrow=1),
  m = menu0[[k]][[i]],
  b = b1[[k]][[i]], ch = choice[[k]][[i]], X = attributes.X[[k]][[i]])))


  if (largeZ == FALSE){
  dnorm.b0 =  lapply(1:markets, function(m)  as.vector(dmvnrm_arma2(x = bigBeta0[[m]][[1]],
                                    mean = mu, sigma = bigD, logd=T)))
  dnorm.b1 =  lapply(1:markets, function(m)  as.vector(dmvnrm_arma2(x = bigBeta1[[m]][[1]],
                                    mean = mu, sigma = bigD, logd=T)))
  }
  # else{
  #   dnorm.b0 =  as.vector(dmvnrm_arma3(x = bigBeta0,
  #                                     mean = mu, sigma = bigD, logd=T))
  #   dnorm.b1 =  as.vector(dmvnrm_arma3(x = bigBeta1,
  #                                     mean = mu, sigma = bigD, logd=T))
  #
  # }
  # else{
  #   dnorm.b0 =  as.vector(dmvnrm_arma3(x = bigBeta0,
  #                                      mean = mu, sigma = bigD, logd=T))
  #   dnorm.b1 =  as.vector(dmvnrm_arma3(x = bigBeta1,
  #                                      mean = mu, sigma = bigD, logd=T))
  #
  # }
  # if (runs>=2){
  #   stopifnot(all.equal(choice.prob(b0), Ly.b0))
  #   cat("Iteration " , runs ," update From RE ", sum(choice.prob(b0) - Ly.b0), "\n")
  #
  # }
  F =  lapply(1:markets, function(m) temperature *(
        Reduce("+",Ly.b1[[m]]) +  dnorm.b1[[m]] - (Reduce("+",Ly.b0[[m]]) +  dnorm.b0[[m]])))
  #     sum(unlist(Ly.b1[[m]])) + sum(unlist(dnorm.b1[[m]])) -
  #    (sum(unlist(Ly.b0[[m]])) + sum(unlist(dnorm.b0[[m]]))))
#  F = lapply(1:markets, function(m) ifelse(is.infinite(F[[m]]) | is.na(F[[m]]) | is.nan(F[[m]]), -1e8, no = F)
  TrueOrFalse = lapply(1:markets, function(m) (log(accept.rule)<F[[m]]))

  #Update beta0 if accept new draws.
  #acc.rate = mean(do.call(rbind,acc.rate))
  acc.rate = mean(unlist(TrueOrFalse))
  beta0 =lapply(1:markets, function(m) lapply(1:dim_T, function(t)
    swaps(bigBeta0[[m]][[1]],bigBeta1[[m]][[1]],TrueOrFalse[[m]])))
  llPr0 =lapply(1:markets, function(m) lapply(1:dim_T, function(t)
    swaps(Ly.b0[[m]][[t]],Ly.b1[[m]][[t]],TrueOrFalse[[m]])))

  if (!is.null(fixedBeta)){
    list(theta = lapply(1:markets, function(m) lapply(1:dim_T, function(t)
         cbind(beta0[[m]][[t]], MultiProdBLP::rep.row(fixedBeta,dimN)))),
          randomBetas = beta0, LoglogitP = llPr0, acc.rate=acc.rate)
  }
  else{
    return(list(theta = beta0, LoglogitP = llPr0, acc.rate=acc.rate))
  }

}


