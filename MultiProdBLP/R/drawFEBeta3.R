#Pass Epsilon and return epsilon.
# Draw constants over i; X matrix varies by individuals as X_{ijtm}.
#  Some consumers face different values of X_j, given their characteristics.
#  An example is subsidy or the use of coupon. X_ji = 1 if has subsidy; X_jl = 0 if not.
#  Use largeX = TRUE if the matrix of attributes varies by individuals.
# Prior is N(0,10^2)
# Don't normalize outside option.
#This version includes Lapply over time and mkt.
# Version 3: support updates of LL.b0.
drawFEBeta3 =
  function(fixedBeta, randomBeta, lnnormal = FALSE, temperature = 1, updateVar = T,
           choice = choice, dim_T = Ts,   rho = .23, largeZ = FALSE, normPrior = F,
            alpha0 , attributes.X, menu0, largeX = FALSE, scale = 2.3, Ly.b0 = llPr0,
            case = 0, Adaptive = TRUE, runs = 0, mixture = .05, tuneAda = 0.1){
    # print(var(coeff_theta0))

    accept.rule = runif(n = 1)
#fixedBeta has to be a matrix of row = 1.
    #Proposed distribution.
    dm = dim(fixedBeta)
    dimN = length(choice[[1]][[1]])
    dimK = dm[2]

    #Current value.
    if (lnnormal == TRUE){
      bigBeta0 = log(fixedBeta)
    }
    else bigBeta0 = fixedBeta

    if (!is.null(randomBeta)){
      coeff_theta0 =lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          (cbind(randomBeta[[k]][[j]],MultiProdBLP::rep.row(bigBeta0,dimN)))))
    } else{
      coeff_theta0 =lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          (cbind(MultiProdBLP::rep.row(bigBeta0,dimN)))))
    }

    #Proposed new draw.

    # bigBeta1 =  mvrnorm(dimN, mu = rep(0,dimK),
    #                     Sigma = diag(1,dimK))
    #

    bigBeta1 =  matrix(rnorm(dimK), nrow = 1)
    if (updateVar){
      varB = var(as.numeric(bigBeta0))
      if (varB<=1e-8) varB = 1e-8
    }
    else varB = 1
    #In case a vector of zero var. is used.
    #if (varB <=1e-10) varB = 1
    ###Random walk.
    ###08202017 Add adaptive MH here. See Roberts and Rosenthal (2008), p.3.
    if (Adaptive == TRUE){
      if (runs<= 2*dimK) bigBeta1 =  bigBeta0 +  sqrt(tuneAda^2/dimK)*bigBeta1
      if (runs> 2*dimK){
        random.mix = runif(1)
        if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(scale^2/dimK*varB)*bigBeta1
        #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(rho^2/dimK*varB)*bigBeta1
        else  bigBeta1 =  bigBeta0 +  sqrt(tuneAda^2/dimK)*bigBeta1
      }
    }
    else{
      #Random walk.
      bigBeta1 =  bigBeta0 +  sqrt(rho*varB)*bigBeta1
    }

    if (lnnormal == TRUE){
      bigBeta0 = exp(bigBeta0)
      bigBeta1 = exp(bigBeta1)
      }

    if (is.null(randomBeta)!=TRUE){
    coeff_theta1 =lapply(1:markets, function(k)
      lapply(1:dim_T, function(j)
        (cbind(randomBeta[[k]][[j]], MultiProdBLP::rep.row(bigBeta1,dimN)))))
    } else{
      coeff_theta1 =lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          (cbind(MultiProdBLP::rep.row(bigBeta1,dimN)))))
    }


      #Might exist some errors here...
  choice.prob = function(a,b,ch,X,m){
    if (largeX == FALSE) Ly.b =  myMNL(x = b,y = X ,z = a)
    else Ly.b =  myMNL2(x = b, att =  X ,z = a)

    #exp_U = exp(b%*%attributes.X + alphaj)
    #Ly.b = exp_U/rowSums(exp_U)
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
  Ly.b1 =   lapply(1:markets, function(k)
    lapply(1:dim_T, function(i)
      choice.prob(a = matrix(alpha0[[k]][[i]],nrow=1),
                  m = menu0[[k]][[i]],
                  b = coeff_theta1[[k]][[i]],
                  ch = choice[[k]][[i]],
                  X = attributes.X[[k]][[i]])))
#
  if (is.null(Ly.b0)){
    # . = Ly.b0 = lapply(1:markets, function(k)
    #   lapply(1:dim_T, function(i) choice.prob(a =
    #             matrix(alpha0[[k]][[i]],nrow=1),
    #             m = menu0[[k]][[i]], b =coeff_theta0[[k]][[i]],
    #             ch = choice[[k]][[i]],
    #             X = attributes.X[[k]][[i]])))
    Ly.b0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i)
        choice.prob(a = matrix(alpha0[[k]][[i]],nrow=1),
                    m = menu0[[k]][[i]],
                    b = coeff_theta0[[k]][[i]],
                    ch = choice[[k]][[i]],
                    X = attributes.X[[k]][[i]])))
    # Ly.b0 = lapply(1:markets, function(k)
    #   lapply(1:dim_T, function(i) .[[k]][[i]]$llPr
    # MultiNomProb = lapply(1:markets, function(k)
    #            lapply(1:dim_T, function(i) .[[k]][[i]]$llPr

  }


   # if (runs>=2){
   #   tmpLL =  Ly.b0 =  lapply(1:markets, function(k)
   #     lapply(1:dim_T, function(i)
   #       choice.prob(a = matrix(alpha0[[k]][[i]],nrow=1),
   #                   m = menu0[[k]][[i]],
   #                   b = coeff_theta0[[k]][[i]],
   #                   ch = choice[[k]][[i]],
   #                   X = attributes.X[[k]][[i]])))
   #   cat("update From FE", sum((unlist(tmpLL))) - sum((unlist(Ly.b0))),"\n")
   #
   # }

  dPr = sum((unlist(Ly.b1, use.names = F))) - sum((unlist(Ly.b0, use.names = F)))


	#Prior. If normPrior = T, then do those. O.W., assume uniform prior.
  if (normPrior){
    if (lnnormal == TRUE){
      dnorm.b0 = ( dlnorm(x = bigBeta0,meanlog = 0, sdlog =sqrt(bigD[1,1]), log = TRUE))
      dnorm.b1 = ( dlnorm(x = bigBeta1,meanlog = 0, sdlog =sqrt(bigD[1,1]), log = TRUE))
      dxi = dnorm.b1 - dnorm.b0 + log(bigBeta1)-log(bigBeta0)
    }
    else  dxi =  (-.5*( (bigBeta1)^2-( (bigBeta0)^2)))/100
    #else  dxi =  (-.5*(sum(bigBeta1)^2-(sum(bigBeta0)^2)))/100
  } else dxi = 0
   F = dPr + dxi
	 F = ifelse(is.infinite(F) | is.na(F) | is.nan(F), -1e8, no = F)
    TrueOrFalse = (log(runif(1))<=temperature*F)

    #Update beta0 if accept new draws.
    acc.rate = mean(TrueOrFalse)
    b = swaps(bigBeta0,bigBeta1, TrueOrFalse)

    if (!is.null(randomBeta)){
      coeff_theta1 =lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          cbind(randomBeta[[k]][[j]], MultiProdBLP::rep.row(b,dimN))))
    } else{
      coeff_theta1 =lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          (cbind(MultiProdBLP::rep.row(b,dimN)))))
    }
    if (sum(acc.rate)!=0) ll = Ly.b1
    else ll = Ly.b0
    list(bigBeta0 = b, coeff_theta0=coeff_theta1, ll = ll,acc.rate = acc.rate)

# 	if (acc.rate!=0){
#      return(list(bigBeta0 = bigBeta1, coeff_theta0=coeff_theta1, acc.rate = acc.rate))
#   } else {
#      return(list(bigBeta0 = bigBeta0, coeff_theta0=coeff_theta0, acc.rate = 0))
#   }

}
