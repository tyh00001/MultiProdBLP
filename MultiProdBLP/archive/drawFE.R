#Drawing other FE.
# Those are indepedent of i, but common across m, t, or j.
drawFE =
  function(llPr0 = llPr0,lnnormal = FALSE, temperature = 1,
           beta0,  alpha_j0, choice = choice,  Sigma_J0, rho, sub.tier0, tier_dumm,
           attributes.X, menu0, coeff_tier0 = coeff_tier , no_tier0 = 4,  runs = l,
           case = 0,mixture = .05,Adaptive = TRUE){
    #Debugger.
    #Sigma_J0[1,1] = 100
    accept.rule = runif(n = 1)

    dm = dim(coeff_tier0)
    dimN = dm[1]
    dimK = dm[2] - 1
    varT = 100^2

    if (lnnormal == TRUE){
      coeff_tier0[,2:length(coeff_tier0)] = log(coeff_tier0[,2:length(coeff_tier0)])
    }
    sub.tier0 = coeff_tier0[,2:length(coeff_tier0)]
    sub.tier1 =  rnorm(n = no_tier0-1, mean = 0, sd = 1)

    if (Adaptive == TRUE){
      if (runs<= 2*dimK) sub.tier1 =  sub.tier0 +  sqrt(0.1^2/dimK)*sub.tier1
      if (runs> 2*dimK){
        random.mix = runif(1)
        #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
        if (random.mix>= mixture) sub.tier1 =  sub.tier0 +  sqrt(2.38^2/dimK*var(sub.tier0))*sub.tier1
        else  sub.tier1 =  sub.tier0 +  sqrt(0.1^2/dimK)*sub.tier1
      }
    }
    else{
      sub.tier1 = sub.tier0 + sub.tier1*sqrt(var(sub.tier0)*rho)
    }



    coeff_tier1  = matrix(c(0,sub.tier1),nrow = 1)

    if (lnnormal == TRUE){
      sub.tier0 = exp(sub.tier0)
      sub.tier1 = exp(sub.tier1)
      coeff_tier0 = c(0,exp(sub.tier0))
      coeff_tier1 = c(0,exp(sub.tier1))
    }

    #print(coeff_tier1)
    #Make sure I add and substract by matrices.
    alpha_j1 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) alpha_j0[[k]][[i]] +
               (coeff_tier1 - coeff_tier0) %*% tier_dumm[[k]][[i]]))

    choice.prob1 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(j) calLL(b = beta0[[k]][[j]], menu0 = menu0[[k]][[j]], choice =choice[[k]][[j]] ,
         Xi0 = alpha_j1[[k]][[j]], attributes.X = attributes.X[[k]][[j]], case = 3)))

    dPr = sum(log(unlist(choice.prob1))) - sum((unlist(llPr0)))

    #  dPr = sum(log(unlist(choice.prob1))) - sum(log(unlist(llPr0)))
    if (lnnormal == TRUE){
      dnorm.b0 = ( dlnorm(x = sub.tier0,meanlog = 0, sdlog =sqrt(sqrt(varT)), log = TRUE))
      dnorm.b1 = ( dlnorm(x = sub.tier1,meanlog = 0, sdlog =sqrt(sqrt(varT)), log = TRUE))
      dxi = dnorm.b1 - dnorm.b0 + log(sub.tier1) - log(sub.tier0)
    }
    else dxi =  (-.5*(sub.tier1^2-sub.tier0^2))/sqrt(varT)

    F =  temperature*(dPr + dxi)
 F = ifelse(is.infinite(F) | is.na(F) | is.nan(F), -1e8, no = F)
    TrueOrFalse = (log(accept.rule)<=F)

    acc.rate = mean(unlist(TrueOrFalse))

    #Updates.
    sub.tier0 =  swaps(sub.tier0,sub.tier1,TrueOrFalse)
    coeff_tier1 = matrix(c(0,sub.tier0),nrow = 1)
    alpha_j0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(j) alpha_j0[[k]][[j]] +
               (coeff_tier1 - coeff_tier0) %*% tier_dumm[[k]][[j]]))

    #Update prob.
    choice.prob1 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(j) calLL(b = beta0[[k]][[j]],
          menu0 = menu0[[k]][[j]],
         choice = choice[[k]][[j]],
         Xi0 = alpha_j0[[k]][[j]],
         attributes.X = attributes.X[[k]][[j]],
         case = case)))


    #print(c("acceptance rate: ",sum(TrueOrFalse)/dim_N))
    #print("next i")
    return(list(sub.tier0 = sub.tier0, alpha = alpha_j0, coeff = coeff_tier1,
                acc.rate = acc.rate, llPr0 =choice.prob0 ))
  }
