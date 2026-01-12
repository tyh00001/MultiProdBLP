
#This version includes Lapply over mkt and time.
drawAlpha3 = function(
  beta0,  Xi0 , choice = choice,  Sigma_J0, rho,
  attributes.X, menu0, Adaptive = TRUE, mixture = .05,
  case = 0){
  library(MASS)

  accept.rule = lapply(1:dim_T, function(i) runif(n = 1))


  dimK = length(unlist(Xi0))
  if (Adaptive == TRUE){
    if (runs<= 2*dimK) Xi1 =  lapply(1:dim_T, function(i) Xi0[[i]]
                                     +  mvrnorm(1, mu = rep(0,length(Xi0[[i]])),
                                                Sigma =(diag(0.1^2/dimK,length(Xi0[[i]])))))


    if (runs> 2*dimK){
      random.mix = runif(1)
      #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
      if (random.mix>= mixture){
        Xi1 =  lapply(1:dim_T, function(i) Xi0[[i]]
                      +  mvrnorm(1, mu = rep(0,length(Xi0[[i]])),
                                 Sigma = diag(2.38^2/dimK*
                                                Sigma_J0[1,1],length(Xi0[[i]]))))
      }
      else{
        Xi1 =  lapply(1:dim_T, function(i) Xi0[[i]]
                      +  mvrnorm(1, mu = rep(0,length(Xi0[[i]])),
                                 Sigma =(diag(0.1^2/dimK,length(Xi0[[i]])))))
      }
    }
  }
  else{
    Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
                 +  mvrnorm(1, mu = rep(0,length(Xi0[[i]])),
                            Sigma =(diag(Sigma_J0[1,1]*rho,length(Xi0[[i]])))))
  }
  # choice.prob = function(Xi){
  #   alpha = Xi
  #
  #   beta =  beta0
  #   Ns = dim(beta[[1]])[1]
  #
  #   function(j){
  #     alphaj = rep.row(alpha[[j]],Ns)
  #     exp_U = exp(beta[[j]]%*%attributes.X[[j]] + alphaj)
  #     # Ly.b = exp(log(exp_U) - log(rowSums(exp_U)))
  #     Ly.b = exp_U/rowSums(exp_U)
  #
  #     #print(Ly.b)
  #
  #
  #     #print(head(Ly.b))
  #     if (case == 3){
  #       #Use aggregated prob.
  #       Ly.b = agg.share.prob.v2(Ly.b,menus = menu0[[j]])
  #     }
  #     if (case == 4){
  #       #Use aggregated prob.
  #       Ly.b = agg.share.prob2(Ly.b)
  #     }
  #
  #     Ly.b = Ln.i(Ly.b, choice = choice[[j]])
  #     return(log(Ly.b))
  #   }
  # }


  choice.prob = function(a,b,X,c){
    exp_U = myMNL(x = b,y = attributes.X[[1]] ,z = a)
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
    Ly.b = mnl(Xbeta = Ly.b, y = c)
    return(log(Ly.b))
  }
  #  choice.prob0 = choice.prob(lapply(1:dim_T, function(i) c(0, Xi0[[i]])))
  #  choice.prob1 = choice.prob(lapply(1:dim_T, function(i) c(0, Xi1[[i]])))

  for(a in seq(1:dim_T)){
    Xi0[[a]] = matrix(Xi0[[a]],nrow=1)
    Xi1[[a]] = matrix(Xi1[[a]],nrow=1)
  }

  Ly.b0 = lapply(1:dim_T, function(i) choice.prob(a = Xi0[[i]], b = beta0[[i]], c= choice[[i]], X = attributes.X[[i]] ))
  Ly.b1 = lapply(1:dim_T, function(i) choice.prob(a = Xi1[[i]], b = beta0[[i]], c= choice[[i]], X = attributes.X[[i]] ))
  dxi =  lapply(1:dim_T, function(i)
    -.5*((sum(Xi1[[i]]^2)-sum(Xi0[[i]]^2)))/Sigma_J0[1,1])

  F = lapply(1:dim_T, function(i) sum((Ly.b1[[i]]))
             -sum((Ly.b0[[i]])) + dxi[[i]])

 F = ifelse(is.infinite(F) | is.na(F) | is.nan(F), -1e8, no = F)
  #
  # F = lapply(1:dim_T, function(i) (dnorm.b1[[i]])/
  #              (dnorm.b0[[i]]))
  #
  #F[[1]] > accept.rule
  TrueOrFalse = lapply(1:dim_T, function(i) (F[[i]] > log(accept.rule[[1]])))
  #print(do.call(sum,TrueOrFalse))
  #print( F)
  #Update beta0 if accept new draws.
  #acc.rate = lapply(1:dim_T, function(i) sum(TrueOrFalse[[i]])/dim_T)
  #print(unlist(acc.rate))
  acc.rate = mean(unlist(TrueOrFalse))
  #print(acc.rate)
  #How to rewrite this?

  swaps = function(a,b,Trues){

    Falses = !Trues
    return(a*Falses + b*Trues)
  }
  Xi0 = lapply(1:dim_T, function(i) swaps(Xi0[[i]],Xi1[[i]],TrueOrFalse[[i]]))
  # #    whichTrue = which(TrueOrFalse[[i]])
  #     whichTrue = (TrueOrFalse[[i]])
  #
  #        Xi0[[i]][whichTrue]=
  #       Xi1[[i]][whichTrue]
  #  }

  #print(c("acceptance rate: ",sum(TrueOrFalse)/dim_N))
  #print("next i")
  return(list(Xi0 = Xi0, acc.rate = acc.rate))
}
