
#Code mimics Xiind().

# Draw unobs. demand shocks. The variables are indexed as Xi_{jtm}.
# Prior is N(0,10^2)
# Don't normalize outside option.
#  Use largeX = TRUE if the matrix of attributes varies by individuals.
drawEpsilons3 = function( runs = l, temperature = 1, dimk1, alpha0, Ly.b0 = NULL,
                   beta0,  Xi0,  choice = choice, normPrior = T, Sigma_J0 =matrix(10^2), rho,
                   attributes.X, menu0, mixture = .05,Adaptive = F, largeX = FALSE,
                   case = 0, constrained = T, tuneAda = 0.1){
  accept.rule = runif(n = 1)
  #accept.rule =AcceptXi
  dimK =  length(Xi0)
  #
#  print(Sigma_J0[1,1])
#  accept.rule = runif(n = dimK)
  if (constrained)   Xi1 =  matrix(c(0,rnorm(n = dimK-1,mean = 0,sd = 1)), nrow = 1)
  else Xi1 =  matrix( rnorm(n = dimK,mean = 0,sd = 1), nrow = 1)
  if (normPrior == F)  Sigma_J0 = matrix(1)
   # VarX = 10^2
  #Proposal.
  if (Adaptive == TRUE){
    if (runs<= 2*dimk1){
      Xi1 =  Xi0  +  sqrt(tuneAda^2/dimK )*Xi1
      #Xi1 = Xi0   +  mvrnorm(1, mu = rep(0,dimK), Sigma =(diag(0.1^2/dimk1,dimK)))

      } else if (runs> 2*dimk1){
      random.mix = runif(1)
      #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
      if (random.mix>= mixture){
        Xi1 =  Xi0  +  sqrt(2.38^2/dimk1 *Sigma_J0[1,1])*Xi1
        #Xi1 = Xi0  +  mvrnorm(1, mu = rep(0,dimK),  Sigma = diag(2.38^2/dimk1* Sigma_J0[1,1],dimK))
      } else{
        Xi1 =  Xi0  +  sqrt(tuneAda^2/dimk1 )*Xi1
      }
    }
  } #else if (Adaptive != TRUE){
  else{
     Xi1 =   Xi0  +   Xi1 *sqrt(Sigma_J0[1,1]*rho)

   }


  alpha1 = alpha0  - matrix(Xi0 ,nrow=1)  + matrix(Xi1 ,nrow = 1)
  #Might exist some errors here...
  choice.prob = function(a){
  if (largeX == FALSE) exp_U = myMNL(x = beta0,y = attributes.X ,z = a)
    else exp_U = myMNL2(x = beta0, att = attributes.X ,z = a)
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
  Ly.b1 = choice.prob(matrix(alpha1,nrow=1))

  #Why the LL passed as llPr0 is different from the same calculation here?
  # if (runs>=2){
  #   tmp = choice.prob(matrix(alpha0,nrow=1))
  #   stopifnot(all.equal(tmp, Ly.b0))
  #   cat("Iteration " , runs ," update From Epsilon ", sum(tmp - Ly.b0), "\n")
  #
  # }
  if (is.null(Ly.b0)) Ly.b0 = choice.prob(matrix(alpha0,nrow=1))
  #Update as a block.
  if (normPrior) dxi = -.5*((sum(Xi1[-1]^2)-sum(Xi0[-1]^2)))/Sigma_J0[1,1]
  else dxi = 0

  F = sum(Ly.b1 ) -sum(Ly.b0 ) + dxi
  F = ifelse(is.infinite(F) | is.na(F) | is.nan(F), -1e8, no = F)
  TrueOrFalse =   (log(accept.rule)<=temperature*F)

  acc.rate = mean(TrueOrFalse)


  if (TrueOrFalse ==T){
    return(list(alpha0 = alpha1, epsilon_J0=Xi1, ll = Ly.b1 ,acc.rate = acc.rate))
  } else {
    return(list(alpha0 = alpha0, epsilon_J0=Xi0, ll = Ly.b0, acc.rate = 0))
  }
}
