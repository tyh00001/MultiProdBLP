
logdmvnorm = function(y, mu, Dinv){
  ### y and mu are row vectors.
  tmp = y%*%Dinv%*%t(y) - 2*y%*%Dinv%*%t(mu)
  return(-.5*tmp)
}


##Gibbs sampling for unobserved choices at aggregated level.
decision.cross = function(choice, beta0, attributes.X, epsilon_J, case = 2){
  dim_N = dim(beta0)[1]
  pairs = split(sample(1:dim_N),rep(1:(dim_N/2),each=2))
  accept.rate = rep(FALSE, dim_N/2)
  #Switch choice if pairs are not in the same
  # company.
  alphaj = rep.row(epsilon_J,dim_N)
  exp_U = exp(beta0%*%attributes.X + alphaj)
  Ly.b = log(exp_U) - log(rowSums(exp_U))
    if (case == 3){
      Ly.b = log(agg.share.prob.v2(exp(Ly.b), menus = menu0))
    }
    if (case == 4){
      Ly.b = log(agg.share.prob2(exp(Ly.b)))
    }

  swap.prob = exp(Ly.b)

  choice0 = choice
  choicef = choice
  #print(head(choice.f))
  for (i in 1:length(pairs)){
    swap.choice = pairs[[i]]
    a = swap.choice[1]
    b = swap.choice[2]
    choicef.a = choicef[a]
    choicef.b = choicef[b]
    #print(choicef.a)
    #print(choicef.b)

    ##Check if choices are for the same firm.

    if (choicef.a != choicef.b){
      #print(choicef.a != choicef.b)
      #Modify here for MH.
      #Calculate the prob. of eq. (13).
      #If reject, then keep original draws.

      p1 = swap.prob[a,choicef.a]
      p2 = swap.prob[b,choicef.b]
      p3 = swap.prob[a,choicef.b]
      p4 = swap.prob[b,choicef.a]

      dem = (p1*p2+p3*p4)
      #if (dem == 0) dem = 10^-100
      prob.accpt = p1*p2/dem

      if (runif(1) > prob.accpt){
        #print(i)
        accept.rate[i] = TRUE
        choice0[a]= choicef.b
        choice0[b]= choicef.a
      }
    }
  }
  return(choice0)
}


myMHbeta.draw.demo = function(
  coeff_theta0 = theta0, choice = choice, dim_T = Ts, rho = .23,
  bigD = bigD, mu , Xi0 , attributes.X, menu0,
  case = 0, Adaptive = TRUE, runs = 0, mixture = .05){
  # print(var(coeff_theta0))
  accept.rule = runif(n = 1)



  #Proposed distribution.
  dm = dim(coeff_theta0)
  dimN = dm[1]
  dimK = dm[2]

  #Current value.
  bigBeta0 = coeff_theta0

  #Proposed new draw.

  bigBeta1 =  mvrnorm(dimN, mu = rep(0,dimK),
                     Sigma = diag(1,dimK))

  ###Random walk.
  ###08202017 Add adaptive MH here. See Roberts and Rosenthal (2008), p.3.
    if (Adaptive == TRUE){

  if (runs<= 2*dimK) bigBeta1 =  bigBeta0 +  sqrt(0.1^2/dimK)*bigBeta1
  if (runs> 2*dimK){
    random.mix = runif(1)
    #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
    if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(bigD)
    else  bigBeta1 =  bigBeta0 +  sqrt(0.1^2/dimK)*bigBeta1
  }
   }
  else{
    # bigBeta1 = matrix(rnorm(dimN*dimK),dimN,dimK)
    #library(randtoolbox)
    # h.draw = halton(100+dimN,dim = dimK,init = FALSE)
    # bigBeta1 =  qnorm(h.draw)[101:(100+dimN),]
    bigBeta1 =  bigBeta0 +  sqrt(rho)*bigBeta1%*%chol(bigD)
    # bigBeta1 =  t(sapply(1:dimN, function(i) mvrnorm(1, mu = mu[i,],
    #                                                Sigma = sqrt(rho)*chol(bigD))))
    #
    #
  }

  #alphaj = t(matrix(rep(Xi0,dimN),dim_product,dimN))
  alphaj = rep.row(Xi0,dimN)

  choice.prob = function(b){
    #Input a list.
    # print("b")
    # print(head(b[[1]]))
    #print(head(d))
    # print(head(choice))
    # print(class(choice))
    #alpha = Xi0
    #beta =  b
    #Ns = dim(b)[1]
    #Constant for i over time.
    #beta = (b[[1]])[,(1+dim_product):dim_parameter]
    #n = dim(beta)[1]

    exp_U = exp(b%*%attributes.X + alphaj)
    Ly.b = log(exp_U) - log(rowSums(exp_U))
    #print(head(Ly.b))
    if (case == 3){
      #Use aggregated prob.

      #debug(agg.share.prob)
      Ly.b = log(agg.share.prob.v2(exp(Ly.b), menus = menu0))
      #print(head(Ly.b))
    }
    if (case == 4){
      #Use aggregated prob.
      Ly.b = log(agg.share.prob2(exp(Ly.b)))
    }

    Ly.b = Ln.i(Ly.b, choice = choice)
    return((Ly.b))
  }


  Ly.b0 = choice.prob(bigBeta0)
  Ly.b1 = choice.prob(bigBeta1)

  ####dmvnrm_arma is extremely fast!!!!! ###########
  dnorm.b0 =  sapply(1:dimN, function(i) dmvnrm_arma(x =  matrix(bigBeta0[i,], nrow = 1),
                                                mean = mu[i,], sigma = bigD, logd=TRUE))
  dnorm.b1 =  sapply(1:dimN, function(i) dmvnrm_arma(x =  matrix(bigBeta1[i,], nrow = 1),
                                                     mean = mu[i,], sigma = bigD, logd=TRUE))
#
#   q1to0 =  sapply(1:dimN, function(i) dmvnrm_arma(x =  matrix(bigBeta0[i,], nrow = 1),
#                                                      mean = bigBeta1[i,], sigma = bigD, logd=TRUE))
#   q0to1 =  sapply(1:dimN, function(i) dmvnrm_arma(x =  matrix(bigBeta1[i,], nrow = 1),
#                                                      mean = bigBeta0[i,], sigma = bigD, logd=TRUE))
#
#

   # dnorm.b0 =  sapply(1:dimN, function(i) logdmvnorm(y =  matrix(bigBeta0[i,], nrow = 1),
   #                                               mu = matrix(mu[i,],nrow = 1), Dinv = solve(bigD)))
   # dnorm.b1 =  sapply(1:dimN, function(i) logdmvnorm(y =  matrix(bigBeta1[i,], nrow = 1),
   #                                                    mu =matrix(mu[i,],nrow = 1) , Dinv = solve(bigD)))
   #
  #   print(sum(dnorm.b0-dnorm.b00))
  # dnorm.b11 =  sapply(1:dimN, drawnormal2(bigBeta0))
  #
  F = Ly.b1 + dnorm.b1 - (Ly.b0 + dnorm.b0)

  # F = log(Ly.b1)+log(dnorm.b1)-
  #              (log(Ly.b0)+log(dnorm.b0))
  # #print(head(F[[1]]))
  #F[[1]] > accept.rule
  TrueOrFalse = (F > log(runif(1)))

  #Update beta0 if accept new draws.
   acc.rate = sum(TrueOrFalse)/dim_N
  # acc.rate = mean(do.call(rbind,acc.rate))

  swaps = function(a,b,Trues){
    Falses = !Trues
    return(a*Falses + b*Trues)
  }

  bigBeta0 = swaps(bigBeta0,bigBeta1,TrueOrFalse)
  #
  # print(sum(is.na.data.frame(bigBeta1)))
  # print(sum(is.na.data.frame(bigBeta0)))
  #
  # if (sum(is.na.data.frame(bigBeta0)) != 0 |
  #     sum(is.na.data.frame(bigBeta1) != 0)){
  #   print("b1")
  #   print(bigBeta1)
  #   print("TF")
  #   print(TrueOrFalse)
  #   print("Sum")
  #   print(log(Ly.b1)+log(dnorm.b1))
  #   print("Ly")
  #   print(log(Ly.b1))
  #   print("dn")
  #   print(log(dnorm.b1))
  #
  # }

  #print(c("acceptance rate: ",sum(TrueOrFalse)/dim_N))
  #print("next i")
  return(list(theta = bigBeta0, acc.rate = acc.rate))
  #return(list(theta = bigBeta0))
}

myMHbeta.draw.demo2 = function(
  coeff_theta0 = theta0, choice = choice, dim_T = Ts, rho = .23,
  bigD = bigD, mu , Xi0 , attributes.X, menu0,
  case = 0, Adaptive = TRUE, runs = 0, mixture = .05){
  # print(var(coeff_theta0))
  accept.rule = runif(n = 1)

   #Proposed distribution.
  dm = dim(coeff_theta0)
  dimN = dm[1]
  dimK = dm[2]

  #Current value.
  bigBeta0 = coeff_theta0

  #Proposed new draw.

  # bigBeta1 =  mvrnorm(dimN, mu = rep(0,dimK),
  #                     Sigma = diag(1,dimK))
  #
  bigBeta1 = t(sapply(1:dimN, function(i) rnorm(dimK)))
  ###Random walk.
  ###08202017 Add adaptive MH here. See Roberts and Rosenthal (2008), p.3.
  if (Adaptive == TRUE){

    if (runs<= 2*dimK) bigBeta1 =  bigBeta0 +  sqrt(0.1^2/dimK)*bigBeta1
    if (runs> 2*dimK){
      random.mix = runif(1)
      #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
      if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(bigD)
      else  bigBeta1 =  bigBeta0 +  sqrt(0.1^2/dimK)*bigBeta1
    }
  }
  else{
    # bigBeta1 = matrix(rnorm(dimN*dimK),dimN,dimK)
    #library(randtoolbox)
    # h.draw = halton(100+dimN,dim = dimK,init = FALSE)
    # bigBeta1 =  qnorm(h.draw)[101:(100+dimN),]
    # bigBeta1 =  t(sapply(1:dimN, function(i) mvrnorm(1, mu = mu[i,],
    #                                                Sigma = chol(bigD))))

     bigBeta1 =  bigBeta0 +  sqrt(rho)*bigBeta1%*%chol(bigD)

    #bigBeta1 =  mu +   sqrt(rho)*bigBeta1%*%chol(bigD)

  }

  #alphaj = t(matrix(rep(Xi0,dimN),dim_product,dimN))

  choice.prob = function(b){
    #Input a list.
    alphaj = rep.row(Xi0,dimN)

    exp_U = exp(b%*%attributes.X + alphaj)
    Ly.b = exp_U/rowSums(exp_U)
    #print(head(Ly.b))
    if (case == 3){
      #Use aggregated prob.

      #debug(agg.share.prob)
      Ly.b = agg.share.prob.v2(Ly.b, menus = menu0)
      #print(head(Ly.b))
    }
    if (case == 4){
      #Use aggregated prob.
      Ly.b = agg.share.prob2(Ly.b)
    }

    Ly.b = Ln.i(Ly.b, choice = choice)
    return(Ly.b)
  }


  Ly.b0 = log(choice.prob(bigBeta0))
  Ly.b1 = log(choice.prob(bigBeta1))

  ####dmvnrm_arma is extremely fast!!!!! ###########
 dnorm.b0 =  sapply(1:dimN, function(i) dmvnrm_arma2(x =  matrix(bigBeta0[i,], nrow = 1),
                                                   mean = mu[i,], sigma = bigD, logd=TRUE))
 dnorm.b1 =  sapply(1:dimN, function(i) dmvnrm_arma2(x =  matrix(bigBeta1[i,], nrow = 1),
                                                  mean = mu[i,], sigma = bigD, logd=TRUE))
#
#  dnorm.b0  =  sapply(1:dimN, function(i)
#         -.5*(matrix(bigBeta0[i,]-mu[i,],nrow = 1))%*%
#           solve(bigD)%*%
#           (matrix(bigBeta0[i,]-mu[i,],ncol = 1)))
#
#  dnorm.b1  =  sapply(1:dimN, function(i)
#           -.5*(matrix(bigBeta1[i,]-mu[i,],nrow = 1))%*%
#             solve(bigD)%*%(matrix(bigBeta1[i,]-mu[i,],ncol = 1)))

 #(dnorm.b10 - dnorm.b00) - (dnorm.b1 - dnorm.b0)


 #  print(sum(dnorm.b0-dnorm.b00))
  # dnorm.b11 =  sapply(1:dimN, drawnormal2(bigBeta0))
  #
  F = Ly.b1 + dnorm.b1 - Ly.b0 - dnorm.b0
  #F = Ly.b1 - Ly.b0
   # F = log(Ly.b1)+log(dnorm.b1)-
   #              (log(Ly.b0)+log(dnorm.b0))
  # #print(head(F[[1]]))
  #F[[1]] > accept.rule
  TrueOrFalse = (F > log(runif(1)))

  #Update beta0 if accept new draws.
  acc.rate = sum(TrueOrFalse)/dim_N
  # acc.rate = mean(do.call(rbind,acc.rate))

  swaps = function(a,b,Trues){
    Falses = !Trues
    return(a*Falses + b*Trues)
  }

  bigBeta0 = swaps(bigBeta0,bigBeta1,TrueOrFalse)
  #

  #print(c("acceptance rate: ",sum(TrueOrFalse)/dim_N))
  #print("next i")
  return(list(theta = bigBeta0, acc.rate = acc.rate))
  #return(list(theta = bigBeta0))
}

test.beta.draw = function(p, simlgtdata,demographics){
  R = 1
  ##   set parms for priors and Z
  Prior1=list(ncomp=1)

  keep=1

  Mcmc1=list(R=R,keep=keep)
  Data1=list(p=p,lgtdata=simlgtdata,Z=demographics)

  tmp.log = capture.output({
    out=rhierMnlRwMixture(Data=Data1,Prior=Prior1,Mcmc=Mcmc1)})
  return(list(theta = ((out$betadraw)[,,1])))
}


myBayesian3ind6.demo.complex =function(runs = 10000 , RW = TRUE,
                                  share = share,  attributes.X = attributes.X,
                                  theta_mu , bigD , Sigma_J, case = 1){
  #Model with demographics.
  ###Suppose we do not need to draw choices...
  library("dummies")
  library("MCMCpack")
  library("bayesm")
  #source('http://edustatistics.org/nathanvan/setup/mclapply.hack.R')
  N = dim_N
  Ts = dim_T
  m= dim(bigD)[1] #No. of eqs.
  k=ncol(big_demographics) # No. of var. each eq.

  #Priors.
  betabar=rep(0,k*m);Bbar=matrix(betabar,ncol=m)
  A=diag(rep(.01,k))
  #A=diag(rep(100,k))

  nu=3; V=nu*diag(m)


  ### Initial values.
  theta_mu0 = theta_mu
  #mubar=matrix(rep(0,k*m),ncol=m)
  ####Set up for Xtheta when demographics are included.
  # Xtheta = lapply(1:markets, function(k)
  #   lapply(1:dim_T , function(t) demographics[[k]][[t]] %*% t(Theta)))
  # #
  Xtheta = lapply(1:markets, function(k)
    lapply(1:dim_T , function(t) demographics[[k]][[t]] %*% theta_mu0))


  bigD0 = bigD
  Sigma_J0 = Sigma_J

  # epsilon_J0 =  lapply(1:markets, function(k)
  #   lapply(1:dim_T, function(i)
  #     c(0,rnorm(n = (dim_product[[k]][[i]]-1),
  #               mean = 0,
  #               sd = sqrt(Sigma_J0[1,1])))))
#  sub.Xi = lapply(1:markets, function(k)
#    lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product[[k]][[i]]]))

  sub.Xi  = lapply(1:markets, function(i)
    lapply(1:dim_T, function(j)
      rnorm(dim_product[[i]][[j]]-1)))
  #
  # sub.Xi  = lapply(1:markets, function(i)
  #   lapply(1:dim_T, function(j)
  #     rep(0,(dim_product[[i]][[j]]-1))))
  #
  epsilon_J0 =  lapply(1:markets, function(k)
    lapply(1:dim_T, function(i)
      c(0,sub.Xi[[k]][[i]])))


  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #                                               Sigma = bigD0))

  ###This is just the initial values. They will be overwritten later.
# beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
#   Xtheta[[k]][[i]] + mvrnorm(dim_N, mu = theta_mu0, Sigma = bigD0)))

beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
  mvrnorm(dim_N, mu = rep(0,m), Sigma = bigD0) ))

#    beta0 = lapply(1:markets, function(a) lapply(1:dim_T, function(b)
#      mvrnorm(dim_N, mu = rep(0,m), Sigma = bigD0)))
  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  if (case == 2){
    tmp.choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2.v2(s = share[[k]][[i]], d = dim_product[[k]][[i]]))))
    choice0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(tmp.choice0[[k]][[i]])))

  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2.v2(s = share[[k]][[i]], d = dim_firm[[k]][[i]]))))
    #head(choice.f[[1]])
    print("case 3")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
    bak.choice = choice.f
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))

  }

  else if (case == 4){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice4(share[[k]][[i]]))))

    print("case 4")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))

    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))

  }
  #gc()
  #else if (case == 1 | case == 0) choice0 = choice$choice
#
# simlgtdata =  lapply(1:markets, function(i)
#   lapply(1:dim_T, function(l)
#     lapply(1:dim_N , function(k)
#       list(y=(tmp.choice0[[i]][[l]])[k],
#            X=t(attributes.X[[i]][[l]])))))


  #Initial values
  output = vector("list", runs)
  l = 1
  #See Gelman et al. (1995) for low-dimensional
  # d.
  rho1 = 1.25 #d = 4
  rho2 = 1.7  #d = 2
  acc.rate = 1

  ###Controls for MHs.
  if (case == 2){
    r1 = 1.1^2
     r2 = 1.1^2
    # r1 = 2^2
    # r2 = 10^2
  }
  if (case == 3 | case == 4){
    r1 = 1.1^2
    #  r2 = 1.1^2
    # r1 = 2^2
    # r2 = 2^2
  }
  #epsilon_J0 = lapply(1:dim_T, function(i) rep(0,dim_product))
  while (l<=runs){
    ##Case 2 only.
    #debug(decision.cross)
    tmp.choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(j)
        decision.cross(tmp.choice0[[k]][[j]],
                       beta0 = beta0[[k]][[j]],
                       attributes.X = attributes.X[[k]][[j]],
                       epsilon_J = epsilon_J0[[k]][[j]],
                       case = case)))
    choice0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(tmp.choice0[[k]][[i]])))

    #print(bigD0)
    if (case == 1 | case == 2){
      # library(parallel)

      theta.draw = lapply(1:markets, function(k)
        lapply(1:dim_T , function(t)
          myMHbeta.draw.demo2(coeff_theta0 = beta0[[k]][[t]],
                              choice = choice0[[k]][[t]],
                              Xi0 = epsilon_J0[[k]][[t]],
                              rho = rho2,
                              dim_T = Ts,
                              mu = Xtheta[[k]][[t]],
                              bigD = bigD0 ,
                              attributes.X = attributes.X[[k]][[t]],
                              case = case, Adaptive = TRUE, runs = l)))

      # theta.draw =  lapply(1:markets, function(k)
      #                 lapply(1:dim_T , function(t)
      #         test.beta.draw(p = dim_product[[k]][[t]], simlgtdata =
      #         simlgtdata[[k]][[t]],demographics = demographics[[k]][[t]])))
    }
    else if (case == 3 | case == 4){
      theta.draw = lapply(1:markets, function(k)
        lapply(1:dim_T , function(t)
          myMHbeta.draw.demo(coeff_theta0 = beta0[[k]][[t]],
                             choice = choice.f[[k]][[t]],
                             Xi0 = epsilon_J0[[k]][[t]],
                             #rho = rho2,
                             dim_T = Ts, menu0 = menus[[k]][[t]],
                             mu = Xtheta[[k]][[t]],
                             bigD = bigD0,
                             attributes.X = attributes.X[[k]][[t]],
                             case = case, Adaptive = TRUE, runs = l)))
    }

    beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))
    #beta0 = betaj #Debugging...


    acc.rate2 = mean(do.call(rbind, lapply(1:markets, function(l)
      do.call(rbind, lapply(1:dim_T, function(t) theta.draw[[l]][[t]]$acc.rate)))))
    # print(acc.rate2)
    #acc.rate2 = 1
    #Draw posterior

    beta_i =do.call(rbind, lapply(1:markets, function(i)
              do.call(rbind, lapply(1:dim_T, function(t)
               beta0[[i]][[t]]))))
     multireg=rmultireg(beta_i,big_demographics,Bbar,A,nu,V)
    # Fparm = init.rmultiregfp(big_demographics, A, Bbar, nu, V)
    # multireg=rmultiregfp(beta_i,big_demographics, Fparm )
    #
    theta_mu0 =multireg$B
    # print(solve(t(big_demographics)%*%big_demographics)
    #       %*%(t(big_demographics)%*%beta_i[,2]))
    # tmp.log = capture.output({ outcoeff = runiregGibbs(Data=list(y=(beta_i[,1]), X=big_demographics),
    #                                               Mcmc=list(R=1))})
    # coeff1 = matrix(outcoeff$betadraw , ncol = 1) #Coeff. of instrument(s): coeff_Z = .9
    #
    # tmp.log = capture.output({ outcoeff = runiregGibbs(Data=list(y=(beta_i[,2]), X=big_demographics),
    #                                               Mcmc=list(R=1))})
    # coeff2 =  matrix(outcoeff$betadraw , ncol = 1) #Coeff. of instrument(s): coeff_Z = .9
    #
    # theta_mu0 = cbind(coeff1,coeff2)
    #print(theta_mu0)
    Xtheta = lapply(1:markets, function(k)
      lapply(1:dim_T , function(t) demographics[[k]][[t]] %*%theta_mu0))


    #print(theta_mu0)
      bigD0 =multireg$Sigma
#
#     temp_error = lapply(1:markets, function(k) lapply(1:dim_T, function(t)
#       beta0[[k]][[t]] - Xtheta[[k]][[t]]))
#
#     errors =do.call(rbind, lapply(1:markets, function(l)
#       do.call(rbind, lapply(1:dim_T, function(t) temp_error[[l]][[t]]))))
#
#     bigD0 = myGibbsD.draw(rep(0,m),errors)



    if (case == 2) sub.Xi = lapply(1:markets, function(k)
      myMH8Xiind.draw.v2(beta0 = beta0[[k]] ,
                         choice = choice0[[k]],
                         Xi0 = sub.Xi[[k]],
                         Sigma_J0 = Sigma_J0 ,
                         rho = rho1,  menu0 = menus[[k]],
                         attributes.X = attributes.X[[k]],
                         case = case))
    else if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
      myMH8Xiind.draw.v2( beta0 = beta0[[k]] ,
                          choice = choice.f[[k]],
                          Xi0 = sub.Xi[[k]],  menu0 = menus[[k]],
                          Sigma_J0 = Sigma_J0,
                          rho = rho1,
                          attributes.X = attributes.X[[k]],
                          case = case))
    #    acc.rate1 = sub.Xi[[1]]$acc.rate

    acc.rate1 = mean(do.call(rbind,
                             lapply(1:markets, function(k) sub.Xi[[k]]$acc.rate)))


    epsilon_J0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i)
        c(0,sub.Xi[[k]]$Xi0[[i]])))
    sub.Xi = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product[[k]][[i]]]))

    Sigma1 = ninvGamma2(0,as.matrix(unlist(sub.Xi)))
    Sigma_J0 = Sigma1*diag(1,2)


   #print(head(Xtheta[[1]][[1]]))


    #stopCluster(cl)
    #Updated theta0 = (alpha_ijt+e_jt, beta_it)


    if (print.var == TRUE & l>runs/100*99) print(var(tmp_coeff))

    if (showRuns == TRUE & l>runs/100*99){
      print(c("theta_mu",theta_mu0-mu_theta))
      print(c("bigD"))
      print(bigD0-bigD)
      print("Sigma_J")
      print(var(as.numeric(do.call(rbind,tmp_coeff))))

      print("epsilon_J0")
      print(colSums(do.call(rbind, epsilon_J0)-do.call(rbind, epsilon_J)))
    }
    #print("next i")
    # if (l>runs/2){
    #   j = l - runs/2
    #
    #   if (j == runs/2){
    #     print("final run")
    #     output[[j]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0
    #                        )
    #   }
    #   else  output[[j]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    #   }


    if (l%%5000 == 0){
      print(paste0(c("Run ",l)))
      #print(table(choice0))
    }
    # output[[l]] = list(beta0 = beta0, epsilon_J0 = epsilon_J0,
    #                    mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    output[[l]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)

    l = l + 1

    #print(acc.rate1)
    #print(acc.rate2)
    if (is.na(acc.rate1) == TRUE) rho1 = .23
    if (acc.rate1>0.279) rho1 = rho1*r1
    else if (acc.rate1<0.279) rho1 = rho1/r1
    if (is.na(acc.rate2) == TRUE) rho2 = .23
    if (acc.rate2>0.352) rho2 = rho2*r2
    else if (acc.rate2<0.352) rho2 = rho2/r2
    #print(rho)

  }
  #return(slicing(output))
  return(output)
}

#Test independent case and somewhat more real environments.
myBayesian3ind6.complex =function(runs = 10000 , RW = TRUE,
                                  share = share,  attributes.X = attributes.X,
                                  theta_mu , bigD , Sigma_J, case = 1){

  ###Suppose we do not need to draw choices...
  library("dummies")
  library("MCMCpack")
  library("bayesm")

  theta_mu0 = theta_mu
  #epsilon = epsilon_J


  bigD0 = bigD
  Sigma_J0 = Sigma_J

  ##Initialize prod. spec. constants.
  sub.Xi = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i) rnorm(n = (dim_product[[k]][[i]]-1),
                                      mean = 0,
                                      sd = sqrt(Sigma_J0[1,1]))))

  epsilon_J0 =  lapply(1:markets, function(k)
    lapply(1:dim_T, function(i)  c(0,sub.Xi[[k]][[i]])))

  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #                                               Sigma = bigD0))
  beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
    mvrnorm(dim_N, mu = rep(0,dim(bigD0)[1]), Sigma = bigD0)))


  N = dim_N
  Ts = dim_T


  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  if (case == 2){
    choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2.v2(s = share[[k]][[i]], d = dim_product[[k]][[i]]))))
    choice0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice0[[k]][[i]])))

  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2.v2(s = share[[k]][[i]], d = dim_firm[[k]][[i]]))))
    #head(choice.f[[1]])
    print("case 3")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
    bak.choice = choice.f
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))

  }

  else if (case == 4){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice4(share[[k]][[i]]))))

    print("case 4")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))

    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))

  }
  #gc()
  #else if (case == 1 | case == 0) choice0 = choice$choice



  #Initial values
  output = vector("list", runs)
  l = 1
  #See Gelman et al. (1995) for low-dimensional
  # d.
  rho1 = 1.25 #d = 4
  rho2 = 1.7  #d = 2
  acc.rate = 1

  ###Controls for MHs.
  if (case == 2){
    r1 = 1.1^2
      r2 = 1.1^2
    # r1 = 2^2
    #  r2 = 2^2
  }
  if (case == 3 | case == 4){
    r1 = 1.1^2
     r2 = 1.1^2
    # r1 = 2^2
    # r2 = 2^2
  }
  #epsilon_J0 = lapply(1:dim_T, function(i) rep(0,dim_product))
  while (l<=runs){
    #print(c("i= ", l))

    # Update coeff_theta0 It is the (alpha , beta), demeaned.
    #
    # coeff_theta0 = lapply(1:dim_T, function(i)
    #   theta0[[i]] -  t(matrix(rep(c(epsilon_J0[[i]],0,0),dim_N),
    #                           dim_parameter,dim_N)))
    #

    #tmp_coeff = coeff_theta0[[1]] #Panel data.

    #coeff_theta0 ~MVN( alpha,beta, D)

    # Use coeff_theta0 to update theta_mu0 = (mu_alpha,mu_beta) and bigD
    # Post.param = myGibbs4v2.draw(Mu = theta_mu0, D = bigD0, y = tmp_coeff)
    #
    # theta_mu0 = Post.param$mu
    # bigD0 = Post.param$D
    #(beta, mu_beta, Xi0)
    theta_mu0 = myGibbsMu.draw(bigD = bigD0,
                               do.call(rbind,lapply(1:markets, function(i) do.call(rbind,beta0[[i]]))))

    temp_error = lapply(1:markets, function(k) lapply(1:dim_T, function(t)
      beta0[[k]][[t]] - rep.row(theta_mu0,dim_N)))

    errors = do.call(rbind,lapply(1:markets, function(i)
      do.call(rbind,temp_error[[i]])))

    #debug(myGibbsD.draw)
    #bigD0 = myGibbsD.draw(mu_beta,beta)
    # bigD0 = myGibbsD.draw(theta_mu0,do.call(rbind,beta0))
    #print(halton(n = 1000, dim = 2, normal = FALSE))
    bigD0 = myGibbsD.draw(c(0,0),errors)

    #print(bigD0)
    library(parallel)
    if (case == 1 | case == 2){

      theta.draw = lapply(1:markets, function(k)
        lapply(1:dim_T , function(t)
          myMHbeta.draw.v2(coeff_theta0 = beta0[[k]][[t]],
                        choice = choice0[[k]][[t]],
                        Xi0 = epsilon_J0[[k]][[t]],
                        rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0 ,
                        attributes.X = attributes.X[[k]][[t]],
                        case = case, Adaptive = FALSE, runs = l)))
    }
    else if (case == 3 | case == 4){
      theta.draw = lapply(1:markets, function(k)
        lapply(1:dim_T , function(t)
          myMHbeta.draw.v2(coeff_theta0 = beta0[[k]][[t]],
                           choice = choice.f[[k]][[t]],
                           Xi0 = epsilon_J0[[k]][[t]],
                           rho = rho2,
                           dim_T = Ts, menu0 = menus[[k]][[t]],
                           mu = theta_mu0,
                           bigD = bigD0,
                           attributes.X = attributes.X[[k]][[t]],
                           case = case, Adaptive = FALSE, runs = l)))
    }

    #stopCluster(cl)
    #Updated theta0 = (alpha_ijt+e_jt, beta_it)
    beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))

    #08202017 Not sure why this did not work.
    acc.rate2 =do.call(rbind,
                             lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
                               theta.draw[[k]][[t]]$acc.rate)))
    acc.rate2 = mean(as.numeric(acc.rate2))
        #
    #
    #print(acc.rate1)

    #print(acc.rate2)


    #alpha0 = Xi0
    #beta0 = theta0


    # if (case == 3 | case == 4 ) choice.f =
    #   lapply(1:markets, function(k)
    #     lapply(1:dim_T, function(j)
    #       decision8.draw(choice.f[[k]][[j]],
    #                      beta0 = beta0[[k]],
    #                      attributes.X = attributes.X[[k]][[j]],
    #                      epsilon_J = epsilon_J0[[k]][[j]],
    #                      case = case)))
    # else if (case == 2){
    #   choice0 = lapply(1:markets, function(k)
    #     lapply(1:dim_T, function(j)
    #       decision8.draw(choice0[[k]][[j]],
    #                      beta0 = beta0[[k]],
    #                      attributes.X = attributes.X[[k]][[j]],
    #                      epsilon_J = epsilon_J0[[k]][[j]],
    #                      case = case)))
    # }




    ###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
    ### Inputs are demeaned mu, demeaned theta,
    ### Sigma_J, D and xi.
    ### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
    #debug(myMH8Xi3.draw)
    #print(var(as.numeric(do.call(rbind,epsilon_J0))))
    if (case == 2) sub.Xi = lapply(1:markets, function(k)
      myMH8Xiind.draw.v2(beta0 = beta0[[k]] ,
                      choice = choice0[[k]],
                      Xi0 = sub.Xi[[k]],
                      Sigma_J0 = Sigma_J0 ,
                      rho = rho1,  menu0 = menus[[k]],
                      attributes.X = attributes.X[[k]],
                      case = case))
    else if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
      myMH8Xiind.draw.v2( beta0 = beta0[[k]] ,
                       choice = choice.f[[k]],
                       Xi0 = sub.Xi[[k]],  menu0 = menus[[k]],
                       Sigma_J0 = Sigma_J0,
                       rho = rho1,
                       attributes.X = attributes.X[[k]],
                       case = case))
    #    acc.rate1 = sub.Xi[[1]]$acc.rate

    acc.rate1 = mean(do.call(rbind,
                             lapply(1:markets, function(k) sub.Xi[[k]]$acc.rate)))


    #print(acc.rate2)
    epsilon_J0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i)
        c(0,sub.Xi[[k]]$Xi0[[i]])))
    sub.Xi = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product[[k]][[i]]]))

    Sigma1 = ninvGamma2(0,as.matrix(unlist(sub.Xi)))
    Sigma_J0 = Sigma1*diag(1,2)

    if (print.var == TRUE & l>runs/100*99) print(var(tmp_coeff))

    if (showRuns == TRUE & l>runs/100*99){
      print(c("theta_mu",theta_mu0-mu_theta))
      print(c("bigD"))
      print(bigD0-bigD)
      print("Sigma_J")
      print(var(as.numeric(do.call(rbind,tmp_coeff))))

      print("epsilon_J0")
      print(colSums(do.call(rbind, epsilon_J0)-do.call(rbind, epsilon_J)))
    }
    #print("next i")
    # if (l>runs/2){
    #   j = l - runs/2
    #
    #   if (j == runs/2){
    #     print("final run")
    #     output[[j]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0
    #                        )
    #   }
    #   else  output[[j]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    #   }


    if (l%%5000 == 0){
      print(paste0(c("Run ",l)))
      #print(table(choice0))
    }
    # output[[l]] = list(beta0 = beta0, epsilon_J0 = epsilon_J0,
    #                    mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    output[[l]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)

    l = l + 1

    #print(acc.rate1)
    #print(acc.rate2)
    if (is.na(acc.rate1) == TRUE) rho1 = .23
    if (acc.rate1>0.279) rho1 = rho1*r1
    else if (acc.rate1<0.279) rho1 = rho1/r1
    if (is.na(acc.rate2) == TRUE) rho2 = .23
    if (acc.rate2>0.352) rho2 = rho2*r2
    else if (acc.rate2<0.352) rho2 = rho2/r2
    #print(rho)

  }
  #return(slicing(output))
  return(output)
}


#Test independent case and somewhat more real environments.
myBayesian3ind6.cc =function(runs = 10000 , RW = TRUE,
                                  share = share,  attributes.X = attributes.X,
                                  theta_mu , bigD , Sigma_J, case = 1){

  ###Suppose we do not need to draw choices...
  library("dummies")
  library("MCMCpack")
  library("bayesm")

  theta_mu0 = theta_mu
  #epsilon = epsilon_J


  bigD0 = bigD
  Sigma_J0 = Sigma_J

  ##Initialize prod. spec. constants.
  sub.Xi = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i) rnorm(n = (dim_product[[k]][[i]]-1),
                                      mean = 0,
                                      sd = sqrt(Sigma_J0[1,1]))))

  epsilon_J0 =  lapply(1:markets, function(k)
    lapply(1:dim_T, function(i)  c(0,sub.Xi[[k]][[i]])))

  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #                                               Sigma = bigD0))
  beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
    mvrnorm(dim_N, mu = theta_mu0, Sigma = bigD0)))


  N = dim_N
  Ts = dim_T


  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  if (case == 2){
    choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2.v2(s = share[[k]][[i]], d = dim_product[[k]][[i]]))))
    choice0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice0[[k]][[i]])))

  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2.v2(s = share[[k]][[i]], d = dim_firm[[k]][[i]]))))
    #head(choice.f[[1]])
    print("case 3")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
    bak.choice = choice.f
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))

  }

  else if (case == 4){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice4(share[[k]][[i]]))))

    print("case 4")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))

    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))

  }
  #gc()
  #else if (case == 1 | case == 0) choice0 = choice$choice



  #Initial values
  output = vector("list", runs)
  l = 1
  #See Gelman et al. (1995) for low-dimensional
  # d.
  rho1 = 1.25 #d = 4
  rho2 = 1.7  #d = 2
  acc.rate = 1

  ###Controls for MHs.
  if (case == 2){
    r1 = 1.1^2
    r2 = 1.1^2
    # r1 = 2^2
    #  r2 = 2^2
  }
  if (case == 3 | case == 4){
    r1 = 1.1^2
    r2 = 1.1^2
    # r1 = 2^2
    # r2 = 2^2
  }
  #epsilon_J0 = lapply(1:dim_T, function(i) rep(0,dim_product))
  while (l<=runs){
    #print(c("i= ", l))

    # Update coeff_theta0 It is the (alpha , beta), demeaned.
    #
    # coeff_theta0 = lapply(1:dim_T, function(i)
    #   theta0[[i]] -  t(matrix(rep(c(epsilon_J0[[i]],0,0),dim_N),
    #                           dim_parameter,dim_N)))
    #

    #tmp_coeff = coeff_theta0[[1]] #Panel data.

    #coeff_theta0 ~MVN( alpha,beta, D)

    # Use coeff_theta0 to update theta_mu0 = (mu_alpha,mu_beta) and bigD
    # Post.param = myGibbs4v2.draw(Mu = theta_mu0, D = bigD0, y = tmp_coeff)
    #
    # theta_mu0 = Post.param$mu
    # bigD0 = Post.param$D
    #(beta, mu_beta, Xi0)
    theta_mu0 = myGibbsMu.draw(bigD = bigD0,
                               do.call(rbind,lapply(1:markets, function(i) do.call(rbind,beta0[[i]]))))

    temp_error = lapply(1:markets, function(k) lapply(1:dim_T, function(t)
      beta0[[k]][[t]] - rep.row(theta_mu0,dim_N)))

    errors = do.call(rbind,lapply(1:markets, function(i)
      do.call(rbind,temp_error[[i]])))

    #debug(myGibbsD.draw)
    #bigD0 = myGibbsD.draw(mu_beta,beta)
    # bigD0 = myGibbsD.draw(theta_mu0,do.call(rbind,beta0))
    #print(halton(n = 1000, dim = 2, normal = FALSE))
    bigD0 = myGibbsD.draw(c(0,0),errors)

    #print(bigD0)
    library(parallel)
    if (case == 1 | case == 2){

      theta.draw = lapply(1:markets, function(k)
        lapply(1:dim_T , function(t)
          myMHbeta.draw.v3(coeff_theta0 = beta0[[k]][[t]],
                           choice = choice0[[k]][[t]],
                           Xi0 = epsilon_J0[[k]][[t]],
                           rho = rho2,
                           dim_T = Ts,
                           mu = theta_mu0,
                           bigD = bigD0 ,
                           attributes.X = attributes.X[[k]][[t]],
                           case = case, Adaptive = FALSE, runs = l)))
    }
    else if (case == 3 | case == 4){
      theta.draw = lapply(1:markets, function(k)
        lapply(1:dim_T , function(t)
          myMHbeta.draw.v2(coeff_theta0 = beta0[[k]][[t]],
                           choice = choice.f[[k]][[t]],
                           Xi0 = epsilon_J0[[k]][[t]],
                           rho = rho2,
                           dim_T = Ts, menu0 = menus[[k]][[t]],
                           mu = theta_mu0,
                           bigD = bigD0,
                           attributes.X = attributes.X[[k]][[t]],
                           case = case, Adaptive = FALSE, runs = l)))
    }

    #stopCluster(cl)
    #Updated theta0 = (alpha_ijt+e_jt, beta_it)
    beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))

    #08202017 Not sure why this did not work.
    acc.rate2 =do.call(rbind,
                       lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
                         theta.draw[[k]][[t]]$acc.rate)))
    acc.rate2 = mean(as.numeric(acc.rate2))
    #acc.rate2 = 1

    #
    #
    #print(acc.rate1)

    #print(acc.rate2)


    #alpha0 = Xi0
    #beta0 = theta0


    # if (case == 3 | case == 4 ) choice.f =
    #   lapply(1:markets, function(k)
    #     lapply(1:dim_T, function(j)
    #       decision8.draw(choice.f[[k]][[j]],
    #                      beta0 = beta0[[k]],
    #                      attributes.X = attributes.X[[k]][[j]],
    #                      epsilon_J = epsilon_J0[[k]][[j]],
    #                      case = case)))
    # else if (case == 2){
    #   choice0 = lapply(1:markets, function(k)
    #     lapply(1:dim_T, function(j)
    #       decision8.draw(choice0[[k]][[j]],
    #                      beta0 = beta0[[k]],
    #                      attributes.X = attributes.X[[k]][[j]],
    #                      epsilon_J = epsilon_J0[[k]][[j]],
    #                      case = case)))
    # }




    ###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
    ### Inputs are demeaned mu, demeaned theta,
    ### Sigma_J, D and xi.
    ### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
    #debug(myMH8Xi3.draw)
    #print(var(as.numeric(do.call(rbind,epsilon_J0))))
    if (case == 2) sub.Xi = lapply(1:markets, function(k)
      myMH8Xiind.draw.v2(beta0 = beta0[[k]] ,
                         choice = choice0[[k]],
                         Xi0 = sub.Xi[[k]],
                         Sigma_J0 = Sigma_J0 ,
                         rho = rho1,  menu0 = menus[[k]],
                         attributes.X = attributes.X[[k]],
                         case = case))
    else if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
      myMH8Xiind.draw.v2( beta0 = beta0[[k]] ,
                          choice = choice.f[[k]],
                          Xi0 = sub.Xi[[k]],  menu0 = menus[[k]],
                          Sigma_J0 = Sigma_J0,
                          rho = rho1,
                          attributes.X = attributes.X[[k]],
                          case = case))
    #    acc.rate1 = sub.Xi[[1]]$acc.rate

    acc.rate1 = mean(do.call(rbind,
                             lapply(1:markets, function(k) sub.Xi[[k]]$acc.rate)))

    #print(acc.rate1)
    #print(acc.rate2)
    epsilon_J0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i)
        c(0,sub.Xi[[k]]$Xi0[[i]])))
    sub.Xi = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product[[k]][[i]]]))

    Sigma1 = ninvGamma2(0,as.matrix(unlist(sub.Xi)))
    Sigma_J0 = Sigma1*diag(1,2)

    if (print.var == TRUE & l>runs/100*99) print(var(tmp_coeff))

    if (showRuns == TRUE & l>runs/100*99){
      print(c("theta_mu",theta_mu0-mu_theta))
      print(c("bigD"))
      print(bigD0-bigD)
      print("Sigma_J")
      print(var(as.numeric(do.call(rbind,tmp_coeff))))

      print("epsilon_J0")
      print(colSums(do.call(rbind, epsilon_J0)-do.call(rbind, epsilon_J)))
    }
    #print("next i")
    # if (l>runs/2){
    #   j = l - runs/2
    #
    #   if (j == runs/2){
    #     print("final run")
    #     output[[j]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0
    #                        )
    #   }
    #   else  output[[j]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    #   }


    if (l%%5000 == 0){
      print(paste0(c("Run ",l)))
      #print(table(choice0))
    }
    # output[[l]] = list(beta0 = beta0, epsilon_J0 = epsilon_J0,
    #                    mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    output[[l]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)

    l = l + 1

    #print(acc.rate1)
    #print(acc.rate2)
    if (is.na(acc.rate1) == TRUE) rho1 = .23
    if (acc.rate1>0.279) rho1 = rho1*r1
    else if (acc.rate1<0.279) rho1 = rho1/r1
    if (is.na(acc.rate2) == TRUE) rho2 = .23
    if (acc.rate2>0.352) rho2 = rho2*r2
    else if (acc.rate2<0.352) rho2 = rho2/r2
    #print(rho)

  }
  #return(slicing(output))
  return(output)
}

#Test independent case.
MCMC.Case4 =function(runs = 10000 , RW = TRUE,
                          share = share,  attributes.X = attributes.X,
                          theta_mu , bigD , Sigma_J, case = 1){

  ###Suppose we do not need to draw choices...
  library("dummies")
  library("MCMCpack")
  # print("Initial values")
  # print("theta_mu")
  # print(theta_mu)
  # print("BigD")
  # print(bigD)
  # print("Sigma_J")
  # print(Sigma_J)
  # print(paste0("case= ", case))
  #Case 1: individual level
  #Case 2: Musalem et al. (2009)
  #Case 3: My proposal.
  #case = 3
  #  coeff_theta0 = lapply(1:dim_T, function(i)
  #    mvrnorm(dim_N, mu = theta_mu, Sigma = bigD))

  ##Copy initial parameters.
  theta_mu0 = theta_mu
  #epsilon = epsilon_J


  bigD0 = bigD
  Sigma_J0 = Sigma_J
  #theta0 = lapply(1:dim_T, function(i) matrix(runif(dim_N*dim_parameter),dim_N,dim_parameter))

  #theta0 = theta
  #coeff_theta0 = theta0
  # epsilon_J0 =  lapply(1:markets, function(j)
  #   epsilon_J)
  # beta0 = lapply(1:markets, function(k) theta)
  #
  # epsilon_J0 =  lapply(1:markets, function(j)
  #   lapply(1:dim_T, function(i)
  #     rep(0,dim_product)))
  #
  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #           Sigma = bigD0))
  #
  #
  epsilon_J0 =  lapply(1:markets, function(j)
    lapply(1:dim_T, function(i)
      c(0,rnorm(n = (dim_product-1),
                mean = 0,
                sd = sqrt(Sigma_J[1,1])))))
  sub.Xi = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product]))

  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #                                               Sigma = bigD0))
  beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
    mvrnorm(dim_N, mu = theta_mu0, Sigma = bigD0)))


  N = dim_N
  Ts = dim_T


  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  # if (case == 2){
  #   choice0 = lapply(1:markets, function(k)
  #     lapply(1:dim_T, function(i) sample(rnd.choice2(share[[k]][[i]]))))
  # }
  # #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  # else if (case == 3){
  #   choice.f =  lapply(1:markets, function(k)
  #     lapply(1:dim_T, function(i) sample(rnd.choice3(share[[k]][[i]]))))
  #   #head(choice.f[[1]])
  #   print("case 3")
  #   print(table(choice.f[[1]][[1]]))
  #   print(head(share[[1]][[1]]))
  #   # print(tables.share(rnd.choice2(share[[1]])))
  # }
  #
  if (case == 4){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice4(share[[k]][[i]]))))

    print("case 4")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))

    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))

  }
  #gc()
  #else if (case == 1 | case == 0) choice0 = choice$choice



  #Initial values
  output = vector("list", runs)
  l = 1
  #See Gelman et al. (1995) for low-dimensional
  # d.
  rho1 = 1.25 #d = 4
  rho2 = 1.7  #d = 2
  acc.rate = 1

  ###Controls for MHs.
  if (case == 2){
    r1 = 1.1^2
    r2 = 1.1^2
    # r1 = 2^2
    #  r2 = 2^2
  }
  if (case == 3 | case == 4){
    r1 = 1.1^2
    r2 = 1.1^2
    # r1 = 2^2
    # r2 = 2^2
  }
  #epsilon_J0 = lapply(1:dim_T, function(i) rep(0,dim_product))
  while (l<=runs){
    #print(c("i= ", l))

    # Update coeff_theta0 It is the (alpha , beta), demeaned.
    #
    # coeff_theta0 = lapply(1:dim_T, function(i)
    #   theta0[[i]] -  t(matrix(rep(c(epsilon_J0[[i]],0,0),dim_N),
    #                           dim_parameter,dim_N)))
    #

    #tmp_coeff = coeff_theta0[[1]] #Panel data.

    #coeff_theta0 ~MVN( alpha,beta, D)

    # Use coeff_theta0 to update theta_mu0 = (mu_alpha,mu_beta) and bigD
    # Post.param = myGibbs4v2.draw(Mu = theta_mu0, D = bigD0, y = tmp_coeff)
    #
    # theta_mu0 = Post.param$mu
    # bigD0 = Post.param$D
    #(beta, mu_beta, Xi0)
    theta_mu0 = myGibbsMu.draw(bigD = bigD0,
                               do.call(rbind,lapply(1:markets, function(i) do.call(rbind,beta0[[i]]))))

    temp_error = lapply(1:markets, function(k) lapply(1:dim_T, function(t)
        beta0[[k]][[t]] - rep.row(theta_mu0,dim_N)))



    errors = do.call(rbind,lapply(1:markets, function(i)
      do.call(rbind,temp_error[[i]])))

    #debug(myGibbsD.draw)
    #bigD0 = myGibbsD.draw(mu_beta,beta)
    # bigD0 = myGibbsD.draw(theta_mu0,do.call(rbind,beta0))
    #print(halton(n = 1000, dim = 2, normal = FALSE))
    bigD0 = myGibbsD.draw(c(0,0),errors)

    #print(bigD0)
    #
    # if (case == 1 | case == 2){
    #
    #   theta.draw = lapply(1:markets, function(k)
    #     lapply(1:dim_T , function(t)
    #       myMHbeta.draw(coeff_theta0 = beta0[[k]][[t]],
    #                     choice = choice0[[k]][[t]],
    #                     Xi0 = epsilon_J0[[k]][[t]],
    #                     #rho = rho2,
    #                     dim_T = Ts,
    #                     mu = theta_mu0,
    #                     bigD = bigD0 ,
    #                     attributes.X = attributes.X[[k]][[t]],
    #                     case = case, Adaptive = TRUE, runs = l)))
    # }
   if (case == 3 | case == 4){
      theta.draw = lapply(1:markets, function(k)
        lapply(1:dim_T , function(t)
          myMHbeta.draw(coeff_theta0 = beta0[[k]][[t]],
                        choice = choice.f[[k]][[t]],
                        Xi0 = epsilon_J0[[k]][[t]],
                        #rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0,
                        attributes.X = attributes.X[[k]][[t]],
                        case = case, Adaptive = TRUE, runs = l)))
    }

    #stopCluster(cl)
    #Updated theta0 = (alpha_ijt+e_jt, beta_it)
    beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))
    #theta0 = lapply(1:dim_T, function(i) beta0)
    # acc.rate2 = theta.draw[[1]]$acc.rate

    #08202017 Not sure why this did not work.
    # acc.rate2 = mean(do.call(rbind,
    #                          lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
    #                            theta.draw[[k]][[t]]$acc.rate))))
    #
    #
    #print(acc.rate1)

    #print(acc.rate2)


    #alpha0 = Xi0
    #beta0 = theta0


    # if (case == 3 | case == 4 ) choice.f =
    #   lapply(1:markets, function(k)
    #     lapply(1:dim_T, function(j)
    #       decision8.draw(choice.f[[k]][[j]],
    #                      beta0 = beta0[[k]],
    #                      attributes.X = attributes.X[[k]][[j]],
    #                      epsilon_J = epsilon_J0[[k]][[j]],
    #                      case = case)))
    # else if (case == 2){
    #   choice0 = lapply(1:markets, function(k)
    #     lapply(1:dim_T, function(j)
    #       decision8.draw(choice0[[k]][[j]],
    #                      beta0 = beta0[[k]],
    #                      attributes.X = attributes.X[[k]][[j]],
    #                      epsilon_J = epsilon_J0[[k]][[j]],
    #                      case = case)))
    # }




    ###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
    ### Inputs are demeaned mu, demeaned theta,
    ### Sigma_J, D and xi.
    ### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
    #debug(myMH8Xi3.draw)
    #print(var(as.numeric(do.call(rbind,epsilon_J0))))
    # if (case == 2) sub.Xi = lapply(1:markets, function(k)
    #   myMH8Xiind.draw(beta0 = beta0[[k]] ,
    #                   choice = choice0[[k]],
    #                   Xi0 = sub.Xi[[k]],
    #                   Sigma_J0 = Sigma_J0 ,
    #                   rho = rho1,
    #                   attributes.X = attributes.X[[k]],
    #                   case = case))
    if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
      myMH8Xiind.draw( beta0 = beta0[[k]] ,
                       choice = choice.f[[k]],
                       Xi0 = sub.Xi[[k]],
                       Sigma_J0 = Sigma_J0,
                       rho = rho1,
                       attributes.X = attributes.X[[k]],
                       case = case))
    #    acc.rate1 = sub.Xi[[1]]$acc.rate

    acc.rate1 = mean(do.call(rbind,
                             lapply(1:markets, function(k) sub.Xi[[k]]$acc.rate)))


    #print(acc.rate2)
    epsilon_J0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i)
        c(0,sub.Xi[[k]]$Xi0[[i]])))
    sub.Xi = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product]))

    Sigma1 = ninvGamma2(0,as.matrix(unlist(sub.Xi)))
    Sigma_J0 = Sigma1*diag(1,dim_product)

    if (print.var == TRUE & l>runs/100*99) print(var(tmp_coeff))

    if (showRuns == TRUE & l>runs/100*99){
      print(c("theta_mu",theta_mu0-mu_theta))
      print(c("bigD"))
      print(bigD0-bigD)
      print("Sigma_J")
      print(var(as.numeric(do.call(rbind,tmp_coeff))))

      print("epsilon_J0")
      print(colSums(do.call(rbind, epsilon_J0)-do.call(rbind, epsilon_J)))
    }
    #print("next i")
    # if (l>runs/2){
    #   j = l - runs/2
    #
    #   if (j == runs/2){
    #     print("final run")
    #     output[[j]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0
    #                        )
    #   }
    #   else  output[[j]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    #   }


    if (l%%5000 == 0){
      print(paste0(c("Run ",l)))
      #print(table(choice0))
    }
    # output[[l]] = list(beta0 = beta0, epsilon_J0 = epsilon_J0,
    #                    mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    output[[l]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)

    l = l + 1

    #print(acc.rate1)
    #print(acc.rate2)
    #if (is.na(acc.rate1) == TRUE) rho1 = .23
    if (acc.rate1>0.279) rho1 = rho1*r1
    else if (acc.rate1<0.279) rho1 = rho1/r1
    #if (is.na(acc.rate2) == TRUE) rho2 = .23
    # if (acc.rate2>0.352) rho2 = rho2*r2
    # else if (acc.rate2<0.352) rho2 = rho2/r2
    #print(rho)

  }
  #return(slicing(output))
  return(output)
}


myMH8Xiind.draw.v3 = function(
  beta0,  Xi0 , choice = choice,  Sigma_J0, rho,
  attributes.X, menu0,
  case = 0){

  accept.rule = runif(n = 1)
  #accept.rule = runif(n = length(beta0))
  #Proposed distribution.
  ##Draw for one period.
  #
  #  K = length(Xi0[[1]])

  # print(var_xi)
  ###Random walk.

  # Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
  #              +  mvrnorm(1, mu = rep(0,length(Xi0[[i]])),
  #                         Sigma =(diag(Sigma_J0[1,1]*rho,length(Xi0[[i]])))))
  dimK = length(Xi0)
  mixture = 0.05
  Xi1 = mvrnorm(1, mu = rep(0,dimK),
                Sigma = diag(1,dimK))

  if (runs<= 2*dimK) Xi1 =  Xi0 +  sqrt(0.1^2/dimK)*Xi1
  if (runs> 2*dimK){
    random.mix = runif(1)
    #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
    if (random.mix>= mixture) Xi1 =  Xi0 +  sqrt(2.38^2/dimK)*Xi1%*%chol(Sigma_J0[1,1])
    else  Xi1 =  Xi0 +  sqrt(0.1^2/dimK)*Xi1
  }
  #print(head(Xi1))
  #End of panel data.
  # print(isSymmetric.matrix(bigD))
  # print(bigD)
  # print(mu[[1]])


  choice.prob = function(Xi){
    #Input a list.
    # print("b")
    # print(head(b[[1]]))
    #print(head(d))
    # print(head(choice))
    # print(class(choice))
    alpha = Xi

    beta =  beta0
    Ns = dim(beta)[1]

    #Constant for i over time.
    #beta = (b[[1]])[,(1+dim_product):dim_parameter]
    #n = dim(beta)[1]
    #print(i)
    #        exp_U = exp(beta%*%attributes.X[[j]] + alpha[[j]])
    #        Ly.b = exp_U/rowSums(exp_U)
    #alphaj = t(matrix(rep(alpha[[j]],Ns),dim_product,Ns))
    alphaj = rep.row(alpha,Ns)
    exp_U = exp(beta%*%attributes.X + alphaj)
    # Ly.b = exp(log(exp_U) - log(rowSums(exp_U)))
    Ly.b = exp_U/rowSums(exp_U)

    #print(Ly.b)


    #print(head(Ly.b))
    if (case == 3){
      #Use aggregated prob.
      Ly.b = agg.share.prob.v2(Ly.b,menus = menu0)
    }
    if (case == 4){
      #Use aggregated prob.
      Ly.b = agg.share.prob2(Ly.b)
    }

    Ly.b = Ln.i(Ly.b, choice = choice)
    return(log(Ly.b))
  }


  choice.prob0 = choice.prob(c(0, Xi0))
  choice.prob1 = choice.prob(c(0, Xi1))

  Ly.b0 = choice.prob0
  Ly.b1 = choice.prob1
  #print(Ly.b1)
  # dnorm.xi0 = lapply(1:dim_T, function(i)
  #   (log(dnorm(Xi0[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1])))))
  # dnorm.xi1 =  lapply(1:dim_T, function(i)
  #   (log(dnorm(Xi1[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1])))))
  #
  dnorm.xi0 =
    sum(dnorm(Xi0, mean = 0, sd = sqrt(Sigma_J0[1,1]), log =TRUE))
  dnorm.xi1 =
    sum(dnorm(Xi1, mean = 0, sd = sqrt(Sigma_J0[1,1]), log =TRUE))

  ###Use exact formula. Recall xi~N(0,sigma^2).
  ### log(dnorm.xi1/dnorm.xi0) = log exp -1/2 * (sum_xi_1^2 - sum_xi_0^2)/sigma^2.
  dxi =
    -.5*(sum(Xi1^2)-sum(Xi0^2))/Sigma_J0[1,1]

  # print(c(Xi0[[1]],Xi1[[1]]))
  # print(c(dnorm.e1[[1]],dnorm.xi1[[1]]))
  # print(c(dnorm.e0[[1]],dnorm.xi0[[1]]))

  # F = lapply(1:dim_T, function(i) sum(log(Ly.b1[[i]]))
  #            -sum(log(Ly.b0[[i]])) + dxi[[i]])
  #
  # F = lapply(1:dim_T, function(i) sum(log(Ly.b1[[i]]))
  #            -sum(log(Ly.b0[[i]])) + dxi[[i]])

  # F = lapply(1:dim_T, function(i) sum((Ly.b1[[i]]))
  #            -sum((Ly.b0[[i]])) + dxi[[i]])
  F = sum(Ly.b1)
  -sum(Ly.b0) + dxi

  #
  # F = lapply(1:dim_T, function(i) (dnorm.b1[[i]])/
  #              (dnorm.b0[[i]]))
  #
  #F[[1]] > accept.rule
  TrueOrFalse =(F> log(accept.rule))
  #print(do.call(sum,TrueOrFalse))
  #print( F)
  #Update beta0 if accept new draws.
  #acc.rate = lapply(1:dim_T, function(i) sum(TrueOrFalse[[i]])/dim_T)
  #print(unlist(acc.rate))
  #  acc.rate = mean(unlist(TrueOrFalse))
  #print(acc.rate)
  #How to rewrite this?

  swaps = function(a,b,Trues){

    Falses = !Trues
    return(a*Falses + b*Trues)
  }
  Xi0 =
    swaps(Xi0,Xi1,TrueOrFalse)
  #   for (i in 1:dim_T){
  # #    whichTrue = which(TrueOrFalse[[i]])
  #     whichTrue = (TrueOrFalse[[i]])
  #
  #        Xi0[[i]][whichTrue]=
  #       Xi1[[i]][whichTrue]
  #  }

  #print(c("acceptance rate: ",sum(TrueOrFalse)/dim_N))
  #print("next i")
  return(Xi0 = Xi0)
}

myBayesian3ind6.complex2 =function(runs = 10000 , RW = TRUE,
                                   share = share,  attributes.X = attributes.X,
                                   theta_mu , bigD , Sigma_J, case = 1){

  ###Suppose we do not need to draw choices...
  library("dummies")
  library("MCMCpack")
  library("bayesm")

  theta_mu0 = theta_mu
  #epsilon = epsilon_J


  bigD0 = bigD
  Sigma_J0 = Sigma_J
  #theta0 = lapply(1:dim_T, function(i) matrix(runif(dim_N*dim_parameter),dim_N,dim_parameter))

  #theta0 = theta
  #coeff_theta0 = theta0
  # epsilon_J0 =  lapply(1:markets, function(j)
  #   epsilon_J)
  # beta0 = lapply(1:markets, function(k) theta)
  #
  # epsilon_J0 =  lapply(1:markets, function(j)
  #   lapply(1:dim_T, function(i)
  #     rep(0,dim_product)))
  #
  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #           Sigma = bigD0))
  #
  #
  epsilon_J0 =  lapply(1:markets, function(j)
    lapply(1:dim_T, function(i)
      c(0,rnorm(n = (dim_product[[j]][[i]]-1),
                mean = 0,
                sd = sqrt(Sigma_J[1,1])))))
  sub.Xi = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product[[k]][[i]]]))

  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #                                               Sigma = bigD0))
  beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
    mvrnorm(dim_N, mu = theta_mu0, Sigma = bigD0)))


  N = dim_N
  Ts = dim_T


  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  if (case == 2){
    choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2.v2(s = share[[k]][[i]], d = dim_product[[k]][[i]]))))
    choice0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice0[[k]][[i]])))

  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2.v2(s = share[[k]][[i]], d = dim_firm[[k]][[i]]))))
    #head(choice.f[[1]])
    print("case 3")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
    bak.choice = choice.f
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))

  }

  else if (case == 4){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice4(share[[k]][[i]]))))

    print("case 4")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))

    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))

  }
  #gc()
  #else if (case == 1 | case == 0) choice0 = choice$choice



  #Initial values
  output = vector("list", runs)
  l = 1
  #See Gelman et al. (1995) for low-dimensional
  # d.
  rho1 = 1.25 #d = 4
  # rho2 = 1.7  #d = 2
  acc.rate = 1

  ###Controls for MHs.
  if (case == 2){
    r1 = 1.1^2
    #  r2 = 1.1^2
    # r1 = 2^2
    #  r2 = 2^2
  }
  if (case == 3 | case == 4){
    r1 = 1.1^2
    #  r2 = 1.1^2
    # r1 = 2^2
    # r2 = 2^2
  }
  #epsilon_J0 = lapply(1:dim_T, function(i) rep(0,dim_product))
  while (l<=runs){
    #print(c("i= ", l))

    # Update coeff_theta0 It is the (alpha , beta), demeaned.
    #
    # coeff_theta0 = lapply(1:dim_T, function(i)
    #   theta0[[i]] -  t(matrix(rep(c(epsilon_J0[[i]],0,0),dim_N),
    #                           dim_parameter,dim_N)))
    #

    #tmp_coeff = coeff_theta0[[1]] #Panel data.

    #coeff_theta0 ~MVN( alpha,beta, D)

    # Use coeff_theta0 to update theta_mu0 = (mu_alpha,mu_beta) and bigD
    # Post.param = myGibbs4v2.draw(Mu = theta_mu0, D = bigD0, y = tmp_coeff)
    #
    # theta_mu0 = Post.param$mu
    # bigD0 = Post.param$D
    #(beta, mu_beta, Xi0)
    theta_mu0 = myGibbsMu.draw(bigD = bigD0,
                               do.call(rbind,lapply(1:markets, function(i) do.call(rbind,beta0[[i]]))))

    temp_error = lapply(1:markets, function(k) lapply(1:dim_T, function(t)
      beta0[[k]][[t]] - rep.row(theta_mu0,dim_N)))

    errors = do.call(rbind,lapply(1:markets, function(i)
      do.call(rbind,temp_error[[i]])))

    #debug(myGibbsD.draw)
    #bigD0 = myGibbsD.draw(mu_beta,beta)
    # bigD0 = myGibbsD.draw(theta_mu0,do.call(rbind,beta0))
    #print(halton(n = 1000, dim = 2, normal = FALSE))
    bigD0 = myGibbsD.draw(c(0,0),errors)

    #print(bigD0)

    if (case == 1 | case == 2){

      theta.draw = lapply(1:markets, function(k)
        lapply(1:dim_T , function(t)
          myMHbeta.draw.v2(coeff_theta0 = beta0[[k]][[t]],
                        choice = choice0[[k]][[t]],
                        Xi0 = epsilon_J0[[k]][[t]],
                        #rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0 ,
                        attributes.X = attributes.X[[k]][[t]],
                        case = case, Adaptive = TRUE, runs = l)))
    }
    else if (case == 3 | case == 4){
      theta.draw = lapply(1:markets, function(k)
        lapply(1:dim_T , function(t)
          myMHbeta.draw.v2(coeff_theta0 = beta0[[k]][[t]],
                           choice = choice.f[[k]][[t]],
                           Xi0 = epsilon_J0[[k]][[t]],
                           #rho = rho2,
                           dim_T = Ts, menu0 = menus[[k]][[t]],
                           mu = theta_mu0,
                           bigD = bigD0,
                           attributes.X = attributes.X[[k]][[t]],
                           case = case, Adaptive = TRUE, runs = l)))
    }

    #stopCluster(cl)
    #Updated theta0 = (alpha_ijt+e_jt, beta_it)
    beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))
    #theta0 = lapply(1:dim_T, function(i) beta0)
    # acc.rate2 = theta.draw[[1]]$acc.rate

    #08202017 Not sure why this did not work.
    # acc.rate2 = mean(do.call(rbind,
    #                          lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
    #                            theta.draw[[k]][[t]]$acc.rate))))
    #
    #
    #print(acc.rate1)

    #print(acc.rate2)


    #alpha0 = Xi0
    #beta0 = theta0


    # if (case == 3 | case == 4 ) choice.f =
    #   lapply(1:markets, function(k)
    #     lapply(1:dim_T, function(j)
    #       decision8.draw.v2(bak.choice[[k]][[j]],
    #                      beta0 = beta0[[k]][[j]], menu0 = menus[[k]][[j]],
    #                      attributes.X = attributes.X[[k]][[j]],
    #                      epsilon_J = epsilon_J0[[k]][[j]],
    #                      case = case)))
    # else if (case == 2){
    #   choice0 = lapply(1:markets, function(k)
    #     lapply(1:dim_T, function(j)
    #       decision8.draw(choice0[[k]][[j]],
    #                      beta0 = beta0[[k]],
    #                      attributes.X = attributes.X[[k]][[j]],
    #                      epsilon_J = epsilon_J0[[k]][[j]],
    #                      case = case)))
    # }




    ###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
    ### Inputs are demeaned mu, demeaned theta,
    ### Sigma_J, D and xi.
    ### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
    #debug(myMH8Xi3.draw)
    #print(var(as.numeric(do.call(rbind,epsilon_J0))))
    if (case == 2) sub.Xi = lapply(1:markets, function(k)  lapply(1:dim_T, function(j)
      myMH8Xiind.draw.v2(beta0 = beta0[[k]][[j]] ,
                         choice = choice0[[k]][[j]],
                         Xi0 = sub.Xi[[k]][[j]],
                         Sigma_J0 = Sigma_J0 ,
                         rho = rho1, menu0 = menus[[k]][[j]],
                         attributes.X = attributes.X[[k]][[j]],
                         case = case)))
    else if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
      lapply(1:dim_T, function(j)
        myMH8Xiind.draw.v2( beta0 = beta0[[k]][[j]] ,
                            choice = choice.f[[k]][[j]],
                            Xi0 = sub.Xi[[k]][[j]],
                            Sigma_J0 = Sigma_J0,
                            rho = rho1, menu0 = menus[[k]][[j]],
                            attributes.X = attributes.X[[k]][[j]],
                            case = case)))
    #    acc.rate1 = sub.Xi[[1]]$acc.rate

    # acc.rate1 = mean(do.call(rbind,
    #                          lapply(1:markets, function(k) sub.Xi[[k]]$acc.rate)))


    #print(acc.rate2)
    epsilon_J0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i)
        c(0,sub.Xi[[k]][[i]])))
    sub.Xi = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product[[k]][[i]]]))

    Sigma1 = ninvGamma2(0,as.matrix(unlist(sub.Xi)))
    Sigma_J0 = Sigma1*diag(1,2)

    if (print.var == TRUE & l>runs/100*99) print(var(tmp_coeff))

    if (showRuns == TRUE & l>runs/100*99){
      print(c("theta_mu",theta_mu0-mu_theta))
      print(c("bigD"))
      print(bigD0-bigD)
      print("Sigma_J")
      print(var(as.numeric(do.call(rbind,tmp_coeff))))

      print("epsilon_J0")
      print(colSums(do.call(rbind, epsilon_J0)-do.call(rbind, epsilon_J)))
    }
    #print("next i")
    # if (l>runs/2){
    #   j = l - runs/2
    #
    #   if (j == runs/2){
    #     print("final run")
    #     output[[j]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0
    #                        )
    #   }
    #   else  output[[j]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    #   }


    if (l%%5000 == 0){
      print(paste0(c("Run ",l)))
      #print(table(choice0))
    }
    # output[[l]] = list(beta0 = beta0, epsilon_J0 = epsilon_J0,
    #                    mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    output[[l]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)

    l = l + 1

    #print(acc.rate1)
    #print(acc.rate2)
    #if (is.na(acc.rate1) == TRUE) rho1 = .23
    # if (acc.rate1>0.279) rho1 = rho1*r1
    # else if (acc.rate1<0.279) rho1 = rho1/r1
    #if (is.na(acc.rate2) == TRUE) rho2 = .23
    # if (acc.rate2>0.352) rho2 = rho2*r2
    # else if (acc.rate2<0.352) rho2 = rho2/r2
    #print(rho)

  }
  #return(slicing(output))
  return(output)
}


