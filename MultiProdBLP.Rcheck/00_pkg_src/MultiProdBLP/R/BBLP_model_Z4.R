

#Model optimized using Cpp.
# Add temperature for MCMCMC.
# Allow beta_i = deltaZ + v_i.
BBLP_model_Z4 =function(runs = 10000 , repamSig=TRUE, Adaptive = TRUE, N = 50, DrawlnN = FALSE,
                      share = share, menus_FE =menus_FE  ,attributes.X = attributes.X,  newDraw =FALSE,
                      theta_mu , bigD , tryNew = FALSE, fxeffect = FALSE,
                      Sigma_J, case = 1, doLL = TRUE,
                      largeX = FALSE, largeZ = TRUE,
                      runParallel = FALSE, updateDemo = 1,
                      printBeta = FALSE, demographics = Z){
 # require(compiler)
  #enableJIT(3)
  library(compiler)
  compiler::enableJIT(3)
  ###Suppose we do not need to draw choices...
  #library("dummies")
 # library("MCMCpack")
  library("bayesm")
  l
  l
  # if (tryNew == TRUE){
  #   fn.alpha = MHFixAlpha
  #   Sigma_J2 = diag(100,1)
  # } else{
  #   fn.alpha = MHNetDx2
  #   Sigma_J2 = diag(100,1)
  # }

  dim_N = N

  Ts = dim_T
  theta_mu0 = theta_mu
  #epsilon = epsilon_J


  big_demographics =  do.call(rbind,
      lapply(1:markets, function(i)
      do.call(rbind, lapply(1:dim_T,  function(l) demographics[[i]][[l]]))))

  bigD0 = bigD
  #No. of Z var (including constants)
  k=ncol(demographics[[1]][[1]])
  #No. of eqs.
  m = dim(bigD0)[2]
  Sigma_J0 = Sigma_J

  #Priors. for Delta.
  betabar=rep(0,k*m);Bbar=matrix(betabar,ncol=m)
  A=diag(rep(.01,k))
  #A=diag(rep(100,k))

  nu=3; V=nu*diag(m)
  productsize = sum(unlist(dim_product))

#   ##Initialize prod. spec. constants.
#   sub.Xi = lapply(1:markets, function(k)
#     lapply(1:dim_T, function(i) rnorm(n = (dim_product[[k]][[i]]-1),
#                                       mean = 0,
#                                       sd = sqrt(Sigma_J0[1,1]))))
# #     sub.Xi = lapply(1:markets, function(k)
# #       lapply(1:dim_T, function(i) rep(0, (dim_product[[k]][[i]]-1))))
#
#   epsilon_J0 =  lapply(1:markets, function(k)
#     lapply(1:dim_T, function(i)  c(0,sub.Xi[[k]][[i]])))
#
  epsilon_J0 = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i) rnorm(n = (dim_product[[k]][[i]]),
                                      mean = 0,
                                      sd = sqrt(Sigma_J0[1,1]))))

  # no_tier = dim(tier_dumm[[1]][[1]])[1]
  # sub.tier = rep(0,no_tier-1)
  # #sub.tier = rnorm(no_tier-1)
  #
    coeff_tier = matrix(rep(0,dim(menus_FE[[1]][[1]])[1]),nrow = 1)
  #
  #fxeffect = TRUE
    if (fxeffect== TRUE){
    alpha_j0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) matrix(epsilon_J0[[k]][[i]],nrow=1)
             + coeff_tier%*% menus_FE[[k]][[i]]))
  } else if (fxeffect==FALSE){
    alpha_j0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) matrix(epsilon_J0[[k]][[i]],nrow=1)))

  }
  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #                                               Sigma = bigD0))
  coeff_randomBeta = beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
    MASS::mvrnorm(N, mu = rep(0,m), Sigma = bigD0)))




  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  #I rewrote the codes for the prob. of chosen choice in C. So
  #  there is no need to create a sparse matrix for elementwise multiplication.
  if (case == 2){
    # choice0 = lapply(1:markets, function(i)
    #   lapply(1:dim_T, function(j) matrix(sampleDist(n = N, group = dim_product[[i]][[j]],
    #                                                 prob = share[[i]][[j]]), ncol = 1)))
    #
    choice0 = lapply(1:markets, function(i)
      lapply(1:dim_T, function(j) sampleDist(n = N, group = dim_product[[i]][[j]],
                                                    prob = share[[i]][[j]])))

    llPr0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) log(rep(0.1,N))))
  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice0 = lapply(1:markets, function(i)
      lapply(1:dim_T, function(j) sampleDist(n = N, group = dim_firm[[i]][[j]],
                                                    prob = share[[i]][[j]])))

    # choice.f =  lapply(1:markets, function(k)
    #   lapply(1:dim_T, function(i) myDummy(x = choice0[[k]][[i]], p = dim_firm[[k]][[i]])))

    #Choice prob.
    llPr0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) log(rep(0.1,N))))
    #head(choice.f[[1]])
    print("case 3")
    print(head(share[[1]][[1]]))

    #bak.choice = choice.f
    # choice.f =  lapply(1:markets, function(k)
    #   lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))
    #
  }

mkt_share =share
  #Initial values
  output = vector("list", runs)
  l = 1
  #See Gelman et al. (1995) for low-dimensional
  # d.
  optimalJump = c(0.441,0.352,0.316,0.279,0.275,0.266,
                  0.261,0.255,0.261,0.267)
  optimalRho = c(2.4,1.7,1.39,1.25,1.1,1
                 ,0.93,0.87,0.80,0.74)
#I remember the jumping kernel is rooted when called...
    optimalRho = optimalRho^2
  #MH: beta, xi, tier, network
    sub.tier = NULL
  d = c(k, length(unlist(epsilon_J0)), length(sub.tier), 1,1,100)
  lnthd = length(d)
  d[d>10] = 10

  # rhos = rep(0,lnthd)
  # accrate = rep(0,lnthd) #Optimal one
  #
  rhos = optimalRho[d]
  accrate= optimalJump[d]


  rho = rep(1,lnthd)
  rho1 = rho[1]
  rho2 = rho[2]
  rho3 = rho[3]
  rho4 = rho[4]

  ###Controls for MHs.
  if (case == 2){
    r1 = 1.1^2
    r2 = 1.1^2
    # r1 = 2^2
    # r2 = 10^2
  }
  if (case == 3 | case == 4){
    r1 = 1.1^2
    r2 = 1.1^2
    # r1 = 2^2
    # r2 = 2^2
  }
  #out.matrix.error = matrix(0,nrow=runs,ncol = 5)
  #total_param =dim_fixedBeta + m*k + length(bigD0[lower.tri(bigD0,diag=TRUE)])
  #total_dumm =  length(sub.tier)
  total_dumm =  length(coeff_tier)


  accrates = matrix(0,nrow = runs,ncol = lnthd)
  nparamD = length(bigD0[lower.tri(bigD0,diag=TRUE)]) #Total number of elements in D.
  nparamMu = m*k # Total no. of random coeff.

  #out.matrix.para  = matrix(0,nrow=runs,ncol = nparamMu + nparamD + total_dumm +  2)
  out.matrix.para  =
    matrix(0,nrow=runs,ncol = nparamMu + nparamD + 1)
  out.matrix.para.FE  =
    matrix(0,nrow=runs,ncol = 3)
  #  out.matrix.para[l,]  = c(theta_mu0,  bigD0[lower.tri(bigD0,diag=TRUE)],Sigma_J0[1,1])

  out.matrix.ll = matrix(0, nrow = runs, ncol = 1) #Ll.
# beta0 = betaj
# bigD0 = hyper_D
# theta_mu0 = hyper_theta
# choice0 = TrueChoice
  while (l<=runs){
    if (largeZ == TRUE){
    beta_i =do.call(rbind, lapply(1:markets, function(i)
      do.call(rbind, lapply(1:dim_T, function(t)
        coeff_randomBeta[[i]][[t]]))))
    multireg=rmultireg(beta_i,big_demographics,Bbar,A,nu,V)

    theta_mu0 = (multireg$B)
    #if (showMsg == TRUE) print(sub.tier)

    #Mean parameters.
    Xtheta = lapply(1:markets, function(k)
      lapply(1:dim_T , function(t) demographics[[k]][[t]] %*%theta_mu0))

    #print(theta_mu0)
    bigD0 =multireg$Sigma

    }
    else{
      theta_mu0 = MultiProdBLP::myGibbsMu.draw(bigD = bigD0,
        do.call(rbind,lapply(1:markets, function(i) do.call(rbind,beta0[[i]]))))

      #Demean.
      temp_error = lapply(1:markets, function(k) lapply(1:dim_T, function(t)
        beta0[[k]][[t]] - rep.row(theta_mu0,dim_N)))
      #Residual in long form.
      errors = do.call(rbind,lapply(1:markets, function(i)
        do.call(rbind,temp_error[[i]])))

      bigD0 = MultiProdBLP::myGibbsD.draw(c(rep(0,nparamMu)),errors)

    }

#         #Updated theta0 = (alpha_ijt+e_jt, beta_it)
###Debuggging...
# if (case==2) grp = dim_product
# else if (case == 3) grp = dim_firm
#
# . = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
#   drawChoices(beta0 = beta0[[m]][[t]] , N = dim_N, largeX= largeX,
#   share= share[[m]][[t]], c0 = choice0[[m]][[t]] ,alphaj =  alpha_j0[[m]][[t]] ,
#   menus0 = menus[[m]][[t]] , grp = grp[[m]][[t]],
#   attributes.X = attributes.X[[m]][[t]] ,
#   case = case)))
# ##Many draws are really wasted...
# choice0 =lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
#   .[[m]][[t]]$c0))
# print(mean(unlist(lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
#   .[[m]][[t]]$acc.rate)))))

    choice0 = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
      swapChoices(beta0 = beta0[[m]][[t]] , largeX= largeX,
               c0 = choice0[[m]][[t]] ,epsilon_J =  alpha_j0[[m]][[t]] ,
               menus0 = menus[[m]][[t]] ,
               attributes.X = attributes.X[[m]][[t]] ,
               case = case)))

if (runParallel == FALSE){
    theta.draw = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
      drawBeta(coeff_theta0 = beta0[[m]][[t]] ,
               choice = choice0[[m]][[t]] ,
               Xi0 = alpha_j0[[m]][[t]] ,
               rho =  rho[6],
               dim_T = Ts, menu0 = menus[[m]][[t]] ,
               mu = Xtheta[[m]][[t]], largeZ = largeZ,
               bigD = bigD0, largeX = largeX,
               attributes.X = attributes.X[[m]][[t]] ,
               case = case, Adaptive = Adaptive, runs = l)))
} else{
  theta.draw = parLapply(cl = cl,X = 1:markets, function(m)
    lapply(1:dim_T, function(t)
     drawBeta(coeff_theta0 = beta0[[m]][[t]] ,
             choice = choice0[[m]][[t]] ,
             Xi0 = alpha_j0[[m]][[t]] ,
             rho =  rho[6],largeX = largeX, largeZ = largeZ,
             dim_T = Ts, menu0 = menus[[m]][[t]] ,
             mu = Xtheta[[m]][[t]],
             bigD = bigD0,
             attributes.X = attributes.X[[m]][[t]] ,
             case = case, Adaptive = Adaptive, runs = l)))
}
    coeff_randomBeta = beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))

    acc.rate2 =do.call(rbind,
                       lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
                         theta.draw[[k]][[t]]$acc.rate)))
    #acc.rate2 = mean(as.numeric(acc.rate2))
    acc.rate2 = mean(unlist(acc.rate2))
#
    if (acc.rate2>=optimalJump[10]){
      rho[6] = rho[6]*1.1
    } else rho[6] = rho[6]/1.1

 if (updateDemo == 1){
      Demo.draw= lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
        drawDemos(coeff_theta0 = coeff_randomBeta[[m]][[t]] ,
                   Z_0 = demographics[[m]][[t]][,2:k] ,
                   mu = theta_mu0 , varZ = diag(2),
                   rho =  rho[3],
                   dim_T = Ts, Xtheta0 = Xtheta[[m]][[t]] ,
                   bigD = bigD0,
                   case = case, Adaptive = FALSE, runs = l)))

      demographics =  lapply(1:markets, function(i)
        lapply(1:dim_T,  function(l)
          Demo.draw[[i]][[l]]$Z))

      big_demographics =  do.call(rbind,
                                  lapply(1:markets, function(i)
                                    do.call(rbind, lapply(1:dim_T,
                                                          function(l) demographics[[i]][[l]]))))

      #Mean parameters.
      Xtheta = lapply(1:markets, function(k)
        lapply(1:dim_T , function(t) demographics[[k]][[t]] %*%theta_mu0))
      acc.rate3 =do.call(rbind,
                         lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
                           Demo.draw[[k]][[t]]$acc.rate)))
      #acc.rate2 = mean(as.numeric(acc.rate2))
      acc.rate3 = mean(unlist(acc.rate3))
      #
      if (acc.rate3>=optimalJump[k]){
        rho[3] = rho[3]*1.1
      } else rho[3] = rho[3]/1.1
    }
else if (updateDemo == 2){
    Demo.draw= lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
      drawDemos2(coeff_theta0 = coeff_randomBeta[[m]][[t]] ,
                Z_0 = demographics[[m]][[t]][,2:k] ,
                mu = theta_mu0 , varZ = diag(2),
               rho =  rho[3],
               dim_T = Ts, Xtheta0 = Xtheta[[m]][[t]] ,
               bigD = bigD0,
               case = case, Adaptive = FALSE, runs = l)))

    demographics =  lapply(1:markets, function(i)
          lapply(1:dim_T,  function(l)
            Demo.draw[[i]][[l]]$Z))

    big_demographics =  do.call(rbind,
          lapply(1:markets, function(i)
          do.call(rbind, lapply(1:dim_T,
          function(l) demographics[[i]][[l]]))))

    #Mean parameters.
    Xtheta = lapply(1:markets, function(k)
      lapply(1:dim_T , function(t) demographics[[k]][[t]] %*%theta_mu0))
    acc.rate3 =do.call(rbind,
                       lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
                         Demo.draw[[k]][[t]]$acc.rate)))
    #acc.rate2 = mean(as.numeric(acc.rate2))
    acc.rate3 = mean(unlist(acc.rate3))
    #
    if (acc.rate3>=optimalJump[k]){
      rho[3] = rho[3]*1.1
    } else rho[3] = rho[3]/1.1
}
#
#
#     llPr0 =  lapply(1:markets, function(k)
#       lapply(1:dim_T, function(i) MultiProdBLP::calLL(b = beta0[[k]][[i]], Xi0 = alpha_j0[[k]][[i]],
#         attributes.X = attributes.X[[k]][[i]],choice = choice0[[k]][[i]],
#         menu0 = menus[[m]][[t]]         ,case = case)))
    ###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
    ### Inputs are demeaned mu, demeaned theta,
    ### Sigma_J, D and xi.
    ### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
    #debug(myMH8Xi3.draw)
    #print(var(as.numeric(do.call(rbind,epsilon_J0))))
      sub.Xi = lapply(1:markets, function(k)
        lapply(1:dim_T, function(h)
          drawEpsilons(beta0 = beta0[[k]][[h]] , temperature = 1,
               choice = choice0[[k]][[h]], alpha0 = alpha_j0[[k]][[h]],
               Xi0 = epsilon_J0[[k]][[h]],runs = l,largeX = largeX,
               Sigma_J0 = Sigma_J0 , Adaptive = FALSE,
               rho = rho[2],  menu0 = menus[[k]][[h]],
               attributes.X = attributes.X[[k]][[h]],dimk1 =  productsize,
               case = case)))
      #    acc.rate1 = sub.Xi[[1]]$acc.rate

      epsilon_J0 = lapply(1:markets, function(k)
        lapply(1:dim_T, function(i)
          sub.Xi[[k]][[i]]$epsilon_J0))
      accrates[l,2] = mean(unlist(
         lapply(1:markets, function(k)  lapply(1:dim_T, function(h)
           sub.Xi[[k]][[h]]$acc.rate))))
      alpha_j0 = lapply(1:markets, function(k)
        lapply(1:dim_T, function(i)
          sub.Xi[[k]][[i]]$alpha0))
      if (accrates[l,2]>=optimalJump[10]){
        rho[2] = rho[2]*1.1
      } else rho[2] = rho[2]/1.1

      Sigma_J0 =  MultiProdBLP::myGibbsD.draw(0,matrix(unlist(epsilon_J0),ncol=1))
    #print(Sigma_J0[1,1])
      # #cat("(acc6,acc2) = ",acc.rate2 ,accrates[l,2],"\n")
      #
      # #print(acc.rate2)

#debug(drawFEAlpha)
    if (fxeffect == TRUE){
      coeff_FE = drawFEAlpha(beta0 = beta0 , temperature = 1,
                       choice = choice0, alpha0 = alpha_j0,
                       Xi0 = coeff_tier,runs = l, dummyVar = menus_FE,
                       Sigma_J0 = matrix(1) ,Adaptive = FALSE,
                       rho = rho[3],  menu0 = menus,largeX = largeX,
                       attributes.X = attributes.X,
                       case = case)
      alpha_j0  =  coeff_FE$alpha0
      coeff_tier  = coeff_FE$Xi0
      if (coeff_FE$acc.rate != 0){
        rho[3] = rho[3]*1.1
      } else rho[3] = rho[3]/1.1
    }
      #print(coeff_FE$acc.rate)
      #if (accrates[l,3]>=optimalJump[2]){

#          print(Sigma_J0)
    if (doLL == TRUE){
      ll =sum(unlist(llPr0))

    }
    else ll = 0
    #print(ll[[1]][[1]])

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


    # out.matrix.error[l,] = c(iv.coeff,as.numeric(Sigma_J0))
    # out.matrix.para[l,]  = c(theta_mu0,  bigD0[lower.tri(bigD0,diag=TRUE)],
    #                          coeff_tier[,2:(total_dumm+1)],Sigma_J2[1,1],Sigma_J0[1,1])
    #
    out.matrix.para[l,]  = c(theta_mu0,  bigD0[lower.tri(bigD0,diag=TRUE)],Sigma_J0[1,1])
    if (fxeffect == TRUE) out.matrix.para.FE[l,]  = c(coeff_tier)
    out.matrix.ll[l,]  = ll
    #print( out.matrix.para.FE[l,])
    if (l%%5000 == 0){
      print(paste0(c("Run ",l)))
      #print(table(choice0))
    }
    if (printBeta==TRUE & l%%500 == 0 & updateDemo != 0) cat(out.matrix.para[l,], acc.rate3, "\n")
    else if (printBeta==TRUE & l%%500 == 0 & updateDemo == 0) cat(out.matrix.para[l,], "\n")

    # output[[l]] = list(beta0 = beta0, epsilon_J0 = epsilon_J0,
    #                    mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    #output[[l]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    #test = accrates[l,]>accrate
    #rho = rho*1.1*test + (1-test)*rho/1.1

    #Reset if the jumping para explodes.
    #if (l >1000 & accrates[l,4]< 0.001) rho[4] = optimalRho[d[4]]
    l = l + 1


  }
  #return(slicing(output))
  return(list(param = out.matrix.para, param_FE = out.matrix.para.FE,
              ll = out.matrix.ll))
}

