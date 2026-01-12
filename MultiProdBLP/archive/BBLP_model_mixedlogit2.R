

#Model optimized using Cpp.
# Add temperature for MCMCMC.
# Allow beta_i = deltaZ + v_i.
# Remove arg share and draws from the global environment.
BBLP_model_mixedlogit2 =function(runs = 10000 , repamSig=TRUE, Adaptive = TRUE, N = 50, DrawlnN = FALSE,
                      menus_FE =menus_FE  ,attributes.X = attributes.X, updateLL = F,
                      oldX, newDraw =FALSE, drawE = TRUE, randomBeta = FALSE,
                      theta_mu , bigD , tryNew = FALSE, fxeffect = FALSE,
                      Sigma_J, case = 1, doLL = FALSE, thinning = 100,
                      burnin = 0, menus = menus,
                      largeX = FALSE, largeZ = TRUE, M = 5000,
                      runParallel = FALSE, updateC = FALSE, updateZ = FALSE,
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
  library("MASS")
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
  # big_demographics =  do.call(rbind,
  #     lapply(1:markets, function(i)
  #     do.call(rbind, lapply(1:dim_T,  function(l) demographics[[i]][[l]]))))

  bigD0 = bigD
  #No. of Z var (including constants)
  k=ncol(demographics[[1]][[1]])
  # Assume no random coeff. for the moment.
  #k = 0
  #No. of eqs.
  m = dim(bigD0)[2]
  Sigma_J0 = Sigma_J

  nparamD = length(bigD0[lower.tri(bigD0,diag=TRUE)]) #Total number of elements in D.
  #nparamMu = m*k # Total no. of random coeff.
  #nparamMu = length(coeff_fixedBeta)
  nparamMu = length(theta_mu0)



  #Priors. for Delta.
 # betabar=rep(0,k*m);Bbar=matrix(betabar,ncol=m)
#  A=diag(rep(.01,k))
  #A=diag(rep(100,k))

 # nu=3; V=nu*diag(m)

if (case == 2){
  grp  = dim_product
  share.prob = share
}
  else if (case == 3){
    grp  = dim_firm
    share.prob = share.firm
  }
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
  if (drawE){
    epsilon_J0 = lapply(1:markets, function(k)
      lapply(1:Ts, function(i) rnorm(n = (dim_product[[k]][[i]]),
                                        mean = 0,
                                        sd = sqrt(Sigma_J0[1,1]))))
  } else epsilon_J0 = lapply(1:markets, function(k)
    lapply(1:Ts, function(i) rep(0, dim_product[[k]][[i]])))



   total_prd = sum(unlist(dim_product, use.names = F))
  # no_tier = dim(tier_dumm[[1]][[1]])[1]
  # sub.tier = rep(0,no_tier-1)
  # #sub.tier = rnorm(no_tier-1)
  #
    coeff_tier = matrix(rep(0,dim(menus_FE[[1]][[1]])[1]),nrow = 1)
  #
  #fxeffect = TRUE
    if (fxeffect){
    alpha_j0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) matrix(epsilon_J0[[k]][[i]],nrow=1)
             + coeff_tier%*% menus_FE[[k]][[i]]))
  } else {
    alpha_j0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) matrix(epsilon_J0[[k]][[i]],nrow=1)))
    }
  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #                                               Sigma = bigD0))

    #Theta_mu0 has the total # of coefficients.
    # The first m rows of data matrix have random coefficients (constant + unobs. errors).
    # The rest of matrix is arranged as needed...
    if (randomBeta){
      coeff_randomBeta = beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
        MASS::mvrnorm(N, mu = rep(0,m), Sigma = bigD0)))
      coeff_fixedBeta = matrix(rep(0,nparamMu-m), nrow = 1)
      coeff_randomBeta_mu = matrix(rep(0, m), nrow = 1)
      beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
       cbind(coeff_randomBeta[[k]][[i]], MultiProdBLP::rep.row(coeff_fixedBeta,N))))

      }
    else{
      coeff_fixedBeta = matrix(rep(0,nparamMu), nrow = 1)
      coeff_randomBeta = beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
        MASS::mvrnorm(N, mu = rep(0,m), Sigma = bigD0)))
    }


  #print(case)
  ##Initial values
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  #I rewrote the codes for the prob. of chosen choice in C. So
  #  there is no need to create a sparse matrix for elementwise multiplication.
  if (case == 2){
    # choice0 = lapply(1:markets, function(i)
    #   lapply(1:dim_T, function(j) matrix(sampleDist(n = N, group = dim_product[[i]][[j]],
    #                                                 prob = share[[i]][[j]]), ncol = 1)))
    #
    choice0 = lapply(1:markets, function(i)
      lapply(1:dim_T, function(j) MultiProdBLP::sampleDist(n = N, group = dim_product[[i]][[j]],
                                                    prob = share[[i]][[j]])))


    # choice0 = lapply(1:markets, function(i)
    #   lapply(1:dim_T, function(j) sample(tmp.c[[i]][[j]], N)))

    # llPr0 =  lapply(1:markets, function(k)
    #   lapply(1:dim_T, function(i) log(rep(0.1,N))))
  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    # choice0 = lapply(1:markets, function(i)
    #   lapply(1:dim_T, function(j) sampleDist(n = N, group = dim_firm[[i]][[j]],
    #                                                 prob = share[[i]][[j]])))
    #
    choice0 = lapply(1:markets, function(i)
      lapply(1:dim_T, function(j) MultiProdBLP::sampleDist(n = N, group = dim_firm[[i]][[j]],
                                             prob = share.firm[[i]][[j]])))

    # choice.f =  lapply(1:markets, function(k)
    #   lapply(1:dim_T, function(i) myDummy(x = choice0[[k]][[i]], p = dim_firm[[k]][[i]])))

    #Choice prob.
    # llPr0 =  lapply(1:markets, function(k)
    #   lapply(1:dim_T, function(i) log(rep(0.1,N))))
    #head(choice.f[[1]])
    print("case 3")


    #bak.choice = choice.f
    # choice.f =  lapply(1:markets, function(k)
    #   lapply(1:dim_T, function(i) dummy(choice.f[[k]][[i]])))
    #
  }

  else if (case == 0) choice0 = tmp.c
  else if (case == 1) choice0 = lapply(1:markets, function(i)
    lapply(1:dim_T, function(j) sample(tmp.c[[i]][[j]], N)))

     llPr0 =  lapply(1:markets, function(k)
       lapply(1:dim_T, function(i) log(rep(1e-99,N))))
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
  d = c(k, length(unlist(epsilon_J0, use.names = F)), length(sub.tier), 1,1,100)
  lnthd = length(d)
  d[d>10] = 10

  # rhos = rep(0,lnthd)
  # accrate = rep(0,lnthd) #Optimal one
  #
  rhos = optimalRho[d]
  accrate= optimalJump[d]
  if (Adaptive == TRUE) optimalScale = optimalJump[6]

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

  #Initial values
  tmp = seq(from =  burnin, to = runs, by = thinning)
  lng_output = length(tmp)
  output = vector("list", lng_output)
  l = 1
  ix = 1

  #print(m + length(coeff_fixedBeta) + nparamD + 1)
  #out.matrix.para  = matrix(0,nrow=runs,ncol = nparamMu + nparamD + total_dumm +  2)
  if (randomBeta) out.matrix.para  = matrix(0,nrow=lng_output,ncol = nparamMu + nparamD + 1)
  else out.matrix.para  = matrix(0,nrow=lng_output,ncol = nparamMu + 1)

  out.matrix.para.FE  = matrix(0,nrow=lng_output,ncol = 3)
  #  out.matrix.para[l,]  = c(theta_mu0,  bigD0[lower.tri(bigD0,diag=TRUE)],Sigma_J0[1,1])

  out.matrix.ll = matrix(0, nrow = lng_output, ncol = 1) #Ll.

  accrates = matrix(0,nrow = runs,ncol = lnthd)
 if (runParallel){
  library(foreach)
  library(doParallel)
  library(parallel)
  ### Run over a smaller number to check coverage of targets
  ### Run model in parallel
  ## Use option cl.cores to choose an appropriate cluster size.
  # Calculate the number of cores
  no_cores <- detectCores() -1
  # Initialize cluster object
  #n.chains <- 2 # Ideally, have a chain per core in your computer
  cl <- makeCluster(no_cores)
  registerDoParallel(cl)
  #
  # drawBeta(coeff_theta0 = coeff_randomBeta[[m]][[t]] ,
  #          choice = choice0[[m]][[t]] , Ly.b0 = NULL,
  #          Xi0 = alpha_j0[[m]][[t]] ,
  #          rho =  rho[6],largeX = largeX, largeZ = largeZ,
  #          dim_T = Ts, menu0 = menus[[m]][[t]] ,
  #          mu = Xtheta[[m]][[t]][1,], fixedBeta = coeff_fixedBeta,
  #          bigD = bigD0,
  #          attributes.X = attributes.X[[m]][[t]] ,
  #          case = case, Adaptive = Adaptive, runs = l)))

  # clusterExport(cl, c("coeff_randomBeta","choice0", "alpha_j0", "rho[6]", "runs", "largeX",
  #                     "largeZ", "Ts", "menus" , "Xtheta",
  #                     "coeff_fixedBeta","bigD0", "Adaptive","attributes.X",
  #                     "case"))
  #
  clusterExport(cl, c("dim_T"))
  clusterSetRNGStream(cl = cl, iseed = 2017)
 }



  while (l<=runs){


# beta0 is a nxk matrix. k is # of attributes in X.
#  coeff_randomBeta is a n x m matrix. m is # of random coefficents.
#  coeff_randomBeta ~ N(coeff_randomBeta_mu, bigD0).
#  coeff_fixedBeta is a 1x(k-m) matrix for fixed coefficients
#   that multiplied with Xs.
#  coeff_randomBeta_mu

# Draw mean and var. of random coefficeints.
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
      coeff_randomBeta_mu = MultiProdBLP::myGibbsMu.draw(bigD = bigD0,
        do.call(rbind,lapply(1:markets, function(i)
          do.call(rbind,coeff_randomBeta[[i]]))))
      # Xtheta = lapply(1:markets, function(k)
      #   lapply(1:dim_T , function(t)  rep.row(coeff_randomBeta_mu,dim_N)))
      #Demean.
      temp_error = lapply(1:markets, function(k) lapply(1:dim_T, function(t)
        coeff_randomBeta[[k]][[t]] - rep.row(coeff_randomBeta_mu,dim_N)))
      #Residual in long form.
      errors = do.call(rbind,lapply(1:markets, function(i)
        do.call(rbind,temp_error[[i]])))

      bigD0 = MultiProdBLP::myGibbsD.draw(c(rep(0,nparamMu)),errors)


    }


    #Draw random coefficients.
    if (runParallel == FALSE){
      theta.draw = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
        drawBeta(coeff_theta0 = coeff_randomBeta[[m]][[t]] ,
                 choice = choice0[[m]][[t]] , Ly.b0 = llPr0[[m]][[t]],
                 Xi0 = alpha_j0[[m]][[t]] ,
                 rho =  rho[6],  fixedBeta = coeff_fixedBeta,
                 dim_T = Ts, menu0 = menus[[m]][[t]] ,
                 mu = matrix(coeff_randomBeta_mu, nrow = 1), largeZ = largeZ,
                 bigD = bigD0, largeX = largeX,
                 attributes.X = attributes.X[[m]][[t]] ,
                 case = case, Adaptive = Adaptive, runs = l)))
    } else{
      theta.draw = parLapply(cl = cl,X = 1:markets, function(m)
        lapply(1:dim_T, function(t)
          MultiProdBLP::drawBeta(coeff_theta0 = coeff_randomBeta[[m]][[t]] ,
                            choice = choice0[[m]][[t]] , Ly.b0 = llPr0[[m]][[t]],
                            Xi0 = alpha_j0[[m]][[t]] ,
                            rho =  rho[6],largeX = largeX, largeZ = largeZ,
                            dim_T = Ts, menu0 = menus[[m]][[t]] ,
                            mu =  matrix(coeff_randomBeta_mu, nrow = 1), fixedBeta = coeff_fixedBeta,
                            bigD = bigD0,
                            attributes.X = attributes.X[[m]][[t]] ,
                            case = case, Adaptive = Adaptive, runs = l)))
    }
    if (randomBeta==FALSE) coeff_randomBeta = beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))
    else{
      beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))
      coeff_randomBeta = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$randomBetas))

    }
    llPr0 = lapply(1:markets, function(k) lapply(1:dim_T,
            function(t) theta.draw[[k]][[t]]$LoglogitP))
    acc.rate2 =do.call(rbind,
                       lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
                         theta.draw[[k]][[t]]$acc.rate)))
    #acc.rate2 = mean(as.numeric(acc.rate2))
    #print("pass1")
    acc.rate2 = mean(unlist(acc.rate2, use.names = F))
    #
    if (acc.rate2>=optimalJump[10]){
      rho[6] = rho[6]*1.1
    } else rho[6] = rho[6]/1.1



    if (drawE){
      sub.Xi = lapply(1:markets, function(k)
        lapply(1:dim_T, function(h)
          drawEpsilons3(beta0 = beta0[[k]][[h]] , temperature = 1,
                       choice = choice0[[k]][[h]], alpha0 = alpha_j0[[k]][[h]],
                       Xi0 = epsilon_J0[[k]][[h]],runs = l,largeX = largeX,
                       Sigma_J0 = Sigma_J0 , Adaptive = F, Ly.b0 = llPr0[[k]][[h]],
                       rho = rho[2],  menu0 = menus[[k]][[h]], dimk1 = total_prd,
                       attributes.X = attributes.X[[k]][[h]],
                       case = case)))
      #    acc.rate1 = sub.Xi[[1]]$acc.rate

      epsilon_J0 = lapply(1:markets, function(k)
        lapply(1:dim_T, function(i)
          sub.Xi[[k]][[i]]$epsilon_J0))
      llPr0 = lapply(1:markets, function(k)
        lapply(1:dim_T, function(i)
          sub.Xi[[k]][[i]]$ll))
      # . = lapply(1:markets, function(k)
      #   lapply(1:dim_T, function(i)
      #     epsilon_J0[[k]][[i]][2:dim_product]))
      . = lapply(1:markets, function(k)
        lapply(1:dim_T, function(i)
          (sub.Xi[[k]][[i]]$epsilon_J0)[2:dim_product[[k]][[i]]]))
      accrates[l,2] = mean(unlist(
        lapply(1:markets, function(k)  lapply(1:dim_T, function(h)
          sub.Xi[[k]][[h]]$acc.rate)), use.names = F))
      alpha_j0 = lapply(1:markets, function(k)
        lapply(1:dim_T, function(i)
          sub.Xi[[k]][[i]]$alpha0))
      if (accrates[l,2]>=optimalJump[10]){
        rho[2] = rho[2]*1.1
      } else rho[2] = rho[2]/1.1

      Sigma_J0 =  MultiProdBLP::myGibbsD.draw(0,matrix(unlist(., use.names = F),ncol=1))
      #      Sigma_J0 =  MultiProdBLP::myGibbsD.draw(0,matrix(unlist(epsilon_J0),ncol=1))
      #print(Sigma_J0[1,1])
      # #cat("(acc6,acc2) = ",acc.rate2 ,accrates[l,2],"\n")
      #
      # #print(acc.rate2)
    }
    # if (updateLL) llPr0 = lapply(1:markets, function(k)
    #   lapply(1:dim_T, function(i)
    #     calMNL(a = matrix(alpha_j0[[k]][[i]],nrow=1),
    #            m = menus[[k]][[i]], largeX = largeX,
    #            b = beta0[[k]][[i]], case = case,
    #            ch = choice0[[k]][[i]],
    #            X = attributes.X[[k]][[i]])))
    if (optionB==0)  . = drawFEBeta(fixedBeta = coeff_fixedBeta, randomBeta = coeff_randomBeta, dim_T = Ts, temperature = 1,
                                    choice = choice0, alpha0 = alpha_j0,
                                    runs = l,
                                    Adaptive = Adaptive,
                                    rho = rho[1],  menu0 = menus,
                                    largeX = largeX, largeZ = largeZ,
                                    attributes.X = attributes.X,
                                    case = case)
    else . = drawFEBeta3(fixedBeta = coeff_fixedBeta, randomBeta = coeff_randomBeta, dim_T = Ts, temperature = 1,
                         choice = choice0, alpha0 = alpha_j0,
                         runs = l, scale = optimalScale,
                         Adaptive = F, Ly.b0 = llPr0,
                         rho = rho[1],  menu0 = menus,
                         largeX = largeX, largeZ = largeZ,
                         attributes.X = attributes.X,
                         case = case)
    coeff_fixedBeta  =  .$bigBeta0
    #print(coeff_fixedBeta)
    beta0 = .$coeff_theta0
    #print(.$acc.rate)
    accrates[l,1] = .$acc.rate
    if (accrates[l,1] >= optimalJump[6]){
      rho[1] = rho[1]*1.1
    } else rho[1] = rho[1]/1.1
         #Updated theta0 = (alpha_ijt+e_jt, beta_it)


    #print("pass1")
# if (Adaptive==FALSE){
#     if (l>100){
#       l1 = l - 99
#       if(mean(accrates[l1:l,1]) >= optimalJump[6]){
#         #if((accrates[l,1]) >= optimalJump[6]){
#         rho[1] = rho[1]*1.1
#       } else rho[1] = rho[1]/1.1
#     }
#     else{
#         if (.$acc.rate >= optimalJump[6]){
#         rho[1] = rho[1]*1.1
#       } else rho[1] = rho[1]/1.1
#     }
# }
    #print(rho[1])
  #  print(ix)
    if (updateZ == TRUE){
      Demo.draw = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
        drawDemosAtt(coeff_theta0 = beta0[[m]][[t]] , choice = choice0[[m]][[t]],
                  Z_0 = demographics[[m]][[t]][,2:k] , att0 = attributes.X[[m]][[t]],
                  varZ = diag(2),  alpha0 = alpha_j0[[m]][[t]],
                  rho =  rho[4], oldX = oldX[[m]][[t]],
                  dim_T = Ts, largeX = largeX, menu0 = menus[[m]][[t]] ,
                  case = case, Adaptive = Adaptive, runs = l)))

      demographics =  lapply(1:markets, function(i)
        lapply(1:dim_T,  function(l)
          Demo.draw[[i]][[l]]$Z))
      attributes.X =  lapply(1:markets, function(i)
        lapply(1:dim_T,  function(l)
          Demo.draw[[i]][[l]]$att0))

      # big_demographics =  do.call(rbind,
      #       lapply(1:markets, function(i)
      #       do.call(rbind, lapply(1:dim_T,
      #       function(l) demographics[[i]][[l]]))))
      #
      # #Mean parameters.
      # Xtheta = lapply(1:markets, function(k)
      #   lapply(1:dim_T , function(t) demographics[[k]][[t]] %*%theta_mu0))
      acc.rate3 =do.call(rbind,
                         lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
                           Demo.draw[[k]][[t]]$acc.rate)))
      #acc.rate2 = mean(as.numeric(acc.rate2))
      acc.rate3 = mean(unlist(acc.rate3, use.names = F))
      if ( acc.rate3>=optimalJump[10]){
        rho[4] = rho[4]*1.1
      } else rho[4] = rho[4]/1.1
    }
    ###Debuggging...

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

    if (updateC==TRUE){

      ##Update draws consistent with mkt shares by MH.
      #if (runs%% 100 == 0)
      #    . = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
      # drawChoices2(beta0 = beta0[[m]][[t]] , largeX= largeX, temperature = 1,
      #             c0 = choice0[[m]][[t]] ,  alphaj =  alpha_j0[[m]][[t]] ,
      #             menus0 = menus[[m]][[t]], grp = grp[[m]][[t]],
      #             attributes.X = attributes.X[[m]][[t]] , sh =share.prob[[m]][[t]],
      #             case = case)))
      #   if (l%%500 == 0) cat("Avg. rate of updating c0 is = ",mean(unlist(lapply(1:markets, function(m)  lapply(1:dim_T,
      #                        function(t) .[[m]][[t]]$acc.rate)))),"\n")
      #   choice0 = lapply(1:markets, function(m)  lapply(1:dim_T,
      #       function(t) .[[m]][[t]]$c0))

      # Then update the given draws using Gibbs sampling.
      if (!updateLL) choice0 = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
        swapChoices(beta0 = beta0[[m]][[t]] , largeX= largeX, temperature = 1,
                    c0 = choice0[[m]][[t]] ,epsilon_J =  alpha_j0[[m]][[t]] ,
                    menus0 = menus[[m]][[t]] ,
                    attributes.X = attributes.X[[m]][[t]] ,
                    case = case)))
      else{
        . = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
          swapChoices(beta0 = beta0[[m]][[t]] , largeX= largeX, temperature = 1,
                      c0 = choice0[[m]][[t]] ,epsilon_J =  alpha_j0[[m]][[t]] ,
                      menus0 = menus[[m]][[t]] , updateLL = T,
                      attributes.X = attributes.X[[m]][[t]] ,
                      case = case)))
        choice0 = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
          .[[m]][[t]]$c0))
        llPr0 = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
          .[[m]][[t]]$ll))
      }
    }
      #print(coeff_FE$acc.rate)
      #if (accrates[l,3]>=optimalJump[2]){

#          print(Sigma_J0)
    if (doLL == TRUE){
      ll =sum(unlist(llPr0, use.names = F))
    } else ll = 0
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
    #out.matrix.para[l,]  = c(theta_mu0,  bigD0[lower.tri(bigD0,diag=TRUE)],Sigma_J0[1,1])
      # if (((l-burnin)%%thinning) == 1){
      #   if (ix<=lng_output){
      #     print(c(coeff_randomBeta_mu, coeff_fixedBeta,  bigD0[lower.tri(bigD0,diag=TRUE)], Sigma_J0[1,1]))
      #
      #   }
      #   print(dim(out.matrix.para))
      #   print(out.matrix.para)
    if (printBeta==TRUE & l%%500 == 0) cat( c(coeff_randomBeta_mu, coeff_fixedBeta,  bigD0[lower.tri(bigD0,diag=TRUE)], Sigma_J0[1,1]), " acc3 = ", 0, "\n")

    if (l==tmp[ix]){
        if (randomBeta == FALSE) out.matrix.para[ix,]  = c(coeff_fixedBeta,  Sigma_J0[1,1])
        else out.matrix.para[ix,]  = c(coeff_randomBeta_mu, coeff_fixedBeta,  bigD0[lower.tri(bigD0,diag=TRUE)], Sigma_J0[1,1])
        if (fxeffect == TRUE) out.matrix.para.FE[ix,]  = c(coeff_tier)
        out.matrix.ll[ix,]  = ll

        ix = ix + 1
      }


    if (l%%5000 == 0){
      print(paste0(c("Run ",l)))
      #print(table(choice0))
    }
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

