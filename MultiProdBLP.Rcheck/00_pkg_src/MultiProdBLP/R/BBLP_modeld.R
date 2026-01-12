

#Model optimized using Cpp.
# Add temperature for MCMCMC.
# Allow beta_i = deltaZ + v_i.
# Remove arg share and draws from the global environment.
# Generalize for parallel computation & lots of fixed effects...

BBLP_MC3d =function(runs = 10000 , repamSig=TRUE, Adaptive = TRUE, N = 50, DrawlnN = FALSE,
                   menus_FE =menus_FE  ,attributes.X = attributes.X, updateLL = F, MC3rate = .243,
                   oldX, newDraw =FALSE, drawE = TRUE, randomBeta = FALSE,
                   theta_mu , bigD , tryNew = FALSE, fxeffect = FALSE,
                   Sigma_J, case = 1, doLL = FALSE, thinning = 100,
                   burnin = 0, menus = menus, MC3 = T, nchain = 2, temperatures = NULL,
                   largeX = FALSE, largeZ = TRUE, M = 5000, startMC3 = NULL,
                   runParallel = FALSE, updateC = FALSE, updateZ = FALSE,
                   printBeta = FALSE, demographics = Z, c= NULL){
 # require(compiler)
  if (is.null(startMC3)) startMC3 = runs/2
  else cat("MC3 starts after ", startMC3, "Runs \n")
  #enableJIT(3)
  library(compiler)
  compiler::enableJIT(3)
  cnt_MC3 = 0
  total_MC3 = 0
  acc_mc3 = 0
  ###Suppose we do not need to draw choices...
  #library("dummies")
 # library("MCMCpack")
  library("bayesm")
  library("MultiProdBLP")
  #library("CppCodes")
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
 # big_demographics = matrix(rep(1,dim_N), ncol=1)
  bigD0 = bigD
  #No. of Z var (including constants)
  #k=ncol(demographics[[1]][[1]])
  # Assume no random coeff. for the moment.
  #k = 0
  #No. of eqs.
  m = dim(bigD0)[2]
  Sigma_J0 = Sigma_J

  nparamD = length(bigD0[lower.tri(bigD0,diag=TRUE)]) #Total number of elements in D.
  #nparamMu = m*k # Total no. of random coeff.
  #nparamMu = length(coeff_fixedBeta)
  nparamMu = length(theta_mu0)
  if (randomBeta){
    k = nparamMu - m

    #Priors. for Delta.
    betabar=rep(0,1*m);Bbar=matrix(betabar,ncol=m)
    A=matrix(rep(.01,1))
    #A=diag(rep(100,k))
    solA = as.numeric(solve(A))
    nu=3
    V=nu*diag(m)

  }
  else k = nparamMu


if (case == 2){
  grp  = dim_product
  share.prob = share
} else if (case == 3){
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
      coeff_randomBeta = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
        MASS::mvrnorm(N, mu = rep(0,m), Sigma = bigD0)))
      coeff_fixedBeta = matrix(rep(0,nparamMu-m), nrow = 1)
      coeff_randomBeta_mu = matrix(rep(0, m), nrow = 1)
      beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
       cbind(coeff_randomBeta[[k]][[i]], MultiProdBLP::rep.row(coeff_fixedBeta,N))))
      } else{
        coeff_fixedBeta = matrix(rep(0,nparamMu), nrow = 1)
        coeff_randomBeta = beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
        MASS::mvrnorm(N, mu = rep(0,m), Sigma = bigD0)))
        coeff_randomBeta_mu = matrix(rep(0, m), nrow = 1)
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
    if (is.null(c))     choice0 = lapply(1:markets, function(i)
      lapply(1:dim_T, function(j) MultiProdBLP::sampleDist(n = N, group = dim_firm[[i]][[j]],
                                                           prob = share.firm[[i]][[j]])))

    else{
      choice0 = c
      print("Use default choice sequences.")
      }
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
#  d = c(k, length(unlist(epsilon_J0, use.names = F)), length(sub.tier), 1,1,100)
    d = c(k, length(unlist(epsilon_J0, use.names = F)), 1, 1,1,100)
  lnthd = length(d)
  d[d>10] = 10

  # rhos = rep(0,lnthd)
  # accrate = rep(0,lnthd) #Optimal one
  #
  rhos = optimalRho[d]
  optimalAccrate = accrate= optimalJump[d]
   optimalScale = optimalJump[6]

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

  out.matrix.para.FE  = matrix(0,nrow=lng_output,ncol = length(coeff_tier))
  #  out.matrix.para[l,]  = c(theta_mu0,  bigD0[lower.tri(bigD0,diag=TRUE)],Sigma_J0[1,1])

  out.matrix.ll = matrix(0, nrow = lng_output, ncol = 1) #Ll.

  accrates = matrix(0,nrow = runs,ncol = lnthd)

  if (MC3){
    big_demographics = matrix(unlist(lapply(1:markets, function(i)
      lapply(1:dim_T, function(j) rep(1,dim_N))),use.names = F),ncol=1)
    rho = rhos
    DtaList = lapply(1:nchain, function(mc_cubic)   list(llPr0 = llPr0, choice0 = choice0,
                                                           coeff_tier = coeff_tier,
                                                           coeff_randomBeta = coeff_randomBeta,
                                                           beta0 = beta0,
                                                           coeff_fixedBeta = coeff_fixedBeta,
                                                           Sigma_J0 = Sigma_J0,
                                                           epsilon_J0 = epsilon_J0, rho = rho,
                                                           alpha_j0 = alpha_j0,
                                                           coeff_randomBeta_mu = coeff_randomBeta_mu,
                                                           bigD0 = bigD0))

    mixlogit_MC3 = function(dtaList, temperature, Extemperature){

      # beta0 is a nxk matrix. k is # of attributes in X.
      #  coeff_randomBeta is a n x m matrix. m is # of random coefficents.
      #  coeff_randomBeta ~ N(coeff_randomBeta_mu, bigD0).
      #  coeff_fixedBeta is a 1x(k-m) matrix for fixed coefficients
      #   that multiplied with Xs.
      #  coeff_randomBeta_mu
      rho = dtaList$rho
      accrate = rep(0,length(rho))
      # Draw mean and var. of random coefficeints.
 if (randomBeta){
        # coeff_randomBeta_mu = MultiProdBLP::myGibbsMu.draw(bigD = dtaList$bigD0,
        #         do.call(rbind,lapply(1:markets, function(i)
        #         do.call(rbind,dtaList$coeff_randomBeta[[i]]))))
        # # Xtheta = lapply(1:markets, function(k)
        # #   lapply(1:dim_T , function(t)  rep.row(coeff_randomBeta_mu,dim_N)))
        # #Demean.
        # temp_error = lapply(1:markets, function(k) lapply(1:dim_T, function(t)
        #   dtaList$coeff_randomBeta[[k]][[t]] - rep.row(coeff_randomBeta_mu,dim_N)))
        # #Residual in long form.
        # errors = do.call(rbind,lapply(1:markets, function(i)
        #   do.call(rbind,temp_error[[i]])))
        #
        # bigD0 = MultiProdBLP::myGibbsD.draw(c(rep(0,nparamMu)),errors)
        #
       beta_i =do.call(rbind, lapply(1:markets, function(i)
         do.call(rbind, lapply(1:dim_T, function(t)
           dtaList$coeff_randomBeta[[i]][[t]]))))

        multireg=rmultireg(beta_i,big_demographics,Bbar,A,nu,V)

        coeff_randomBeta_mu = (multireg$B)
        bigD0 =multireg$Sigma
        #if (showMsg == TRUE) print(sub.tier)

        #Mean parameters.
        # Xtheta = lapply(1:markets, function(k)
        #   lapply(1:dim_T , function(t) demographics[[k]][[t]] %*%theta_mu0))
        #
        #print(theta_mu0)


 } else{
   coeff_randomBeta_mu = dtaList$coeff_randomBeta_mu
   bigD0 =dtaList$bigD0
      }


      #Draw random coefficients.
      if (runParallel){
        theta.draw = parLapply(cl, 1:markets, function(m)
          lapply(1:dim_T, function(t)
                drawBeta(coeff_theta0 = dtaList$coeff_randomBeta[[m]][[t]] ,
                         choice = dtaList$choice0[[m]][[t]] , Ly.b0 = dtaList$llPr0[[m]][[t]],
                         Xi0 = dtaList$alpha_j0[[m]][[t]] , temperature = temperature,
                         rho =  dtaList$rho[6],largeX = largeX, largeZ = largeZ,
                         dim_T = Ts, menu0 = menus[[m]][[t]] ,
                         mu =  matrix(coeff_randomBeta_mu, nrow = 1), fixedBeta = dtaList$coeff_fixedBeta,
                         bigD = bigD0,
                         attributes.X = attributes.X[[m]][[t]] ,
                         case = case, Adaptive = Adaptive, runs = l)))
          } else{
            theta.draw = lapply(1:markets, function(m)
              lapply(1:dim_T, function(t)
                drawBeta(coeff_theta0 = dtaList$coeff_randomBeta[[m]][[t]] ,
                         choice = dtaList$choice0[[m]][[t]] , Ly.b0 = dtaList$llPr0[[m]][[t]],
                         Xi0 = dtaList$alpha_j0[[m]][[t]] , temperature = temperature,
                         rho =  dtaList$rho[6],largeX = largeX, largeZ = largeZ,
                         dim_T = Ts, menu0 = menus[[m]][[t]] ,
                         mu =  matrix(coeff_randomBeta_mu, nrow = 1), fixedBeta = dtaList$coeff_fixedBeta,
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
      accrate[6] =  mean(unlist(acc.rate2, use.names = F))
       # acc.rate2 = mean(unlist(acc.rate2, use.names = F))
      #
      # if (acc.rate2>=optimalJump[10]){
      #   rho[6] = rho[6]*1.1
      # } else rho[6] = rho[6]/1.1



      if (drawE){
        sub.Xi = lapply(1:markets, function(k)
          lapply(1:dim_T, function(h)
            drawEpsilons3(beta0 = beta0[[k]][[h]] , temperature = temperature,
                          choice = dtaList$choice0[[k]][[h]], alpha0 = dtaList$alpha_j0[[k]][[h]],
                          Xi0 = dtaList$epsilon_J0[[k]][[h]],runs = l,largeX = largeX,
                          Sigma_J0 = dtaList$Sigma_J0 , Adaptive = F, Ly.b0 = llPr0[[k]][[h]],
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
        Xi = lapply(1:markets, function(k)
          lapply(1:dim_T, function(i)
            (sub.Xi[[k]][[i]]$epsilon_J0)[2:dim_product[[k]][[i]]]))
        # accrate[2] = accrates[l,2] = mean(unlist(
        #   lapply(1:markets, function(k)  lapply(1:dim_T, function(h)
        #     sub.Xi[[k]][[h]]$acc.rate)), use.names = F))
        accrate[2] =  mean(unlist(
          lapply(1:markets, function(k)  lapply(1:dim_T, function(h)
            sub.Xi[[k]][[h]]$acc.rate)), use.names = F))

        alpha_j0 = lapply(1:markets, function(k)
          lapply(1:dim_T, function(i)
            sub.Xi[[k]][[i]]$alpha0))
        # if (accrates[l,2]>=optimalJump[10]){
        #   rho[2] = rho[2]*1.1
        # } else rho[2] = rho[2]/1.1
        #
        Sigma_J0 =  MultiProdBLP::myGibbsD.draw(0,matrix(unlist(Xi, use.names = F),ncol=1))
        #      Sigma_J0 =  MultiProdBLP::myGibbsD.draw(0,matrix(unlist(epsilon_J0),ncol=1))
        #print(Sigma_J0[1,1])
        # #cat("(acc6,acc2) = ",acc.rate2 ,accrates[l,2],"\n")
        #
        # #print(acc.rate2)
      } else{
        Sigma_J0 = dtaList$Sigma_J0
        alpha_j0 = dtaList$alpha_j0
        epsilon_J0 = dtaList$epsilon_J0
        Xi = lapply(1:markets, function(k)
          lapply(1:dim_T, function(i) epsilon_J0[2:dim_product[[k]][[i]]]))
      }
      # if (updateLL) llPr0 = lapply(1:markets, function(k)
      #   lapply(1:dim_T, function(i)
      #     calMNL(a = matrix(alpha_j0[[k]][[i]],nrow=1),
      #            m = menus[[k]][[i]], largeX = largeX,
      #            b = beta0[[k]][[i]], case = case,
      #            ch = choice0[[k]][[i]],
      #            X = attributes.X[[k]][[i]])))
      if (optionB==0)  . = drawFEBeta(fixedBeta = dtaList$coeff_fixedBeta, randomBeta = coeff_randomBeta, dim_T = Ts,
                                      temperature = temperature,
                                      choice = dtaList$choice0, alpha0 = alpha_j0,
                                      runs = l,
                                      Adaptive = Adaptive,
                                      rho = rho[1],  menu0 = menus,
                                      largeX = largeX, largeZ = largeZ,
                                      attributes.X = attributes.X,
                                      case = case)
      else . = drawFEBeta3(fixedBeta = dtaList$coeff_fixedBeta,
                           randomBeta = coeff_randomBeta,
                           dim_T = Ts, temperature = temperature,
                           choice = dtaList$choice0, alpha0 = alpha_j0,
                           runs = l, scale = optimalScale,
                           Adaptive = Adaptive, Ly.b0 = llPr0,
                           rho = rho[1],  menu0 = menus,
                           largeX = largeX, largeZ = largeZ,
                           attributes.X = attributes.X,
                           case = case)
      coeff_fixedBeta  =  .$bigBeta0
      #print(coeff_fixedBeta)
      beta0 = .$coeff_theta0
      #print(.$acc.rate)
      accrate[1]=  .$acc.rate
      #accrates[l,1] = .$acc.rate
      # if (accrates[l,1] >= optimalJump[6]){
      #   rho[1] = rho[1]*1.1
      # } else rho[1] = rho[1]/1.1
      # #Updated theta0 = (alpha_ijt+e_jt, beta_it)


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
        coeff_FE = drawFEAlpha(beta0 = beta0 , temperature = temperature,
                               choice = dtaList$choice0, alpha0 = alpha_j0,
                               Xi0 = dtaList$coeff_tier,runs = l, dummyVar = menus_FE,
                               Sigma_J0 = matrix(1) ,Adaptive = FALSE,
                               rho = rho[3],  menu0 = menus,largeX = largeX,
                               attributes.X = attributes.X,
                               case = case)
        alpha_j0  =  coeff_FE$alpha0
        coeff_tier  = coeff_FE$Xi0
        accrate[3] = coeff_FE$acc.rate
      #   if (coeff_FE$acc.rate != 0){
      #     rho[3] = rho[3]*1.1
      #   } else rho[3] = rho[3]/1.1
      # }
      } else coeff_tier =  dtaList$coeff_tier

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
          swapChoices(beta0 = beta0[[m]][[t]] , largeX= largeX, temperature = temperature,
                      c0 = dtaList$choice0[[m]][[t]] ,epsilon_J =  alpha_j0[[m]][[t]] ,
                      menus0 = menus[[m]][[t]] ,
                      attributes.X = attributes.X[[m]][[t]] ,
                      case = case)))
        else{
          if (runParallel){
            . = parLapply(cl, 1:markets, function(m)  lapply(1:dim_T, function(t)
              swapChoices(beta0 = beta0[[m]][[t]] , largeX= largeX, temperature = temperature,
                          c0 = dtaList$choice0[[m]][[t]] ,epsilon_J =  alpha_j0[[m]][[t]] ,
                          menus0 = menus[[m]][[t]] , updateLL = T,
                          attributes.X = attributes.X[[m]][[t]] ,
                          case = case)))
          } else{
            . = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
              swapChoices(beta0 = beta0[[m]][[t]] , largeX= largeX, temperature = temperature,
                          c0 = dtaList$choice0[[m]][[t]] ,epsilon_J =  alpha_j0[[m]][[t]] ,
                          menus0 = menus[[m]][[t]] , updateLL = T,
                          attributes.X = attributes.X[[m]][[t]] ,
                          case = case)))
          }

          choice0 = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
            .[[m]][[t]]$c0))
          llPr0 = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
            .[[m]][[t]]$ll))
        }
      } else{
        choice0 = dtaList$choice0
        llPr0 = lapply(1:markets, function(m)
          lapply(1:dim_T, function(t)
            calMNL(b = beta0[[m]][[t]] ,
                   ch = choice0[[m]][[t]],
                   a = alpha_j0[[m]][[t]],
                   m = menus[[m]][[t]], largeX = largeX,
                   X = attributes.X[[m]][[t]],
                   case = case)))
      }
        tmp.rho = accrate>=optimalAccrate
        rho = rho*tmp.rho*1.1 + rho*(!tmp.rho)/1.1

        if (l>=startMC3){
          if (drawE){
          . = dnorm(unlist(Xi,use.names = F),mean=0, sd= sqrt(Sigma_J0[1,1]), log = T)
          #dXi1 = temperature*sum(.)
          #dXi2 = Extemperature*sum(.)
          # Prior of sigma_Xi is IG(location = 1 + 3, scale = 1)
          dXi = sum(.) + + bayesm::lndIChisq(4, 1, matrix(Sigma_J0[1,1]))
          } else dXi = 0
          if (fxeffect){
              dFE = sum(dnorm(coeff_tier,mean=0, sd= sqrt(100), log = T))
          } else dFE = 0
          # . = sum(unlist(lapply(1:markets, function(k)
          #   lapply(1:dim_T, function(i) dmvnorm(x = beta0[[k]][[i]], mean = theta_mu0, sigma = bigD0, log = T)))))
          dbeta = sum(unlist(lapply(1:markets, function(k)
            lapply(1:dim_T, function(i) dmvnrm(x = coeff_randomBeta[[k]][[i]],
            mean = coeff_randomBeta_mu, sigma = bigD0, log = T))),use.names = F ))


          #dbeta1 = .*temperature
          #dbeta2 = .*Extemperature

          dfixedbeta = sum(dnorm(x = coeff_fixedBeta, mean = 0, sd = sqrt(100), log = T))

          #dfixedbeta1 = .*temperature
          #dfixedbeta2 = .*Extemperature


          Likelihood_MNL = sum(unlist(llPr0, use.names = F))
          #LLikelihood_MNL1 = temperature*.
          #LLikelihood_MNL2 = Extemperature*.
            # lapply(1:markets, function(k)
            # lapply(1:dim_T, function(i)
            #   Extemperature*choice.prob(a = matrix(alpha_j0[[k]][[i]],nrow=1),
            #                             m = menus[[k]][[i]],
            #                             b = beta0[[k]][[i]], ch = tmp.choice0[[k]][[i]],
            #                             X = attributes.X[[k]][[i]])))

          #Full posterior log-ll raised to the power of temperature.
          # Need to add priors... d(sigma1), d(mu) and d(bigD0).

          ##Evaluating densities on priors. Call
          # drawInvWishartD for BigD and sigmaJ
          # drawmvtnorm for mu.

          priorMu = dmvnorm(x = coeff_randomBeta_mu, mean = betabar,sigma = bigD0*solA,log = T)
          priorD  = bayesm::lndIWishart(nu=nu, V=V, IW = bigD0)
          ####Need to add densities of priors here. ###########
          . = (Likelihood_MNL + dXi + dbeta + dFE + priorMu + priorD)
          LL1 = temperature*.
          LL2 = Extemperature*.
         # Dtalist = list(beta0 = beta0, theta_mu0 = theta_mu0, bigD0 = bigD0,
         #                LL = c(LL1,LL2),epsilon_J0 =epsilon_J0,Sigma_J0=Sigma_J0)
          list(llPr0 = llPr0, choice0 = choice0,
               coeff_tier = coeff_tier,
               coeff_randomBeta = coeff_randomBeta,
               beta0 = beta0,  LL = c(LL1,LL2),
               coeff_fixedBeta = coeff_fixedBeta,
               Sigma_J0 = Sigma_J0,
               epsilon_J0 = epsilon_J0,
               alpha_j0 = alpha_j0, rho = rho,
               coeff_randomBeta_mu = coeff_randomBeta_mu,
               bigD0 = bigD0)
          }
        else{
        #  Dtalist = list(beta0 = beta0, theta_mu0 = theta_mu0, bigD0 = bigD0,
        #                epsilon_J0 =epsilon_J0,Sigma_J0=Sigma_J0)
          list(llPr0 = llPr0, choice0 = choice0,
               coeff_tier = coeff_tier,
               coeff_randomBeta = coeff_randomBeta,
               beta0 = beta0,
               coeff_fixedBeta = coeff_fixedBeta,
               Sigma_J0 = Sigma_J0,
               epsilon_J0 = epsilon_J0,  LL = c(0,0),
               alpha_j0 = alpha_j0, rho = rho,
               coeff_randomBeta_mu = coeff_randomBeta_mu,
               bigD0 = bigD0)
        }
        # list(llPr0 = llPr0, choice0 = choice0,
        #      coeff_tier = coeff_tier,
        #      coeff_randomBeta = coeff_randomBeta,
        #      beta0 = beta0,
        #      coeff_fixedBeta = coeff_fixedBeta,
        #      Sigma_J0 = Sigma_J0,
        #      epsilon_J0 = epsilon_J0,
        #      alpha_j0 = alpha_j0, rho = rho,
        #      coeff_randomBeta_mu = coeff_randomBeta_mu,
        #      bigD0 = bigD0)
    }
  }
  if (is.null(temperatures)) temperature = 1 - c(0,sapply(1:(nchain-1), function(abcd) 1e-7*10^abcd))
  else temperature = temperatures
  Extemperature = sample(temperature)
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
  #cl <- makeCluster(nchain)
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
  # clusterEvalQ(cl, c("optimalAccrate","optimalRho", "optimalJump",
  #                     "runs", "largeX", "largeZ",
  #                     "markets", "Ts", "menus" ,
  #                     "coeff_fixedBeta", "Adaptive","attributes.X",
  #                     "case"),  env  = environment())
  clusterEvalQ(cl, {
    library(MultiProdBLP)
    library(MASS)
    #library(CppCodes)
	}
               )
  clusterExport(cl, c("optimalAccrate","optimalRho", "optimalJump",
                      "runs", "largeX", "largeZ", "optionB","optimalScale",
                      "markets", "dim_T","Ts", "menus" , "temperature", "Extemperature",
                      "dim_product", "Adaptive","attributes.X",
                      "case"), envir  = environment())
  clusterSetRNGStream(cl = cl, iseed = 2017)
 }


 # debug(mixlogit_MC3)
  while (l<=runs){


# beta0 is a nxk matrix. k is # of attributes in X.
#  coeff_randomBeta is a n x m matrix. m is # of random coefficents.
#  coeff_randomBeta ~ N(coeff_randomBeta_mu, bigD0).
#  coeff_fixedBeta is a 1x(k-m) matrix for fixed coefficients
#   that multiplied with Xs.
#  coeff_randomBeta_mu
if (!MC3){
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
    # if (runParallel == FALSE){
    #   theta.draw = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
    #     drawBeta(coeff_theta0 = coeff_randomBeta[[m]][[t]] ,
    #              choice = choice0[[m]][[t]] , Ly.b0 = llPr0[[m]][[t]],
    #              Xi0 = alpha_j0[[m]][[t]] ,
    #              rho =  rho[6],  fixedBeta = coeff_fixedBeta,
    #              dim_T = Ts, menu0 = menus[[m]][[t]] ,
    #              mu = matrix(coeff_randomBeta_mu, nrow = 1), largeZ = largeZ,
    #              bigD = bigD0, largeX = largeX,
    #              attributes.X = attributes.X[[m]][[t]] ,
    #              case = case, Adaptive = Adaptive, runs = l)))
    # } else{
  if (runParallel){
    theta.draw = parLapply(cl, 1:markets, function(m)
      lapply(1:dim_T, function(t)
        MultiProdBLP::drawBeta(coeff_theta0 = coeff_randomBeta[[m]][[t]] ,
                               choice = choice0[[m]][[t]] , Ly.b0 = llPr0[[m]][[t]],
                               Xi0 = alpha_j0[[m]][[t]] , temperature = 1,
                               rho =  rho[6],largeX = largeX, largeZ = largeZ,
                               dim_T = Ts, menu0 = menus[[m]][[t]] ,
                               mu =  matrix(coeff_randomBeta_mu, nrow = 1), fixedBeta = coeff_fixedBeta,
                               bigD = bigD0,
                               attributes.X = attributes.X[[m]][[t]] ,
                               case = case, Adaptive = Adaptive, runs = l)))
} else{
      theta.draw = lapply(1:markets, function(m)
        lapply(1:dim_T, function(t)
          MultiProdBLP::drawBeta(coeff_theta0 = coeff_randomBeta[[m]][[t]] ,
                            choice = choice0[[m]][[t]] , Ly.b0 = llPr0[[m]][[t]],
                            Xi0 = alpha_j0[[m]][[t]] , temperature = 1,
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

    if (is.na(acc.rate2)){
      print(acc.rate2)
      cat("\n", c(coeff_randomBeta_mu, coeff_fixedBeta,  bigD0[lower.tri(bigD0,diag=TRUE)], Sigma_J0[1,1]),
          " acc_MC3 = ", 0, "MC3rate = ", 0,"\n")
      acc.rate2 = .243
    }
    else{
      if (acc.rate2>=optimalJump[10]){
        rho[6] = rho[6]*1.1
      } else rho[6] = rho[6]/1.1
}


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
    else . = drawFEBeta3(fixedBeta = coeff_fixedBeta, randomBeta = coeff_randomBeta, dim_T = Ts,
                         temperature = 1,
                         choice = choice0, alpha0 = alpha_j0,
                         runs = l, scale = optimalScale,
                         Adaptive = Adaptive, Ly.b0 = llPr0,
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
        if (runParallel){
          . = parLapply(cl, 1:markets, function(m)  lapply(1:dim_T, function(t)
            swapChoices(beta0 = beta0[[m]][[t]] , largeX= largeX, temperature = 1,
                        c0 = choice0[[m]][[t]] ,epsilon_J =  alpha_j0[[m]][[t]] ,
                        menus0 = menus[[m]][[t]] , updateLL = T,
                        attributes.X = attributes.X[[m]][[t]] ,
                        case = case)))

        } else{
          . = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
            swapChoices(beta0 = beta0[[m]][[t]] , largeX= largeX, temperature = 1,
                        c0 = choice0[[m]][[t]] ,epsilon_J =  alpha_j0[[m]][[t]] ,
                        menus0 = menus[[m]][[t]] , updateLL = T,
                        attributes.X = attributes.X[[m]][[t]] ,
                        case = case)))

        }
        choice0 = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
          .[[m]][[t]]$c0))
        llPr0 = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
          .[[m]][[t]]$ll))
      }

      #If no chices are updated, then calculat llPr0 for future use.

      llPr0 = lapply(1:markets, function(m)
        lapply(1:dim_T, function(t)
          calMNL(b = beta0[[m]][[t]] ,
                      ch = choice0[[m]][[t]],
                      a = alpha_j0[[m]][[t]],
                      m = menus[[m]][[t]], largeX = largeX,
                      X = attributes.X[[m]][[t]],
                      case = case)))
    }
      #print(coeff_FE$acc.rate)
      #if (accrates[l,3]>=optimalJump[2]){
} else{

 # while(sum(temperature==Extemperature)!=0){
 #   Extemperature = sample(abcd)
 #    }
#  temperature = rep(1, nchain)
  #heat = 1
  #cold = 1 - 1e-9
  if (runParallel) DtaList = parLapply(cl, 1:nchain, function(mcmc)
    mixlogit_MC3(dtaList = DtaList[[mcmc]], Extemperature = Extemperature[mcmc],
                 temperature = temperature[mcmc]))
  else DtaList = lapply(1:nchain, function(mcmc)
    mixlogit_MC3(dtaList = DtaList[[mcmc]], Extemperature = Extemperature[mcmc],
                 temperature = temperature[mcmc]))
 if (l==startMC3){
   cat("Start to run MC3... \n")

 }
 if (l>=startMC3 & rbinom(1,1,MC3rate) == 1){
  swap_chain = sample(1:nchain, size = 2, replace = FALSE)
  chain_a = swap_chain[1]
  chain_b = swap_chain[2]
  mc3_num = (DtaList[[chain_a]]$LL[1]*temperature[chain_b]/temperature[chain_a] +
             DtaList[[chain_b]]$LL[1]*temperature[chain_a]/temperature[chain_b])
  mc3_dem =  DtaList[[chain_a]]$LL[1]+DtaList[[chain_b]]$LL[1]
 # if (temperature[1] == 1){
 #   mc3_num = DtaList[[1]]$LL[2]*DtaList[[2]]$LL[1]
 #   mc3_dem = DtaList[[1]]$LL[1]*DtaList[[2]]$LL[2]
 # } else{
 #   mc3_dem = DtaList[[1]]$LL[2]*DtaList[[2]]$LL[1]
 #   mc3_num = DtaList[[1]]$LL[1]*DtaList[[2]]$LL[2]
 #
 # }

 ratio = mc3_num - mc3_dem
 total_MC3 = total_MC3 + 1
 #cat("ratio", ratio, "\n")
 if (log(runif(1))<=ratio){
   # debug(RunMC3)
   #print(c("Swapping heats", l ," ", ratio))
   #print(c("Swapping heats", l ," ", ratio))
   #The original paper says you can just
   # pass the heated value,
   # rather than passing the whole draws...
    . =  temperature #back up.
   # # Swap.
    # Extemperature =  temperature # Swap.
    # temperature = .
   temperature[chain_a] = .[chain_b]
   temperature[chain_b] = .[chain_a]
   cnt_MC3 = cnt_MC3 + 1
   acc_mc3 = acc_mc3 + 1
   if (cnt_MC3<10) cat(".")
   else{
     cnt_MC3 = 0

     cat("x")
   }
   #cat("cold =", cold, "heat=", heat , "\n")
   #bak = mcmc_run[x]
   #mcmc_run[x] = heat_y
   #heat_y = bak
    }
 }
 ColdList = DtaList[[which(temperature==1)]]
}


#          print(Sigma_J0)
    if (doLL == TRUE){
      ll =sum(unlist(llPr0, use.names = F))
    } else ll = 0
    #print(ll[[1]][[1]])

    # if (print.var == TRUE & l>runs/100*99) print(var(tmp_coeff))
    #
    # if (showRuns == TRUE & l>runs/100*99){
    #   print(c("theta_mu",theta_mu0-mu_theta))
    #   print(c("bigD"))
    #   print(bigD0-bigD)
    #   print("Sigma_J")
    #   print(var(as.numeric(do.call(rbind,tmp_coeff))))
    #
    #   print("epsilon_J0")
    #   print(colSums(do.call(rbind, epsilon_J0)-do.call(rbind, epsilon_J)))
    # }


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
    if (MC3){
      coeff_randomBeta_mu = ColdList$coeff_randomBeta_mu
      coeff_fixedBeta  = ColdList$coeff_fixedBeta
      bigD0  = ColdList$bigD0
      coeff_tier = ColdList$coeff_tier
      Sigma_J0 = ColdList$Sigma_J0
    }
    #cat( c(coeff_randomBeta_mu, coeff_fixedBeta,  bigD0[lower.tri(bigD0,diag=TRUE)], Sigma_J0[1,1]), " acc3 = ", 0, "\n")
    if (printBeta==TRUE & l%%500 == 0){
      if (MC3==T & l>startMC3 ){
        accpt_mc3 =  acc_mc3/total_MC3
        if (MC3rate*accpt_mc3>=.243) MC3rate = MC3rate/1.1
        else{
          MC3rate = MC3rate*1.1
          if (MC3rate>=1) MC3rate = 1 - 1e-8
        }
      }
      else accpt_mc3 = 0
      cat("\n", c(coeff_randomBeta_mu, coeff_fixedBeta,  bigD0[lower.tri(bigD0,diag=TRUE)], Sigma_J0[1,1]),
          " acc_MC3 = ", accpt_mc3, "MC3rate = ", MC3rate,"\n")
    }
    if (l==tmp[ix]){
        if (randomBeta == FALSE) out.matrix.para[ix,]  = c(coeff_fixedBeta,  Sigma_J0[1,1])
        else out.matrix.para[ix,]  = c(coeff_randomBeta_mu, coeff_fixedBeta,  bigD0[lower.tri(bigD0,diag=TRUE)], Sigma_J0[1,1])
        if (fxeffect == TRUE) out.matrix.para.FE[ix,]  = c(coeff_tier)
        out.matrix.ll[ix,]  = 0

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
  if(runParallel) stopCluster(cl)
  #return(slicing(output))
  return(list(param = out.matrix.para, param_FE = out.matrix.para.FE,
              ll = out.matrix.ll))
}

