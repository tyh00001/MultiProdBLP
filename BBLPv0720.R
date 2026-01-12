

#Model optimized using Cpp.
# Add temperature for MCMCMC.
# Allow beta_i = deltaZ + v_i.
# Remove arg share and draws from the global environment.
# Generalize for parallel computation & lots of fixed effects...
# 03/20/20: Add updated for instruments and predicted residuals.
# 02/08/20: Update and allow for saving files for draws
#            if computation time is too long.
# Add restartList & check point.
BBLP_MC3i =function(runs = 10000 , repamSig=TRUE, Adaptive = TRUE, N = 50, DrawlnN = FALSE,
                   menus_FE =menus_FE  ,attributes.X = attributes.X, updateLL = F, MC3rate = .243,
                   oldX, newDraw =FALSE, drawE = TRUE, randomBeta = FALSE, usePanelBeta = FALSE,
                   theta_mu , bigD , tryNew = FALSE, fxeffect = FALSE, Ada2 = NULL,
                   Sigma_J, case = 1, doLL = FALSE, thinning = 100, sequentialUpdate = F,
                   burnin = 0, menus = menus, MC3 = T, nchain = 2, temperatures = NULL,
                   largeX = FALSE, largeZ = TRUE, M = 5000, startMC3 = NULL, returnBeta = F,
                   runParallel = FALSE, updateC = FALSE, updateZ = FALSE,
                   printBeta = FALSE, printMHrate = F, AdjMH = 500,
                   matrixZ, updateIV = T, drawMHD = F,
                   demographics = Z, tmp.c= NULL, PriorList = NULL, 
                   restartList = NULL, runCheckPt = list(checkPoint = F, perIter = 1, fname = "s")){
 # require(compiler)
 # if (is.null(startMC3)) startMC3 = runs/2
 # else cat("MC3 starts after ", startMC3, "Runs \n")
  #enableJIT(3)
#  library(compiler)
 # compiler::enableJIT(3)
  print("You are running a version slimmed for speed.")
  cnt_MC3 = 0
  total_MC3 = 0
  acc_mc3 = 0
  Ada3 = F
  if (is.null(Ada2)) Ada2 = FALSE
  ###Suppose we do not need to draw choices...
  #library("dummies")
 # library("MCMCpack")
  library("bayesm")
  library("MultiProdBLP")
#  source('D:/dta/Dropbox/Agg data/models/MultiProdBLP/R/drawBeta.R')
  #source('D:/dta/Dropbox/Agg data/models/MultiProdBLP/R/drawEpsilons3.R')
 # source('D:/dta/Dropbox/Agg data/models/MultiProdBLP/R/drawSeqFEBeta3.R')
  #library("CppCodes")
  library("MASS")
  # if (tryNew == TRUE){
  #   fn.alpha = MHFixAlpha
  #   Sigma_J2 = diag(100,1)
  # } else{
  #   fn.alpha = MHNetDx2
  #   Sigma_J2 = diag(100,1)
  # }

  #######Nitty gritty for checking points.
  # Save the seed
  #oldseed <- .Random.seed
  # Restore the seed
  #.Random.seed <- oldseed
  # oldseed <- NULL
  # if (exists(".Random.seed"))
  #   oldseed <- .Random.seed
  #
  # Do some other stuff with RNG here, such as:
  # runif(30)
  # ...
  #
  # if (!is.null(oldseed))
  #   .Random.seed <- oldseed

  dim_N = N

  Ts = dim_T

  ###Initialize Instruments
  . =  do.call(rbind, lapply(1:markets, function(k)
           do.call(rbind,matrixZ[[k]])))

  colZ = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i) ncol(matrixZ[[k]][[i]])))
  zs =  .[,2:ncol(.)]
  coeff_IV0  = t(solve(t(zs)%*%zs)%*%(t(zs)%*%.[,1]))
  res0 = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i)
      (matrixZ[[k]][[i]][,1] - coeff_IV0%*%t(matrixZ[[k]][[i]][,2:colZ[[k]][[i]]]))))

    attributes.X = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l)
      loopListC(x = matrix(c(0,res0[[j]][[l]]),nrow = 1)
                ,att = attributes.X[[j]][[l]], n = dim_N,
                l = nrow(attributes.X[[1]][[1]][[1]]) )))
  varEta = matrix(var(unlist(res0)))

  ##Initialize other variables.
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
    if (is.null(PriorList)){
      betabar=rep(0,1*m);Bbar=matrix(betabar,ncol=m)
    #A=diag(rep(.01,m))
      A = matrix(0.01)
    #A=diag(rep(100,k))
      solA = as.numeric(solve(A))
      nu=3
      V=nu*diag(m)
    } else{
      betabar=PriorList$betabar;Bbar=matrix(betabar,ncol=m)
      #A=diag(rep(.01,m))
      A = matrix(PriorList$A)
      #A=diag(rep(100,k))
      solA = as.numeric(solve(A))
      nu=PriorList$A
      V=nu*diag(m)
    }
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
      # epsilon_J0 = lapply(1:markets, function(k)
      # lapply(1:Ts, function(i) c(0,rnorm(n = -1 + (dim_product[[k]][[i]]),
      #                                   mean = 0,
      #                                   sd = sqrt(Sigma_J0[1,1])))))
    epsilon_J0 = lapply(1:markets, function(k)
      lapply(1:Ts, function(i) rep(0, dim_product[[k]][[i]])))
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
      if(usePanelBeta){
        #Same coeff. by markets.
        coeff_randomBeta = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
          MASS::mvrnorm(N, mu = rep(0,m), Sigma = bigD0)))
        coeff_randomBeta = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
          coeff_randomBeta[[k]][[1]]))
      } else{
      coeff_randomBeta = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
        MASS::mvrnorm(N, mu = rep(0,m), Sigma = bigD0)))
      }
      coeff_fixedBeta = matrix(rep(0,nparamMu-m), nrow = 1)
      coeff_randomBeta_mu = matrix(rep(0, m), nrow = 1)
      beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
        cbind(coeff_randomBeta[[k]][[i]], MultiProdBLP::rep.row(coeff_fixedBeta,N))))

      # big_demographics =do.call(rbind, lapply(1:markets, function(i)
      #   do.call(rbind, lapply(1:dim_T, function(t)
      #     MultiProdBLP::rep.row(c(1),N)))))
      } else{
        coeff_fixedBeta = matrix(rep(0,nparamMu), nrow = 1)
        coeff_randomBeta = beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
        MASS::mvrnorm(N, mu = rep(0,m), Sigma = bigD0)))
        coeff_randomBeta_mu = matrix(rep(0, m), nrow = 1)
        }


  print(case)
  #if(!is.null(tmp.c) & !updateC){
  if(!is.null(tmp.c)){
    cat("Other cases; initial choices are fixed and supplied.\n")
    choice0 = tmp.c
  } else{
    cat("Draw initial choices.\n")
  if (case == 2){
    choice0 = lapply(1:markets, function(i)
      lapply(1:dim_T, function(j) sample(MultiProdBLP::sampleDist(n = N, group = dim_product[[i]][[j]],
                                                                  prob = share[[i]][[j]]))))
  } else if (case == 3){
    # if (is.null(c)) choice0 = lapply(1:markets, function(i)
    #    lapply(1:dim_T, function(j) sample(MultiProdBLP::sampleDist(n = N, group = dim_firm[[i]][[j]],
    #                                                         prob = share.firm[[i]][[j]]))))
     choice0 = lapply(1:markets, function(i)
      lapply(1:dim_T, function(j) sample(MultiProdBLP::sampleDist(n = N, group = dim_firm[[i]][[j]],
                prob = share.firm[[i]][[j]]))))
    print("Firm-choice model with augmented random individual choices.")
    print(table(choice0[[1]][[1]]))
        # else{
    #   choice0 = c
    #   print("Use default choice sequences.")
    #   }
  }
}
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
  if (is.null(coeff_IV0)) noZ = 1
    else noZ = length(coeff_IV0)
  d = c(k, length(unlist(epsilon_J0, use.names = F)), -1 + length(coeff_tier), 1,noZ,100)
  lnthd = length(d)
  d[d>10] = 10

  # rhos = rep(0,lnthd)
  # accrate = rep(0,lnthd) #Optimal one
  #
  lngCoefBeta = length(coeff_fixedBeta)
  rho = rhos = optimalRho[d]
  optimalAccrate = accrate= optimalJump[d]
  if (lngCoefBeta<10) optimalScale = optimalJump[lngCoefBeta]
  else optimalScale = optimalJump[10]
  # rho = rep(1,lnthd)
  # rho1 = rho[1]
  # rho2 = rho[2]
  # rho3 = rho[3]
  # rho4 = rho[4]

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

  if (!is.null(restartList)){
    cat("A full set of initial value is supplied.  
    So I am going to reset burning  = 1.")
    burnin = 1
    tmp = seq(from =  0, to = runs, by = thinning)[-1]
  }	else tmp = seq(from =  burnin, to = runs, by = thinning)

#Initial values
 # print(c("tmplist",tmp))
  lng_output = length(tmp)
  output = vector("list", lng_output)
  l = 1
  ix = 1

  #print(m + length(coeff_fixedBeta) + nparamD + 1)
  #out.matrix.para  = matrix(0,nrow=runs,ncol = nparamMu + nparamD + total_dumm +  2)
  if (randomBeta) out.matrix.para  = matrix(0,nrow=lng_output,ncol = nparamMu + nparamD + 1)
  else out.matrix.para  = matrix(0,nrow=lng_output,ncol = nparamMu + 1)
  if (updateIV) out.matrix.IV = matrix(0,nrow=lng_output,ncol = 1+length(coeff_IV0))
  else out.matrix.IV = 0
  out.matrix.para.FE  = matrix(0,nrow=lng_output,ncol = length(coeff_tier))
  #  out.matrix.para[l,]  = c(theta_mu0,  bigD0[lower.tri(bigD0,diag=TRUE)],Sigma_J0[1,1])

  out.matrix.ll = matrix(0, nrow = lng_output, ncol = 1) #Ll.
  if (returnBeta) out.beta = vector("list",lng_output)
  accrates = matrix(0,nrow = runs,ncol = lnthd)
  mat.accrate = matrix(0,nrow = AdjMH , ncol = length(rho))

  accrate = rep(0,length(rho))

  if (length(coeff_fixedBeta) == 1) updateVarFEbeta = F
  else updateVarFEbeta = T

  
  
  if (!is.null(restartList)){
    print("Reset initial values from the latest checkpoint.")
    print("Also start from the latest seed.")
    .Random.seed <- restartList$seed
    
    #Update IV & data matrix.
    coeff_IV0 = restartList$coeff_IV0
    res0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i)
        (matrixZ[[k]][[i]][,1] - coeff_IV0%*%t(matrixZ[[k]][[i]][,2:colZ[[k]][[i]]]))))
    
    attributes.X = lapply(1:markets, function(j)
      lapply(1:dim_T, function(l)
        loopListC(x = matrix(c(0,res0[[j]][[l]]),nrow = 1)
                  ,att = attributes.X[[j]][[l]], n = dim_N,
                  l = nrow(attributes.X[[1]][[1]][[1]]) )))
    varEta = matrix(var(unlist(res0)))
    
    #Mean, var-cov, of pref. and unobserved attributes of products.
    coeff_randomBeta_mu = restartList$coeff_randomBeta_mu
    coeff_fixedBeta = restartList$coeff_fixedBeta
    
    if (randomBeta){
      coeff_randomBeta = restartList$coeff_randomBeta
      beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
        cbind(coeff_randomBeta[[k]][[i]], MultiProdBLP::rep.row(coeff_fixedBeta,N))))
    } else{
      beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
        cbind(coeff_randomBeta[[k]][[i]], MultiProdBLP::rep.row(coeff_fixedBeta,N))))
    }
    
    bigD0 = restartList$bigD0
    epsilon_J0 = restartList$epsilon_J0
    Sigma_J0 = restartList$Sigma_J0
    
    coeff_tier = restartList$coeff_tier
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
    choice0 = restartList$choice0
    llPr0 = restartList$llPr0
    rho = restartList$rho
    accrate = restartList$accrate
    mat.accrate =  restartList$mat.accrate
  }
  


 # debug(mixlogit_MC3)
  while (l<=runs){
    modL = l%%AdjMH
    if (modL == 0) modL = AdjMH

# beta0 is a nxk matrix. k is # of attributes in X.
#  coeff_randomBeta is a n x m matrix. m is # of random coefficents.
#  coeff_randomBeta ~ N(coeff_randomBeta_mu, bigD0).
#  coeff_fixedBeta is a 1x(k-m) matrix for fixed coefficients
#   that multiplied with Xs.
#  coeff_randomBeta_mu

# Draw mean and var. of random coefficeints.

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


    
      theta.draw = lapply(1:markets, function(m)
        lapply(1:dim_T, function(t) MultiProdBLP::drawBeta(coeff_theta0 = coeff_randomBeta[[m]][[t]] ,
                            choice = choice0[[m]][[t]] , Ly.b0 = llPr0[[m]][[t]],
                            Xi0 = alpha_j0[[m]][[t]] , temperature = 1,
                            rho =  rho[6],largeX = largeX, largeZ = largeZ,
                            dim_T = t, menu0 = menus[[m]][[t]] ,
                            mu =  matrix(coeff_randomBeta_mu, nrow = 1),
                            fixedBeta = coeff_fixedBeta,
                            bigD = bigD0,  markets = m,
                            attributes.X = attributes.X[[m]][[t]] ,
                            case = case, Adaptive = Adaptive, runs = l)))
      


      beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))
      coeff_randomBeta = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$randomBetas))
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
      # if (acc.rate2>=optimalJump[10]){
      #   rho[6] = rho[6]*1.1
      # } else rho[6] = rho[6]/1.1
      accrate[6] =  acc.rate2

}


	. = drawFEBeta3(fixedBeta = coeff_fixedBeta, randomBeta = coeff_randomBeta, dim_T = Ts,
                         temperature = 1, normPrior = F,
                         updateVar = updateVarFEbeta,
                         choice = choice0, alpha0 = alpha_j0,
                         runs = l, scale = optimalScale,
                         Adaptive = Ada2, Ly.b0 = llPr0,
                         rho = rho[1],  menu0 = menus, tuneAda = 0.01,
                         largeX = largeX, largeZ = largeZ,
                         attributes.X = attributes.X,
                         case = case)
    coeff_fixedBeta  =  .$bigBeta0
    #print(coeff_fixedBeta)
    beta0 = .$coeff_theta0
    llPr0 = .$ll
    accrates[l,1] = .$acc.rate
    # if (accrates[l,1] >= optimalJump[1]){
    #   rho[1] = rho[1]*1.1
    # } else rho[1] = rho[1]/1.1
         #Updated theta0 = (alpha_ijt+e_jt, beta_it)
    accrate[1] =  .$acc.rate

    #if (modL == 0) modL = AdjMH
    if (modL == 1) accrate[1] = .$acc.rate
    else{

       tmprate = mat.accrate[(modL-1),1]
       accrate[1] =  tmprate + (.$acc.rate - tmprate)/modL
     # accrate[1]  = movingAvg(m = mat.accrate[(l-1),1],x = .$acc.rate, n = l)
    }




#debug(drawFEAlpha)
    varFE = matrix(var(as.numeric(coeff_tier)[-1]))
   # print(varFE)
    if (varFE <= 1e-8 | is.null(varFE) | is.na(varFE)) varFE = matrix(1)
    #else varFE = matrix(1)
   # print(varFE)
    if (fxeffect){
      coeff_FE = drawFEAlpha(beta0 = beta0 , temperature = 1,
                       choice = choice0, alpha0 = alpha_j0,
                       Sigma_J0 = varFE, normPrior = F,
                       Xi0 = coeff_tier,runs = l, dummyVar = menus_FE,
                       Adaptive = Ada2,  tuneAda = 0.01, llPr0 = llPr0,
                       rho = rho[3],  menu0 = menus,largeX = largeX,
                       attributes.X = attributes.X,
                       case = case)
      alpha_j0  =  coeff_FE$alpha0
      coeff_tier  = coeff_FE$Xi0
      llPr0 = coeff_FE$ll
    
      if (modL==1) accrate[3] = coeff_FE$acc.rate
      else{
       # accrate[3] = movingAvg(m = mat.accrate[(l-1),3],x = coeff_FE$acc.rate, n = l)
        tmprate = mat.accrate[(modL-1),3]
        accrate[3] = tmprate + (coeff_FE$acc.rate-tmprate)/modL
      }
    
} else accrate[3] = 0
    

      sub.Xi = lapply(1:markets, function(k)
        lapply(1:dim_T, function(h)
          drawEpsilons3(beta0 = beta0[[k]][[h]] , temperature = 1, normPrior = T,
                        choice = choice0[[k]][[h]], alpha0 = alpha_j0[[k]][[h]],
                        Xi0 = epsilon_J0[[k]][[h]],runs = l,largeX = largeX,
                        Sigma_J0 = Sigma_J0 , Adaptive = Ada3, Ly.b0 = llPr0[[k]][[h]],
                        rho = rho[2],  menu0 = menus[[k]][[h]],
                        #dimk1 = length(epsilon_J0[[k]][[h]]),
                        dimk1 = total_prd,
                        attributes.X = attributes.X[[k]][[h]], tuneAda = 0.1,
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
      # if (accrates[l,2]>=optimalJump[10]){
      #   rho[2] = rho[2]*1.1
      # } else rho[2] = rho[2]/1.1
      accrate[2] =  accrates[l,2]
      
      Sigma_J0 =  MultiProdBLP::myGibbsD.draw(0,matrix(unlist(., use.names = F),ncol=1))
      #      Sigma_J0 =  MultiProdBLP::myGibbsD.draw(0,matrix(unlist(epsilon_J0),ncol=1))
      #print(Sigma_J0[1,1])
      # cat("(acc6,acc2) = ",acc.rate2 ,accrates[l,2],"\n")
      #
      # #print(acc.rate2)
    
    ###Update IVs
if (updateIV){
      . = drawFE_IV(beta0 = beta0 , temperature = 1,
                    choice = choice0, alpha0 = alpha_j0,
                    Sigma_J0 = varEta, normPrior = F,
                    Xi0 = coeff_IV0, runs = l, dummyVar = menus_FE,
                    Adaptive = F,  tuneAda = 0.01,
                    matrixZ = matrixZ, colZ = colZ,  res0 = res0,
                    rho = rho[5],  menu0 = menus, largeX = largeX,
                    attributes.X = attributes.X, llPr0 = llPr0,
                    case = case)
      coeff_IV0  =  .$Xi0
      res0 = .$res0
      attributes.X = .$newX
      varEta = .$newEta
      llPr0 = .$ll
      # if (coeff_FE$acc.rate != 0){
      #   rho[3] = rho[3]*1.1
      # } else rho[3] = rho[3]/1.1
      #print(.$acc.rate)
     # modL = l%%AdjMH
      #if (modL == 0) modL = AdjMH
      if (modL==1) accrate[5] = .$acc.rate
      else{
        # accrate[3] = movingAvg(m = mat.accrate[(l-1),3],x = coeff_FE$acc.rate, n = l)
        tmprate = mat.accrate[(modL-1),5]
        #print(c(tmprate,.$acc.rate,modL))
        accrate[5] = tmprate + (.$acc.rate-tmprate)/modL
      }
} else{
  if (l==1) print("First stage is not updated.")
  accrate[5] = 0
  
}       
          if (l == 1) cat("Update choice sequences.\n")
          . = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
            swapChoices(beta0 = beta0[[m]][[t]] , largeX= largeX, temperature = 1,
                        c0 = choice0[[m]][[t]] ,epsilon_J =  alpha_j0[[m]][[t]] ,
                        menus0 = menus[[m]][[t]] , updateLL = T,
                        attributes.X = attributes.X[[m]][[t]] ,
                        case = case)))

        
        choice0 = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
          .[[m]][[t]]$c0))
        if (l == 1) cat("Update LL after choices are drawn.\n")
        llPr0 = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
          .[[m]][[t]]$ll))
      


     if (!Ada2){
     #   if (!Ada2 & l<=burnin){

         tmp.rho = accrate>=optimalAccrate
      rho = rho*tmp.rho*1.1 + rho*(!tmp.rho)/1.1
      mat.accrate[modL,] = accrate
    }
     # print(accrate)
      #if (accrates[l,3]>=optimalJump[2]){
 


#          print(Sigma_J0)
    if (doLL == TRUE){
      ll =sum(unlist(llPr0, use.names = F))
    } else ll = 0
   
 
    if (printMHrate & l%%AdjMH == 0) cat("MH rates at " , AdjMH, "-th run are ", accrate, "\n")

  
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
      cat("\n FEs",c(coeff_tier), "\n")
      if (updateIV) cat("\n IVs",c(coeff_IV0,varEta[1,1]), "\n")

    }
   # print(c(l,ix))
    if (l==tmp[ix]){
        if (randomBeta == FALSE) out.matrix.para[ix,]  = c(coeff_fixedBeta,  Sigma_J0[1,1])
        else out.matrix.para[ix,]  = c(coeff_randomBeta_mu, coeff_fixedBeta,  bigD0[lower.tri(bigD0,diag=TRUE)], Sigma_J0[1,1])
        if (fxeffect == TRUE) out.matrix.para.FE[ix,]  = c(coeff_tier)
        out.matrix.ll[ix,]  = 0
        if (returnBeta) out.beta[[ix]] = coeff_randomBeta
        if (updateIV) out.matrix.IV[ix,] = c(coeff_IV0,varEta[1,1])
        ix = ix + 1
      }
    
    if (runCheckPt$checkPoint & (l%%runCheckPt$perIter == 0)){
      print("Saving current state & draws at pre-specified iteration")
      if (returnBeta){
      saveResult  = list(param = out.matrix.para, param_FE = out.matrix.para.FE,
             ll = out.matrix.ll, betas = out.beta)
      } else  saveResult  = list(param = out.matrix.para, param_FE = out.matrix.para.FE,
                   ll = out.matrix.ll)
      
      savedDta = list(llPr0 = llPr0, choice0 = choice0,
                      coeff_tier = coeff_tier,
                      coeff_randomBeta = coeff_randomBeta,
                      beta0 = beta0,  LL = llPr0,
                      coeff_fixedBeta = coeff_fixedBeta,
                      Sigma_J0 = Sigma_J0, accrate = accrate,
                      epsilon_J0 = epsilon_J0, mat.accrate = mat.accrate,
                      alpha_j0 = alpha_j0, rho = rho,
                      coeff_randomBeta_mu = coeff_randomBeta_mu,
                      bigD0 = bigD0, coeff_IV0 = coeff_IV0, seed = .Random.seed)
      saveFile = paste(getwd(),"/checkPtIter",l,runCheckPt$fname,".Rdata",sep = "")
      print(saveFile)
      save(savedDta,saveResult,file = saveFile)
    }

    if (l%%5000 == 0){
      print(paste0(c("Run ",l)))
       #Ada3 = !Ada3
       #rho[2] = 1
      #print(table(choice0))
    }
   # if (l == 20000){
      #Ada3 = !Ada3
      #rho[2] = optimalRho[10]
    #}
     # output[[l]] = list(beta0 = beta0, epsilon_J0 = epsilon_J0,
    #                    mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    #output[[l]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    #test = accrates[l,]>accrate
    #rho = rho*1.1*test + (1-test)*rho/1.1

    #Reset if the jumping para explodes.
    #if (l >1000 & accrates[l,4]< 0.001) rho[4] = optimalRho[d[4]]

    l = l + 1


  }
 
  if (returnBeta){
    list(param = out.matrix.para, param_FE = out.matrix.para.FE,
         ll = out.matrix.ll, betas = out.beta, param_IV = out.matrix.IV)
  } else  list(param = out.matrix.para, param_FE = out.matrix.para.FE,
              ll = out.matrix.ll, param_IV = out.matrix.IV)
}

