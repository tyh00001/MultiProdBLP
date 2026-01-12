###07092017: Modify mean attributes.

  myGibbsMu.draw =
    function(bigD, y){
      #We know D, have draws of betas and priors.

      #My variance function.

      #library(MCMCpack)

      D = bigD
      #Y is a matrix.
      dx = dim(y)
      K = dx[2]
      N = dx[1]

      ### Prior for mu

      S = diag(10^2,K)
      mu_h = rep(0,K)

#      S_1 = solve(chol2inv(chol(S)) + N*solve(D))

      S_1 = solve(solve(S) + N*solve(D))

      #mu_1 = S_1%*%(chol2inv(chol(S))%*%mu_h + N*solve(D)%*%(colMeans(y)))
      #mu_1 = S_1%*%(chol2inv(chol(S))%*%mu_h + N*solve(D)%*%(colMeans(y)))
      #mu_1 = S_1%*%(solve(S)%*%mu_h + N*solve(D)%*%(colMeans(y)))
      mu_1 = S_1%*%(solve(D)%*%(colSums(y)))

      Mu = mvrnorm(1, mu = mu_1, Sigma = S_1)

      return(Mu)
    }


  myGibbsD.draw =
    function(Mu , y){
      library(bayesm)

#       ssq = demean2(y = y, mu = Mu)
#       ssq = t(ssq)%*%ssq

      #  print(ssq)
      #  print(var(ssq))
      # #print(chol2inv(chol(ssq))-solve(ssq))
    #  library(bayesm)
    #  library(MCMCpack)
      #Y is a matrix.
      dx = dim(y)
      K = dx[2]
      N = dx[1]

      ssq = var(y)*(N-1)
      #BSM p.30...
      #nu = K + 5 #D.f. for inverse Wishart
      nu = K + 3 #D.f. for inverse Wishart

      #ss = 1 #Scale parameter for inverse Wishart
      #ss = diag(1,K)
      ss = diag(1,K)
      # ss[(dim_product+1):dim_parameter, (dim_product+1):dim_parameter] =
      #   diag(1,dim_theta)

      ### Prior for mu
      # print("y")
      # print(y)
      # print("mu")
      # print(Mu)
      #sigma.bar = myVar2(y,Mu) #Known mu and y = betas.
      # print("ssq")
      # print(sigma.bar)

      nu_1 = nu + N #D.f.
      #ss_1 = (nu*ss+N*sigma.bar)/nu_1 #nu*ss = v0 in BSM.
      #ss_1 = (nu*ss+N*sigma.bar)/nu_1
      ss_1 = (nu*ss+ssq)/nu_1
      # print(ss_1)
      # print("sep")
     # ss_1 = solve((ss_1)%*%t(ss_1))
      # print(ss_1)
      #!!!!!Train specifies inverted Gamma as!!!!!!!
      # K * 1/x^{v/2+1} * exp{-v*s/2x}       !!!!!!!
      # The formula in Wiki is               !!!!!!!
      # K * 1/x^{a+1} * exp{-b/x}            !!!!!!!
      # So shape a = v/2 ; scale b = v*s/2   !!!!!!!

      D = myINVWISH(nu_1,ss_1, dimK = K)

      #     D = rwishart(nu_1,(ss_1/nu_1))$W
     # print(ss_1)
     # print(rwishart(nu_1,ss_1))
     #D1 = rwishart(nu_1,solve(ss_1))$IW
      # D1 = rwishart(nu_1,ss_1)$IW

      # D2 = rwish(nu_1, solve(ss_1))
     # D3 = rwish(nu_1, ss_1)
     #  D4 = chol2inv(chol((rWishart(1,nu_1,ss_1)[,,1])))
      # print(D)
     #  print(D2)
     #  print(D4)

      return(D)
    }


  MHXi3.draw = function(
    beta0,  Xi0 , choice = choice,  Sigma_J0, rho,
    attributes.X,
    case = 0){

    accept.rule = runif(n = 1)
    #accept.rule = runif(n = length(beta0))
    #Proposed distribution.
    ##Draw for one period.
    #
    K = length(Xi0)

    # print(var_xi)
    ###Random walk.
    #    library(randtoolbox)
    #    h.draw = halton(n=100, dim = 2,)
    #    Xi1 = qnorm(h.draw)[97:dim(h.draw)[[1]],]

    # tmp.Xi1 = lapply(1:dim_T, function(i)
    #           halton(n=10, dim = 1))
    # Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
    #              + sqrt(Sigma_J0[1,1]*rho)*qnorm(tmp.Xi1[[i]][7:10]))
    #
    Xi1 =
      mvrnorm(1, mu = rep(0,dim_product-1),
              Sigma =(diag(1,K)))

    Xi1 =  Xi0 + sqrt(Sigma_J0[1,1]*rho)*Xi1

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
      #Constant for i over time.
      #beta = (b[[1]])[,(1+dim_product):dim_parameter]
      #n = dim(beta)[1]
      function(j){
        #print(i)
        exp_U = exp(beta%*%attributes.X + alpha)
        Ly.b = exp_U/rowSums(exp_U)



        #print(head(Ly.b))
        if (case == 3){
          #Use aggregated prob.
          Ly.b = agg.share.prob(Ly.b)
        }
        if (case == 4){
          #Use aggregated prob.
          Ly.b = agg.share.prob2(Ly.b)
        }

        Ly.b = Ln.i(Ly.b, choice = choice)
        return(Ly.b)
      }
    }

    choice.prob0 = choice.prob(c(0, Xi0))
    choice.prob1 = choice.prob(c(0, Xi1))

    Ly.b0 = choice.prob0(1)
    Ly.b1 = choice.prob1(1)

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
    dxi =  -.5*((sum(Xi1^2)-sum(Xi0^2)))/Sigma_J0[1,1]

    # print(c(Xi0[[1]],Xi1[[1]]))
    # print(c(dnorm.e1[[1]],dnorm.xi1[[1]]))
    # print(c(dnorm.e0[[1]],dnorm.xi0[[1]]))

    F = sum(log(Ly.b1)) - sum(log(Ly.b0)) + dxi

    #
    # F = lapply(1:dim_T, function(i) (dnorm.b1[[i]])/
    #              (dnorm.b0[[i]]))
    #
    #F[[1]] > accept.rule
    TrueOrFalse = (F > log(accept.rule))
    #print(do.call(sum,TrueOrFalse))
    #print( F)
    #Update beta0 if accept new draws.
    #acc.rate = lapply(1:dim_T, function(i) sum(TrueOrFalse[[i]])/dim_T)
    #print(unlist(acc.rate))
    acc.rate = mean(TrueOrFalse)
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
    return(list(Xi0 = Xi0, acc.rate = acc.rate))
  }

  #8/27/17: The correct iteration requires updating Xi sequencially?
  myMH8Xiind.draw = function(
    beta0,  Xi0 , choice = choice,  Sigma_J0, rho,
    attributes.X,
    case = 0){

    accept.rule = runif(n = 1)
    #accept.rule = runif(n = length(beta0))
    #Proposed distribution.
    ##Draw for one period.
    #
    K = length(Xi0[[1]])

    # print(var_xi)
    ###Random walk.
    #    library(randtoolbox)
    #    h.draw = halton(n=100, dim = 2,)
    #    Xi1 = qnorm(h.draw)[97:dim(h.draw)[[1]],]

    # tmp.Xi1 = lapply(1:dim_T, function(i)
    #           halton(n=10, dim = 1))
    # Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
    #              + sqrt(Sigma_J0[1,1]*rho)*qnorm(tmp.Xi1[[i]][7:10]))
    #
    # Xi1 = lapply(1:dim_T, function(i)
    #   mvrnorm(1, mu = rep(0,dim_product-1),
    #           Sigma =(diag(1,K))))
    #
    # Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
    #              + sqrt(Sigma_J0[1,1]*rho)*Xi1[[i]])
    Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
                 +  mvrnorm(1, mu = rep(0,dim_product-1),
                            Sigma =(diag(Sigma_J0[1,1]*rho,K))))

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
      Ns = dim(beta[[1]])[1]

      #Constant for i over time.
      #beta = (b[[1]])[,(1+dim_product):dim_parameter]
      #n = dim(beta)[1]
      function(j){
        #print(i)
        #        exp_U = exp(beta%*%attributes.X[[j]] + alpha[[j]])
        #        Ly.b = exp_U/rowSums(exp_U)
        #alphaj = t(matrix(rep(alpha[[j]],Ns),dim_product,Ns))
        alphaj = rep.row(alpha[[j]],Ns)
        exp_U = exp(beta[[j]]%*%attributes.X[[j]] + alphaj)
        # Ly.b = exp(log(exp_U) - log(rowSums(exp_U)))
        Ly.b = exp_U/rowSums(exp_U)

        #print(Ly.b)


        #print(head(Ly.b))
        if (case == 3){
          #Use aggregated prob.
          Ly.b = agg.share.prob(Ly.b)
        }
        if (case == 4){
          #Use aggregated prob.
          Ly.b = agg.share.prob2(Ly.b)
        }

        Ly.b = Ln.i(Ly.b, choice = choice[[j]])
        return(log(Ly.b))
      }
    }

    choice.prob0 = choice.prob(lapply(1:dim_T, function(i) c(0, Xi0[[i]])))
    choice.prob1 = choice.prob(lapply(1:dim_T, function(i) c(0, Xi1[[i]])))

    Ly.b0 = lapply(1:dim_T, choice.prob0)
    Ly.b1 = lapply(1:dim_T, choice.prob1)
    #print(Ly.b1)
    # dnorm.xi0 = lapply(1:dim_T, function(i)
    #   (log(dnorm(Xi0[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1])))))
    # dnorm.xi1 =  lapply(1:dim_T, function(i)
    #   (log(dnorm(Xi1[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1])))))
    #
    dnorm.xi0 = lapply(1:dim_T, function(i)
      sum(dnorm(Xi0[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1]), log =TRUE)))
    dnorm.xi1 =  lapply(1:dim_T, function(i)
      sum(dnorm(Xi1[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1]), log =TRUE)))

    ###Use exact formula. Recall xi~N(0,sigma^2).
    ### log(dnorm.xi1/dnorm.xi0) = log exp -1/2 * (sum_xi_1^2 - sum_xi_0^2)/sigma^2.
    dxi =  lapply(1:dim_T, function(i)
      -.5*((sum(Xi1[[i]]^2)-sum(Xi0[[i]]^2)))/Sigma_J0[1,1])

    # print(c(Xi0[[1]],Xi1[[1]]))
    # print(c(dnorm.e1[[1]],dnorm.xi1[[1]]))
    # print(c(dnorm.e0[[1]],dnorm.xi0[[1]]))

    # F = lapply(1:dim_T, function(i) sum(log(Ly.b1[[i]]))
    #            -sum(log(Ly.b0[[i]])) + dxi[[i]])
    #
    # F = lapply(1:dim_T, function(i) sum(log(Ly.b1[[i]]))
    #            -sum(log(Ly.b0[[i]])) + dxi[[i]])

    F = lapply(1:dim_T, function(i) sum((Ly.b1[[i]]))
               -sum((Ly.b0[[i]])) + dxi[[i]])


    #
    # F = lapply(1:dim_T, function(i) (dnorm.b1[[i]])/
    #              (dnorm.b0[[i]]))
    #
    #F[[1]] > accept.rule
    TrueOrFalse = lapply(1:dim_T, function(i) (F[[i]] > log(accept.rule)))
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
    Xi0 = lapply(1:dim_T, function(i)
      swaps(Xi0[[i]],Xi1[[i]],TrueOrFalse[[i]]))
    #   for (i in 1:dim_T){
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

  myMH8Xiind.draw.v2 = function(
    beta0,  Xi0 , choice = choice,  Sigma_J0, rho,
    attributes.X, menu0,
    case = 0){

    accept.rule = lapply(1:dim_T, function(i) runif(n = 1))
    #accept.rule = runif(n = length(beta0))
    #Proposed distribution.
    ##Draw for one period.
    #
  #  K = length(Xi0[[1]])

    # print(var_xi)
    ###Random walk.
    #    library(randtoolbox)
    #    h.draw = halton(n=100, dim = 2,)
    #    Xi1 = qnorm(h.draw)[97:dim(h.draw)[[1]],]

    # tmp.Xi1 = lapply(1:dim_T, function(i)
    #           halton(n=10, dim = 1))
    # Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
    #              + sqrt(Sigma_J0[1,1]*rho)*qnorm(tmp.Xi1[[i]][7:10]))
    #
    # Xi1 = lapply(1:dim_T, function(i)
    #   mvrnorm(1, mu = rep(0,dim_product-1),
    #           Sigma =(diag(1,K))))
    #
    # Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
    #              + sqrt(Sigma_J0[1,1]*rho)*Xi1[[i]])
    Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
                 +  mvrnorm(1, mu = rep(0,length(Xi0[[i]])),
                            Sigma =(diag(Sigma_J0[1,1]*rho,length(Xi0[[i]])))))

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
      Ns = dim(beta[[1]])[1]

      #Constant for i over time.
      #beta = (b[[1]])[,(1+dim_product):dim_parameter]
      #n = dim(beta)[1]
      function(j){
        #print(i)
        #        exp_U = exp(beta%*%attributes.X[[j]] + alpha[[j]])
        #        Ly.b = exp_U/rowSums(exp_U)
        #alphaj = t(matrix(rep(alpha[[j]],Ns),dim_product,Ns))
        alphaj = rep.row(alpha[[j]],Ns)
        exp_U = exp(beta[[j]]%*%attributes.X[[j]] + alphaj)
       # Ly.b = exp(log(exp_U) - log(rowSums(exp_U)))
        Ly.b = exp_U/rowSums(exp_U)

        #print(Ly.b)


        #print(head(Ly.b))
        if (case == 3){
          #Use aggregated prob.
          Ly.b = agg.share.prob.v2(Ly.b,menus = menu0[[j]])
        }
        if (case == 4){
          #Use aggregated prob.
          Ly.b = agg.share.prob2(Ly.b)
        }

        Ly.b = Ln.i(Ly.b, choice = choice[[j]])
        return(log(Ly.b))
      }
    }

    choice.prob0 = choice.prob(lapply(1:dim_T, function(i) c(0, Xi0[[i]])))
    choice.prob1 = choice.prob(lapply(1:dim_T, function(i) c(0, Xi1[[i]])))

    Ly.b0 = lapply(1:dim_T, choice.prob0)
    Ly.b1 = lapply(1:dim_T, choice.prob1)
    #print(Ly.b1)
    # dnorm.xi0 = lapply(1:dim_T, function(i)
    #   (log(dnorm(Xi0[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1])))))
    # dnorm.xi1 =  lapply(1:dim_T, function(i)
    #   (log(dnorm(Xi1[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1])))))
    #
    # dnorm.xi0 = lapply(1:dim_T, function(i)
    #   sum(dnorm(Xi0[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1]), log =TRUE)))
    # dnorm.xi1 =  lapply(1:dim_T, function(i)
    #   sum(dnorm(Xi1[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1]), log =TRUE)))

    ###Use exact formula. Recall xi~N(0,sigma^2).
    ### log(dnorm.xi1/dnorm.xi0) = log exp -1/2 * (sum_xi_1^2 - sum_xi_0^2)/sigma^2.
    dxi =  lapply(1:dim_T, function(i)
      -.5*((sum(Xi1[[i]]^2)-sum(Xi0[[i]]^2)))/Sigma_J0[1,1])

    # print(c(Xi0[[1]],Xi1[[1]]))
    # print(c(dnorm.e1[[1]],dnorm.xi1[[1]]))
    # print(c(dnorm.e0[[1]],dnorm.xi0[[1]]))

    # F = lapply(1:dim_T, function(i) sum(log(Ly.b1[[i]]))
    #            -sum(log(Ly.b0[[i]])) + dxi[[i]])
    #
    # F = lapply(1:dim_T, function(i) sum(log(Ly.b1[[i]]))
    #            -sum(log(Ly.b0[[i]])) + dxi[[i]])

    F = lapply(1:dim_T, function(i) sum((Ly.b1[[i]]))
               -sum((Ly.b0[[i]])) + dxi[[i]])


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
    Xi0 = lapply(1:dim_T, function(i)
      swaps(Xi0[[i]],Xi1[[i]],TrueOrFalse[[i]]))
    #   for (i in 1:dim_T){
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


  myMH8Xi3.draw = function(
    beta0,  Xi0 , choice = choice,  Sigma_J0, rho,
    attributes.X,
    case = 0){

    accept.rule = runif(n = 1)
    #accept.rule = runif(n = length(beta0))
    #Proposed distribution.
    ##Draw for one period.
    #
    K = length(Xi0[[1]])

    # print(var_xi)
    ###Random walk.
#    library(randtoolbox)
#    h.draw = halton(n=100, dim = 2,)
#    Xi1 = qnorm(h.draw)[97:dim(h.draw)[[1]],]

    # tmp.Xi1 = lapply(1:dim_T, function(i)
    #           halton(n=10, dim = 1))
    # Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
    #              + sqrt(Sigma_J0[1,1]*rho)*qnorm(tmp.Xi1[[i]][7:10]))
    #
     # Xi1 = lapply(1:dim_T, function(i)
     #   mvrnorm(1, mu = rep(0,dim_product-1),
     #           Sigma =(diag(1,K))))
     #
     # Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
     #              + sqrt(Sigma_J0[1,1]*rho)*Xi1[[i]])
    Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
                               +  mvrnorm(1, mu = rep(0,dim_product-1),
                                                     Sigma =(diag(Sigma_J0[1,1]*rho,K))))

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
      function(j){
        #print(i)
#        exp_U = exp(beta%*%attributes.X[[j]] + alpha[[j]])
#        Ly.b = exp_U/rowSums(exp_U)
        alphaj = t(matrix(rep(alpha[[j]],Ns),dim_product,Ns))
        exp_U = exp(beta%*%attributes.X[[j]] + alphaj)
        Ly.b = exp(log(exp_U) - log(rowSums(exp_U)))

        #print(Ly.b)


        #print(head(Ly.b))
        if (case == 3){
          #Use aggregated prob.
          Ly.b = agg.share.prob(Ly.b)
        }
        if (case == 4){
          #Use aggregated prob.
          Ly.b = agg.share.prob2(Ly.b)
        }

        Ly.b = Ln.i(Ly.b, choice = choice[[j]])
        return(log(Ly.b))
      }
    }

    choice.prob0 = choice.prob(lapply(1:dim_T, function(i) c(0, Xi0[[i]])))
    choice.prob1 = choice.prob(lapply(1:dim_T, function(i) c(0, Xi1[[i]])))

    Ly.b0 = lapply(1:dim_T, choice.prob0)
    Ly.b1 = lapply(1:dim_T, choice.prob1)
    #print(Ly.b1)
    # dnorm.xi0 = lapply(1:dim_T, function(i)
    #   (log(dnorm(Xi0[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1])))))
    # dnorm.xi1 =  lapply(1:dim_T, function(i)
    #   (log(dnorm(Xi1[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1])))))
    #
    dnorm.xi0 = lapply(1:dim_T, function(i)
      sum(dnorm(Xi0[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1]), log =TRUE)))
    dnorm.xi1 =  lapply(1:dim_T, function(i)
      sum(dnorm(Xi1[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1]), log =TRUE)))

    ###Use exact formula. Recall xi~N(0,sigma^2).
    ### log(dnorm.xi1/dnorm.xi0) = log exp -1/2 * (sum_xi_1^2 - sum_xi_0^2)/sigma^2.
    dxi =  lapply(1:dim_T, function(i)
      -.5*((sum(Xi1[[i]]^2)-sum(Xi0[[i]]^2)))/Sigma_J0[1,1])

    # print(c(Xi0[[1]],Xi1[[1]]))
    # print(c(dnorm.e1[[1]],dnorm.xi1[[1]]))
    # print(c(dnorm.e0[[1]],dnorm.xi0[[1]]))

    # F = lapply(1:dim_T, function(i) sum(log(Ly.b1[[i]]))
    #            -sum(log(Ly.b0[[i]])) + dxi[[i]])
    #
   # F = lapply(1:dim_T, function(i) sum(log(Ly.b1[[i]]))
   #            -sum(log(Ly.b0[[i]])) + dxi[[i]])

    F = lapply(1:dim_T, function(i) sum((Ly.b1[[i]]))
               -sum((Ly.b0[[i]])) + dxi[[i]])


    #
    # F = lapply(1:dim_T, function(i) (dnorm.b1[[i]])/
    #              (dnorm.b0[[i]]))
    #
    #F[[1]] > accept.rule
    TrueOrFalse = lapply(1:dim_T, function(i) (F[[i]] > log(accept.rule)))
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
    Xi0 = lapply(1:dim_T, function(i)
      swaps(Xi0[[i]],Xi1[[i]],TrueOrFalse[[i]]))
    #   for (i in 1:dim_T){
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

  myMH8Xi4.draw = function(
    beta0,  Xi0 , choice = choice,  Sigma_J0, rho,
    attributes.X, switcher,
    case = 0){

    accept.rule = runif(n = 1)
    #accept.rule = runif(n = length(beta0))
    #Proposed distribution.
    ##Draw for one period.
    #
    K = length(Xi0[[1]])

    swaps = function(a,b,Trues){

      Falses = !Trues
      return(a*Falses + b*Trues)
    }

    Xi1 = lapply(1:dim_T, function(i)
      mvrnorm(1, mu = 0,
              Sigma =1))

    Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
                 + sqrt(Sigma_J0[1,1]*rho)*Xi1[[i]])


    Xi1 = lapply(1:dim_T, function(i)
      swaps(Xi0[[i]],Xi1[[i]],switcher[[i]]))

    # print(var_xi)
    ###Random walk.
    #    library(randtoolbox)
    #    h.draw = halton(n=100, dim = 2,)
    #    Xi1 = qnorm(h.draw)[97:dim(h.draw)[[1]],]

    # tmp.Xi1 = lapply(1:dim_T, function(i)
    #           halton(n=10, dim = 1))
    # Xi1 = lapply(1:dim_T, function(i) Xi0[[i]]
    #              + sqrt(Sigma_J0[1,1]*rho)*qnorm(tmp.Xi1[[i]][7:10]))
    #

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
      #Constant for i over time.
      #beta = (b[[1]])[,(1+dim_product):dim_parameter]
      #n = dim(beta)[1]
      function(j){
        #print(i)
        #        exp_U = exp(beta%*%attributes.X[[j]] + alpha[[j]])
        #        Ly.b = exp_U/rowSums(exp_U)

        exp_U = exp(beta%*%attributes.X[[j]] + alpha[[j]])

        Ly.b = exp(log(exp_U) - log(rowSums(exp_U)))

        #print(Ly.b)


        #print(head(Ly.b))
        if (case == 3){
          # log(sum) != sum(log)...
          #Use aggregated prob.
          Ly.b = agg.share.prob(Ly.b)
        }
        if (case == 4){
          #Use aggregated prob.
          Ly.b = agg.share.prob2(Ly.b)
        }

        Ly.b = Ln.i(Ly.b, choice = choice[[j]])
        return(log(Ly.b))
      }
    }

    choice.prob0 = choice.prob(lapply(1:dim_T, function(i) c(0, Xi0[[i]])))
    choice.prob1 = choice.prob(lapply(1:dim_T, function(i) c(0, Xi1[[i]])))

    Ly.b0 = lapply(1:dim_T, choice.prob0)
    Ly.b1 = lapply(1:dim_T, choice.prob1)
    #print(Ly.b1)
    # dnorm.xi0 = lapply(1:dim_T, function(i)
    #   (log(dnorm(Xi0[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1])))))
    # dnorm.xi1 =  lapply(1:dim_T, function(i)
    #   (log(dnorm(Xi1[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1])))))
    #
    dnorm.xi0 = lapply(1:dim_T, function(i)
      sum(dnorm(Xi0[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1]), log =TRUE)))
    dnorm.xi1 =  lapply(1:dim_T, function(i)
      sum(dnorm(Xi1[[i]], mean = 0, sd = sqrt(Sigma_J0[1,1]), log =TRUE)))

    ###Use exact formula. Recall xi~N(0,sigma^2).
    ### log(dnorm.xi1/dnorm.xi0) = log exp -1/2 * (sum_xi_1^2 - sum_xi_0^2)/sigma^2.
    dxi =  lapply(1:dim_T, function(i)
      -.5*((sum(Xi1[[i]]^2)-sum(Xi0[[i]]^2)))/Sigma_J0[1,1])

    # print(c(Xi0[[1]],Xi1[[1]]))
    # print(c(dnorm.e1[[1]],dnorm.xi1[[1]]))
    # print(c(dnorm.e0[[1]],dnorm.xi0[[1]]))

    # F = lapply(1:dim_T, function(i) sum(log(Ly.b1[[i]]))
    #            -sum(log(Ly.b0[[i]])) + dxi[[i]])
    #
    # F = lapply(1:dim_T, function(i) sum(log(Ly.b1[[i]]))
    #            -sum(log(Ly.b0[[i]])) + dxi[[i]])

    F = lapply(1:dim_T, function(i) sum((Ly.b1[[i]]))
               -sum((Ly.b0[[i]])) + dxi[[i]])


    #
    # F = lapply(1:dim_T, function(i) (dnorm.b1[[i]])/
    #              (dnorm.b0[[i]]))
    #
    #F[[1]] > accept.rule
    TrueOrFalse = lapply(1:dim_T, function(i) (F[[i]] > log(accept.rule)))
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
    Xi0 = lapply(1:dim_T, function(i)
      swaps(Xi0[[i]],Xi1[[i]],TrueOrFalse[[i]]))
    #   for (i in 1:dim_T){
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


  myMHPanel3.draw = function(
    coeff_theta0 = theta0, choice = choice, dim_T = Ts, rho = .23,
    bigD = bigD, mu = theta_mu0, Xi0 , attributes.X,
    case = 0){
    # print(var(coeff_theta0))
    accept.rule = runif(n = 1)
    #accept.rule = runif(n = length(beta0))
    #Proposed distribution.
    dm = dim(coeff_theta0)
    dimN = dm[1]
    dimK = dm[2]
    # print("var1")
    # print(var(coeff_theta0[,1])*dimN)
    # print("var2")
    # print(var(coeff_theta0[,2])*dimN)

    #Current value.
    bigBeta0 = coeff_theta0

    #Proposed new draw.

    ###Does it matter to have many draws over time?
    ###Draw for one period.
    # bigBeta1 = mvrnorm(dimN, mu = rep(0,dim_parameter),
    #                   Sigma = diag(c(rep(10^-10000,dim_product),rep(1,dim_theta))))
    #bigBeta1 = mvrnorm(dimN, mu = rep(0,dim_parameter),
    #                   Sigma = diag(c(rep(1,dim_product),rep(1,dim_theta))))

    #bigBeta1 = lapply(1:dim_T, function(i) bigBeta0[[i]] + rho*bigBeta1[[i]]%*%chol(bigD))

    ###Random walk.

    bigBeta1 = mvrnorm(dimN, mu = rep(0,dimK),
                       Sigma = diag(1,dimK))
    # bigBeta1 = matrix(rnorm(dimN*dimK),dimN,dimK)
    #library(randtoolbox)
    # h.draw = halton(100+dimN,dim = dimK,init = FALSE)
    # bigBeta1 =  qnorm(h.draw)[101:(100+dimN),]
    bigBeta1 =  bigBeta0 +  sqrt(rho)*bigBeta1%*%chol(bigD)



    choice.prob = function(b){
      #Input a list.
      # print("b")
      # print(head(b[[1]]))
      #print(head(d))
      # print(head(choice))
      # print(class(choice))
      alpha = Xi0
      beta =  b
      Ns = dim(beta)[1]
      #Constant for i over time.
      #beta = (b[[1]])[,(1+dim_product):dim_parameter]
      #n = dim(beta)[1]
      function(j){
        #print(i)
        alphaj = t(matrix(rep(alpha[[j]],Ns),dim_product,Ns))

        exp_U = exp(beta%*%attributes.X[[j]] + alphaj)
        Ly.b = exp_U/rowSums(exp_U)
        #print(head(Ly.b))
        if (case == 3){
          #Use aggregated prob.

          #debug(agg.share.prob)
          Ly.b = agg.share.prob(Ly.b)
          #print(head(Ly.b))
        }
        if (case == 4){
          #Use aggregated prob.
          Ly.b = agg.share.prob2(Ly.b)
        }

        Ly.b = Ln.i(Ly.b, choice = choice[[j]])
        return(Ly.b)
      }
    }

    choice.prob0 = choice.prob(bigBeta0)
    choice.prob1 = choice.prob(bigBeta1)

    tmp.Ly.b0 = lapply(1:dim_T, choice.prob0)
    tmp.Ly.b1 = lapply(1:dim_T, choice.prob1)

    Ly.b0 = Reduce("*",tmp.Ly.b0)
    Ly.b1 = Reduce("*",tmp.Ly.b1)

    #End of panel data.
    # print(isSymmetric.matrix(bigD))
    # print(bigD)
    # print(mu[[1]])

    # dnorm.b0 =  dmvnorm(x=bigBeta0, mean=mu ,
    #                     sigma = bigD, log = TRUE)
    # dnorm.b1 =  dmvnorm(x=bigBeta1, mean=mu ,
    #                     sigma = bigD, log = TRUE)
    #
    dnorm.b0 = sapply(1:N, function(i) dmvnorm(bigBeta0[i,],
                     mean = mu[i,], sigma = bigD, log = TRUE))
    dnorm.b1 = sapply(1:N, function(i) dmvnorm(bigBeta1[i,],
                     mean = mu[i,], sigma = bigD, log = TRUE))

    F = log(Ly.b1)+dnorm.b1-
      (log(Ly.b0)+dnorm.b0)

    # F = log(Ly.b1)+log(dnorm.b1)-
    #              (log(Ly.b0)+log(dnorm.b0))
    # #print(head(F[[1]]))
    #F[[1]] > accept.rule
    TrueOrFalse = (F > log(accept.rule))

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
    if (sum(is.na.data.frame(bigBeta0)) != 0 |
        sum(is.na.data.frame(bigBeta1) != 0)){
      print("b1")
      print(bigBeta1)
      print("TF")
      print(TrueOrFalse)
      print("Sum")
      print(log(Ly.b1)+log(dnorm.b1))
      print("Ly")
      print(log(Ly.b1))
      print("dn")
      print(log(dnorm.b1))

    }

    #How to rewrite this?
    # for (i in 1:dim_T){
    #   whichTrue = which(TrueOrFalse[[i]])
    #   bigBeta0[[i]][whichTrue,]=
    #     bigBeta1[[i]][whichTrue,]
    # }

    #print(c("acceptance rate: ",sum(TrueOrFalse)/dim_N))
    #print("next i")
    return(list(theta = bigBeta0, acc.rate = acc.rate))
  }


  betaInd.draw = function(
    coeff_theta0 = theta0, choice = choice, dim_T = Ts, rho = .23,
    bigD = bigD, mu = theta_mu0, Xi0 , attributes.X,
    case = 0){
    # print(var(coeff_theta0))
    accept.rule = runif(n = 1)
    #accept.rule = runif(n = length(beta0))
    #Proposed distribution.
    dm = dim(coeff_theta0)
    dimN = dm[1]
    dimK = dm[2]
    # print("var1")
    # print(var(coeff_theta0[,1])*dimN)
    # print("var2")
    # print(var(coeff_theta0[,2])*dimN)

    #Current value.
    bigBeta0 = coeff_theta0

    #Proposed new draw.

    ###Does it matter to have many draws over time?
    ###Draw for one period.
    # bigBeta1 = mvrnorm(dimN, mu = rep(0,dim_parameter),
    #                   Sigma = diag(c(rep(10^-10000,dim_product),rep(1,dim_theta))))
    #bigBeta1 = mvrnorm(dimN, mu = rep(0,dim_parameter),
    #                   Sigma = diag(c(rep(1,dim_product),rep(1,dim_theta))))

    #bigBeta1 = lapply(1:dim_T, function(i) bigBeta0[[i]] + rho*bigBeta1[[i]]%*%chol(bigD))

    ###Random walk.

    bigBeta1 = mvrnorm(dimN, mu = rep(0,dimK),
                       Sigma = diag(1,dimK))
    # bigBeta1 = matrix(rnorm(dimN*dimK),dimN,dimK)
    #library(randtoolbox)
    # h.draw = halton(100+dimN,dim = dimK,init = FALSE)
    # bigBeta1 =  qnorm(h.draw)[101:(100+dimN),]
    bigBeta1 =  bigBeta0 +  sqrt(rho)*bigBeta1%*%chol(bigD)



    choice.prob = function(b){
      #Input a list.
      # print("b")
      # print(head(b[[1]]))
      #print(head(d))
      # print(head(choice))
      # print(class(choice))
      alpha = Xi0
      beta =  b
      Ns = dim(beta)[1]
      #Constant for i over time.
      #beta = (b[[1]])[,(1+dim_product):dim_parameter]
      #n = dim(beta)[1]
      function(j){
        #print(i)
        alphaj = t(matrix(rep(alpha[[j]],Ns),dim_product,Ns))

        exp_U = exp(beta%*%attributes.X[[j]] + alphaj)
        Ly.b = exp_U/rowSums(exp_U)
        #print(head(Ly.b))
        if (case == 3){
          #Use aggregated prob.

          #debug(agg.share.prob)
          Ly.b = agg.share.prob(Ly.b)
          #print(head(Ly.b))
        }
        if (case == 4){
          #Use aggregated prob.
          Ly.b = agg.share.prob2(Ly.b)
        }

        Ly.b = Ln.i(Ly.b, choice = choice[[j]])
        return(Ly.b)
      }
    }

    choice.prob0 = choice.prob(bigBeta0)
    choice.prob1 = choice.prob(bigBeta1)

    tmp.Ly.b0 = lapply(1:1, choice.prob0)
    tmp.Ly.b1 = lapply(1:1, choice.prob1)

    Ly.b0 = Reduce("*",tmp.Ly.b0)
    Ly.b1 = Reduce("*",tmp.Ly.b1)

    #End of panel data.
    # print(isSymmetric.matrix(bigD))
    # print(bigD)
    # print(mu[[1]])

    dnorm.b0 =  dmvnorm(x=bigBeta0, mean=mu ,
                        sigma = bigD, log = TRUE)
    dnorm.b1 =  dmvnorm(x=bigBeta1, mean=mu ,
                        sigma = bigD, log = TRUE)

    F = log(Ly.b1)+dnorm.b1-
      (log(Ly.b0)+dnorm.b0)

    # F = log(Ly.b1)+log(dnorm.b1)-
    #              (log(Ly.b0)+log(dnorm.b0))
    # #print(head(F[[1]]))
    #F[[1]] > accept.rule
    TrueOrFalse = (F > log(accept.rule))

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
    if (sum(is.na.data.frame(bigBeta0)) != 0 |
        sum(is.na.data.frame(bigBeta1) != 0)){
      print("b1")
      print(bigBeta1)
      print("TF")
      print(TrueOrFalse)
      print("Sum")
      print(log(Ly.b1)+log(dnorm.b1))
      print("Ly")
      print(log(Ly.b1))
      print("dn")
      print(log(dnorm.b1))

    }

    #How to rewrite this?
    # for (i in 1:dim_T){
    #   whichTrue = which(TrueOrFalse[[i]])
    #   bigBeta0[[i]][whichTrue,]=
    #     bigBeta1[[i]][whichTrue,]
    # }

    #print(c("acceptance rate: ",sum(TrueOrFalse)/dim_N))
    #print("next i")
    return(list(theta = bigBeta0, acc.rate = acc.rate))
  }

  rep.row<-function(x,n){
    matrix(rep(x,each=n),nrow=n)
  }

  myMHbeta.draw = function(
    coeff_theta0 = theta0, choice = choice, dim_T = Ts, rho = .23,
    bigD = bigD, mu = theta_mu0, Xi0 , attributes.X,
    case = 0, Adaptive = FALSE, runs = 0, mixture = .05){
    # print(var(coeff_theta0))
    accept.rule = runif(n = 1)

    #Proposed distribution.
    dm = dim(coeff_theta0)
    dimN = dm[1]
    dimK = dm[2]

    #Current value.
    bigBeta0 = coeff_theta0

    #Proposed new draw.

    bigBeta1 = mvrnorm(dimN, mu = rep(0,dimK),
                       Sigma = diag(1,dimK))

    ###Random walk.
    ###08202017 Add adaptive MH here. See Roberts and Rosenthal (2008), p.3.
  #  if (Adaptive == TRUE){

      if (runs<= 2*dimK) bigBeta1 =  bigBeta0 +  sqrt(0.1^2/dimK)*bigBeta1
      if (runs> 2*dimK){
        random.mix = runif(1)
        #if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(D)
        if (random.mix>= mixture) bigBeta1 =  bigBeta0 +  sqrt(2.38^2/dimK)*bigBeta1%*%chol(bigD)
        else  bigBeta1 =  bigBeta0 +  sqrt(0.1^2/dimK)*bigBeta1
      }
    #}
    # else{
    #   # bigBeta1 = matrix(rnorm(dimN*dimK),dimN,dimK)
    #   #library(randtoolbox)
    #   # h.draw = halton(100+dimN,dim = dimK,init = FALSE)
    #   # bigBeta1 =  qnorm(h.draw)[101:(100+dimN),]
    #   bigBeta1 =  bigBeta0 +  sqrt(rho)*bigBeta1%*%chol(bigD)
    # }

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
        Ly.b = exp_U/rowSums(exp_U)
        #print(head(Ly.b))
        if (case == 3){
          #Use aggregated prob.

          #debug(agg.share.prob)
          Ly.b = agg.share.prob(Ly.b)
          #print(head(Ly.b))
        }
        if (case == 4){
          #Use aggregated prob.
          Ly.b = agg.share.prob2(Ly.b)
        }

        Ly.b = Ln.i(Ly.b, choice = choice)
        return(log(Ly.b))
      }

    #
    # choice.prob0 = choice.prob(bigBeta0)
    # choice.prob1 = choice.prob(bigBeta1)
    #
    # tmp.Ly.b0 = lapply(1:1, choice.prob0)[[1]]
    # tmp.Ly.b1 = lapply(1:1, choice.prob1)[[1]]
    #
    # Ly.b0 = Reduce("*",tmp.Ly.b0)
    # Ly.b1 = Reduce("*",tmp.Ly.b1)
    Ly.b0 = choice.prob(bigBeta0)
    Ly.b1 = choice.prob(bigBeta1)

    #End of panel data.
    # print(isSymmetric.matrix(bigD))
    # print(bigD)
    # print(mu[[1]])

    dnorm.b0 =  dmvnrm_arma(x = bigBeta0,
                    mean = mu, sigma = bigD, logd=T)
    dnorm.b1 =  dmvnrm_arma(x = bigBeta1,
                    mean = mu, sigma = bigD, logd=T)

    #
    # dnorm.b0 =  dmvnorm(x=bigBeta0, mean=mu ,
    #                     sigma = bigD, log = TRUE)
    # dnorm.b1 =  dmvnorm(x=bigBeta1, mean=mu ,
    #                     sigma = bigD, log = TRUE)

    F = Ly.b1 + dnorm.b1 - (Ly.b0 + dnorm.b0)

    # F = log(Ly.b1)+log(dnorm.b1)-
    #              (log(Ly.b0)+log(dnorm.b0))
    # #print(head(F[[1]]))
    #F[[1]] > accept.rule
    TrueOrFalse = (F > log(accept.rule))

    #Update beta0 if accept new draws.
    # acc.rate = sum(TrueOrFalse)/dim_N
    # acc.rate = mean(do.call(rbind,acc.rate))

    swaps = function(a,b,Trues){
      Falses = !Trues
      return(a*Falses + b*Trues)
    }

    bigBeta0 = swaps(bigBeta0,bigBeta1,as.vector(TrueOrFalse))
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
    #return(list(theta = bigBeta0, acc.rate = acc.rate))
    return(list(theta = bigBeta0))
    }


  myMHbeta.draw.v2 = function(
    coeff_theta0 = theta0, choice = choice, dim_T = Ts, rho = .23,
    bigD = bigD, mu = theta_mu0, Xi0 , attributes.X, menu0,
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

    bigBeta1 = mvrnorm(dimN, mu = rep(0,dimK),
                       Sigma = diag(1,dimK))

    ###Random walk.
    ###08202017 Add adaptive MH here. See Roberts and Rosenthal (2008), p.3.
    #  if (Adaptive == TRUE){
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

      bigBeta1 =  bigBeta0 +  sqrt(rho)*bigBeta1%*%chol(bigD)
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
      return(log(Ly.b))
    }

    #
    # choice.prob0 = choice.prob(bigBeta0)
    # choice.prob1 = choice.prob(bigBeta1)
    #
    # tmp.Ly.b0 = lapply(1:1, choice.prob0)[[1]]
    # tmp.Ly.b1 = lapply(1:1, choice.prob1)[[1]]
    #
    # Ly.b0 = Reduce("*",tmp.Ly.b0)
    # Ly.b1 = Reduce("*",tmp.Ly.b1)
    Ly.b0 = choice.prob(bigBeta0)
    Ly.b1 = choice.prob(bigBeta1)

    #End of panel data.
    # print(isSymmetric.matrix(bigD))
    # print(bigD)
    # print(mu[[1]])

    # dnorm.b0 =  dmvnorm(x=bigBeta0, mean=mu ,
    #                     sigma = bigD, log = TRUE)
    # dnorm.b1 =  dmvnorm(x=bigBeta1, mean=mu ,
    #                     sigma = bigD, log = TRUE)
    dnorm.b0 =  as.vector(dmvnrm_arma(x = bigBeta0,
                            mean = mu, sigma = bigD, logd=T))
    dnorm.b1 =  as.vector(dmvnrm_arma(x = bigBeta1,
                            mean = mu, sigma = bigD, logd=T))
    F = Ly.b1+dnorm.b1 - (Ly.b0 + dnorm.b0)

    # F = log(Ly.b1)+log(dnorm.b1)-
    #              (log(Ly.b0)+log(dnorm.b0))
    # #print(head(F[[1]]))
    #F[[1]] > accept.rule
    TrueOrFalse = (F > log(accept.rule))

    #Update beta0 if accept new draws.
    acc.rate = mean(TrueOrFalse)
    #acc.rate = mean(do.call(rbind,acc.rate))

    swaps = function(a,b,Trues){
      Falses = !Trues
      return(a*Falses + b*Trues)
    }

    bigBeta0 = swaps(bigBeta0,bigBeta1,TrueOrFalse)
    #
    #print(sum(is.na.data.frame(bigBeta1)))
    #print(sum(is.na.data.frame(bigBeta0)))

    if (sum(is.na.data.frame(bigBeta0)) != 0 |
        sum(is.na.data.frame(bigBeta1) != 0)){
      print("b1")
      print(bigBeta1)
      print("TF")
      print(TrueOrFalse)
      print("Sum")
      print(log(Ly.b1)+log(dnorm.b1))
      print("Ly")
      print(log(Ly.b1))
      print("dn")
      print(log(dnorm.b1))

    }

    #print(c("acceptance rate: ",sum(TrueOrFalse)/dim_N))
    #print("next i")
    return(list(theta = bigBeta0, acc.rate = acc.rate))
    #return(list(theta = bigBeta0))
  }


  myMHbeta.draw.v3 = function(
    coeff_theta0 = theta0, choice = choice, dim_T = Ts, rho = .23,
    bigD = bigD, mu = theta_mu0, Xi0 , attributes.X, menu0,
    case = 0, Adaptive = FALSE, runs = 0, mixture = .05){
    # print(var(coeff_theta0))
    accept.rule = runif(n = 1)

    #Proposed distribution.
    dm = dim(coeff_theta0)
    dimN = dm[1]
    dimK = dm[2]

    #Current value.
    bigBeta0 = coeff_theta0

    #Proposed new draw.

   bigBeta1 = mvrnorm(dimN, mu = mu,
              Sigma = bigD)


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
      return(log(Ly.b))
    }

    #
    # choice.prob0 = choice.prob(bigBeta0)
    # choice.prob1 = choice.prob(bigBeta1)
    #
    # tmp.Ly.b0 = lapply(1:1, choice.prob0)[[1]]
    # tmp.Ly.b1 = lapply(1:1, choice.prob1)[[1]]
    #
    # Ly.b0 = Reduce("*",tmp.Ly.b0)
    # Ly.b1 = Reduce("*",tmp.Ly.b1)
    Ly.b0 = choice.prob(bigBeta0)
    Ly.b1 = choice.prob(bigBeta1)

    #End of panel data.
    # print(isSymmetric.matrix(bigD))
    # print(bigD)
    # print(mu[[1]])

    # dnorm.b0 =  dmvnorm(x=bigBeta0, mean=mu ,
    #                     sigma = bigD, log = TRUE)
    # dnorm.b1 =  dmvnorm(x=bigBeta1, mean=mu ,
    #                     sigma = bigD, log = TRUE)
    # dnorm.b0 =  as.vector(dmvnrm_arma(x = bigBeta0,
    #                                   mean = mu, sigma = bigD, logd=T))
    # dnorm.b1 =  as.vector(dmvnrm_arma(x = bigBeta1,
    #                                   mean = mu, sigma = bigD, logd=T))
    F = Ly.b1 -(Ly.b0 )

    # F = log(Ly.b1)+log(dnorm.b1)-
    #              (log(Ly.b0)+log(dnorm.b0))
    # #print(head(F[[1]]))
    #F[[1]] > accept.rule
    TrueOrFalse = (F > log(accept.rule))

    #Update beta0 if accept new draws.
    acc.rate = mean(TrueOrFalse)
    #acc.rate = mean(do.call(rbind,acc.rate))

    swaps = function(a,b,Trues){
      Falses = !Trues
      return(a*Falses + b*Trues)
    }

    bigBeta0 = swaps(bigBeta0,bigBeta1,TrueOrFalse)

    #print(c("acceptance rate: ",sum(TrueOrFalse)/dim_N))
    #print("next i")
    return(list(theta = bigBeta0, acc.rate = acc.rate))
    #return(list(theta = bigBeta0))
  }

myMHPanel2.draw = function(
  coeff_theta0 = theta0, choice = choice, dim_T = Ts, rho = .23,
  bigD = bigD, mu = theta_mu0, Xi0 , attributes.X,
  case = 0, Adaptive = FALSE, runs = 0, D = empirical.D){
 # print(var(coeff_theta0))
  accept.rule = runif(n = 1)
  #accept.rule = runif(n = length(beta0))
  #Proposed distribution.
  dm = dim(coeff_theta0)
  dimN = dm[1]
  dimK = dm[2]
  # print("var1")
  # print(var(coeff_theta0[,1])*dimN)
  # print("var2")
  # print(var(coeff_theta0[,2])*dimN)

    #Current value.
  bigBeta0 = coeff_theta0

  #Proposed new draw.

  ###Does it matter to have many draws over time?
  ###Draw for one period.
  # bigBeta1 = mvrnorm(dimN, mu = rep(0,dim_parameter),
  #                   Sigma = diag(c(rep(10^-10000,dim_product),rep(1,dim_theta))))
  #bigBeta1 = mvrnorm(dimN, mu = rep(0,dim_parameter),
  #                   Sigma = diag(c(rep(1,dim_product),rep(1,dim_theta))))

  #bigBeta1 = lapply(1:dim_T, function(i) bigBeta0[[i]] + rho*bigBeta1[[i]]%*%chol(bigD))
  bigBeta1 = mvrnorm(dimN, mu = rep(0,dimK),
                     Sigma = diag(1,dimK))

  ###Random walk.
  ###08202017 Add adaptive MH here. See Roberts and Rosenthal (2008), p.3.
  if (Adaptive == TRUE){

    if (runs<= 2*dimK) bigBeta1 =  bigBeta0 +  sqrt(0.1^2/dimK)*bigBeta1
    if (runs> 2*dimK){
      mixture = .05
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
  }


  choice.prob = function(b){
    #Input a list.
    # print("b")
    # print(head(b[[1]]))
    #print(head(d))
    # print(head(choice))
    # print(class(choice))
    alpha = Xi0
    beta =  b
    Ns = dim(beta)[1]
    #Constant for i over time.
    #beta = (b[[1]])[,(1+dim_product):dim_parameter]
    #n = dim(beta)[1]
    function(j){
      #print(i)
      alphaj = t(matrix(rep(alpha[[j]],Ns),dim_product,Ns))

      exp_U = exp(beta%*%attributes.X[[j]] + alphaj)
      Ly.b = exp_U/rowSums(exp_U)
      #print(head(Ly.b))
      if (case == 3){
        #Use aggregated prob.

        #debug(agg.share.prob)
        Ly.b = agg.share.prob(Ly.b)
        #print(head(Ly.b))
      }
      if (case == 4){
        #Use aggregated prob.
        Ly.b = agg.share.prob2(Ly.b)
      }

      Ly.b = Ln.i(Ly.b, choice = choice[[j]])
      return(Ly.b)
    }
  }

  choice.prob0 = choice.prob(bigBeta0)
  choice.prob1 = choice.prob(bigBeta1)

  tmp.Ly.b0 = lapply(1:dim_T, choice.prob0)
  tmp.Ly.b1 = lapply(1:dim_T, choice.prob1)

  Ly.b0 = Reduce("*",tmp.Ly.b0)
  Ly.b1 = Reduce("*",tmp.Ly.b1)

  #End of panel data.
  # print(isSymmetric.matrix(bigD))
  # print(bigD)
  # print(mu[[1]])
  dnorm.b0 =  dmvnrm_arma(x = bigBeta0,
                          mean = mu, sigma = bigD, logd=T)
  dnorm.b1 =  dmvnrm_arma(x = bigBeta1,
                          mean = mu, sigma = bigD, logd=T)
  # dnorm.b0 =  dmvnorm(x=bigBeta0, mean=mu ,
  #           sigma = bigD, log = TRUE)
  # dnorm.b1 =  dmvnorm(x=bigBeta1, mean=mu ,
  #           sigma = bigD, log = TRUE)

  F = log(Ly.b1)+dnorm.b1-(log(Ly.b0)+dnorm.b0)

  # F = log(Ly.b1)+log(dnorm.b1)-
  #              (log(Ly.b0)+log(dnorm.b0))
  # #print(head(F[[1]]))
  #F[[1]] > accept.rule
  TrueOrFalse = (F > log(accept.rule))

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
   if (sum(is.na.data.frame(bigBeta0)) != 0 |
            sum(is.na.data.frame(bigBeta1) != 0)){
     print("b1")
     print(bigBeta1)
     print("TF")
     print(TrueOrFalse)
     print("Sum")
     print(log(Ly.b1)+log(dnorm.b1))
     print("Ly")
     print(log(Ly.b1))
     print("dn")
     print(log(dnorm.b1))

   }

 #How to rewrite this?
  # for (i in 1:dim_T){
  #   whichTrue = which(TrueOrFalse[[i]])
  #   bigBeta0[[i]][whichTrue,]=
  #     bigBeta1[[i]][whichTrue,]
  # }

  #print(c("acceptance rate: ",sum(TrueOrFalse)/dim_N))
  #print("next i")
  return(list(theta = bigBeta0, acc.rate = acc.rate))
}







###Collect functions here.
show.stat = function(l, h,k){
  print(quantile(l,c(.025,.975)))
  print(sd(l))
  plot(l,xlab="MCMC runs", ylab=k)
  abline(h= h, col = "red")

}

show.stat2 = function(l){
  return(quantile(l,c(.025,.975)))
}

agg.share = function(share){
  return(c(share[1], (share[2]+ share[3]),
           1 - share[1]- (share[2]+ share[3]))
  )
}

agg.share.v2 = function(share, menus, firms){
  return( sapply(1:max(firms), function(i)
                 sum(share[which(menus==i)])))
}

agg.share2= function(share){
  return(c(share[1],
           1 - share[1] ))

}

listToMatrix <- function(z,k) matrix(unlist(z),
                                     ncol = k, byrow = TRUE)
tables = function(dim_p){
  function(choice){
    #    shares = vector("numeric", dim_p)
    return(sapply(1: dim_p, function(i)
      sum(choice == i), simplify = TRUE))
  }
}



agg.share.prob = function(prob){
  # probx = c(prob[,1], (prob[,2]+ prob[,3]),
  #           (prob[,4]+ prob[,5]))
  # return(matrix(probx,nrow = dim_N, ncol = dim_firm))
   return(cbind(prob[,1], (prob[,2]+ prob[,3]),
           (prob[,4]+ prob[,5])))
}

agg.share.prob.v2 = function(prob, menus){
  #Menus is a list of vector indexing firms.
  ### By fault, firm 1 is outside option.
  #menus = c(1, 3, 2, 2, 3)
  firms = sort(unique(menus))
  return(
    cbind(prob[,1],
               sapply(2:max(firms), function(i)
                 rowSums(prob[,which(menus==i), drop = FALSE])))
    )
  }
#When case = 4; i.e., only inside/outside goods.
agg.share.prob2 = function(prob){
  # probx = c(prob[,1],
  #           1 - prob[,1])
  # return(matrix(probx,nrow = dim_N, ncol = 2))
  return(cbind(prob[,1],1-prob[,1]))
}


choice.firm = function(choice){
  share0 = rep(0, length(choice))
  for (i in 1:length(choice)){
    if (choice[i] == 1) share0[i] = 1
    else if (choice[i] == 2 | choice[i] == 3) share0[i] = 2
    else share0[i] = 3
  }
  return(share0)
}

choice.firm2 = function(choice){
  share0 =  rep(0,length(choice))
  for (i in 1:length(choice)){
    if (choice[i] == 1) share0[i] = 1
    else share0[i] = 2
  }
  return(share0)
}


cf.c = function(share.firm){
    choice0 = rep(1,sum(share.firm))
    l = sum(share.firm)
    i = share.firm[1]
    j = share.firm[1] + share.firm[2]
    choice0[(i+1):j] =
      sample(2:3, (i+1):j,replace = T)
    choice0[(j+1):l] =
      sample(4:dim_product , (j+1):l ,replace = T)
    return(choice0)
}


##Gibbs sampling for unobserved choices at aggregated level.
decision8.draw = function(choice.f, beta0, attributes.X, epsilon_J, case = 3){
  dim_N = dim(beta0)[[1]]
  pairs = split(sample(1:dim_N),rep(1:(dim_N/2),each=2))
  accept.rate = rep(FALSE, length(beta0))
  #Switch choice if pairs are not in the same
  # company.

  swap.prob = dgp.prob5(beta = beta0, epsilon_J = epsilon_J,
                                   attributes.X = attributes.X)

  if (case == 3) swap.prob = agg.share.prob(swap.prob)
  if (case == 4) swap.prob = agg.share.prob2(swap.prob)

  #print(swap.prob)

  #print(dim(swap.prob))
  #print(length(swap.prob))
  choice0 = choice.f
  choicef = choice.f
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



##Gibbs sampling for unobserved choices at aggregated level.


##Initialize latent choices.
rnd.choice = function(share){
  choice0 = rep(0,length(share))
  for (i in 1:length(share)){
    if (i==1){
      choice0[1:share[1]] = i
      j = share[1] + 1
    }
    else{
      #if (share[i] == 0) break
      choice0[j:(j+share[i]-1)] = i
      j = j + share[i]
    }
  }
  return(choice0)
}

rnd.choice2.v2 = function(s, d){

  # s1 = round(s[1],1)
  # s2 = round(s[2],1)
  # s3 = round(s[3],1)
  # s4 = round(s[4],1)
  # s5 = round(s[5],1)
  #
  #return(sample(c(rep(1,s1),rep(2,s2),rep(3,s3),rep(4,s4),rep(5,s5))))

  return(sample(unlist(sapply(1:d, function(i) rep(i,s[i])))))

}


rnd.choice3 = function(mktshare, size){

  # s1 = round(s[1],1)
  # s2 = round(s[2],1)
  # s3 = round(s[3],1)
  # s4 = round(s[4],1)
  # s5 = round(s[5],1)
  #
  #return(sample(c(rep(1,s1),rep(2,s2),rep(3,s3),rep(4,s4),rep(5,s5))))

  return(sample(unlist(sapply(1:size, function(i) rep(i,mktshare[i])))))

}


rnd.choice2 = function(s){

  s1 = round(s[1],1)
  s2 = round(s[2],1)
  s3 = round(s[3],1)
  s4 = round(s[4],1)
  s5 = round(s[5],1)

  return(sample(c(rep(1,s1),rep(2,s2),rep(3,s3),rep(4,s4),rep(5,s5))))
}

rnd.choice3 = function(s){

  f1 = round(s[1],1)
  f2 = round(s[2],1) + round(s[3],1)
  f3 = round(s[4],1) + round(s[5],1)

  return(sample(c(rep(1,f1),rep(2,f2),rep(3,f3))))
}

rnd.choice4 = function(s){

  f1 = round(s[1],1)
  f2 = round(s[2],1) + round(s[3],1)
  f3 = round(s[4],1) + round(s[5],1)
  f4 = f2 + f3
  return(sample(c(rep(1,f1),rep(2,f4))))
}

slicing = function(data, jump  = 10){
  out = vector("list",length(data)/jump)
  l = 1
  for (i in 1:length(data)){
    if (i%%jump == 0){
      out[[l]] = data[[i]]
      l = l + 1
    }
  }

  return(out)
}


###Errors over time.
gumbel.draw = function(x){
  gumbel = runif(dim_N*dim_product)
  return(matrix(log(-log(1 - gumbel)), dim_N, dim_product))
}


###Attributes are product/alternative specific.
### First row is set to one for constants.
attributes.draw = function(x){
  return(matrix(mvrnorm(dim_product*dim_theta,rep(0,dim_theta),hyper_E),
                #return(matrix(1.5*c(runif(dim_product*dim_theta),runif(dim_product*dim_theta)),
                              dim_theta,dim_product))
}

attributes.draw2 = function( dim_product){
  return(matrix(mvrnorm(dim_product*dim_theta,rep(0,dim_theta),
                          diag(1,dim_theta)),
                            dim_theta,dim_product))
}


dgp.prob5 =
  function(beta, attributes.X, epsilon_J){
    #Modify codes here for panel data.
   # print(head(beta%*%attributes.X))
    Ns = dim(beta)[1]
    #alphaj = t(matrix(rep(epsilon_J,Ns),dim_product,Ns))
    alphaj = rep.row(epsilon_J,Ns)
    exp_U = exp(beta%*%attributes.X + alphaj)
   # print(head(exp_U))
   # print(head(exp_U/rowSums(exp_U)))

    return(exp_U/rowSums(exp_U))

}


dgp6 = function(Xi,beta,Xs){
  #Model is U_ij = theta^i_j*X_j + epsilon_j + e_ij for each t.
  #              = (a_ij + epsilon_j) - b1*p + b2*x2 + e_ij.
  alpha =  t(matrix(rep(Xi,dim_N),dim_product,dim_N))
  # Utility = beta %*% attributes.X[[i]]  + gumbelT[[i]]   + epsilon_J
  # maxU = apply(Utility, 1, max)
  # choice = apply(Utility, 1, which.max)
  #
  wt = exp(beta %*% Xs    + alpha)
  #Utility = sapply(1:dim(Utility1)[1], function(j) Utility1[j,] + epsilon_J[[i]])
  mn = t(apply(wt, 1, rmultinom, n = 1, size = 1))
  choice = apply(mn, 1, which.max)
  #share = table(choice)/dim_N

  ##To avoid rounding errors....
  #share = tables.share(choice)/dim_N
  tables.share = tables(dim_p = dim_product)
  share = tables.share(choice)
  data = data.frame(choice = choice,
                    time = rep(i,dim_N), index = c(1:dim_N))
  return(list(data = data, share = colSums(mn)))
}

sampleDist = function(n, group, prob) {
  sample(x = group, n, replace = T, prob = prob)
}

dgp6.v2 = function(Xi,beta,Xs,dim_product, pct = FALSE){
  #Model is U_ij = theta^i_j*X_j + epsilon_j + e_ij for each t.
  #              = (a_ij + epsilon_j) - b1*p + b2*x2 + e_ij.
  dim_N = nrow(beta)
  alpha =  t(matrix(rep(Xi,dim_N),dim_product,dim_N))
  # Utility = beta %*% attributes.X[[i]]  + gumbelT[[i]]   + epsilon_J
  # maxU = apply(Utility, 1, max)
  # choice = apply(Utility, 1, which.max)
  #
  wt = exp(beta %*% Xs    + alpha)
  #Utility = sapply(1:dim(Utility1)[1], function(j) Utility1[j,] + epsilon_J[[i]])
  mn = t(apply(wt, 1, rmultinom, n = 1, size = 1))
  choice = apply(mn, 1, which.max)
  #share = table(choice)/dim_N
  tables.share = tables(dim_p = dim_product)
  ##To avoid rounding errors....

  if (pct == TRUE) share = colSums(mn)/dim_N
  else  share = colSums(mn)
  data = data.frame(choice = choice,
                    time = rep(i,dim_N), index = c(1:dim_N))
  return(list(data = data, share = share ))
}

dgp6.v2 = function(Xi,beta,Xs,dim_product, pct = FALSE){
  #Model is U_ij = theta^i_j*X_j + epsilon_j + e_ij for each t.
  #              = (a_ij + epsilon_j) - b1*p + b2*x2 + e_ij.
  dim_N = nrow(beta)
  alpha =  t(matrix(rep(Xi,dim_N),dim_product,dim_N))
  # Utility = beta %*% attributes.X[[i]]  + gumbelT[[i]]   + epsilon_J
  # maxU = apply(Utility, 1, max)
  # choice = apply(Utility, 1, which.max)
  #
  wt = exp(beta %*% Xs    + alpha)
  #Utility = sapply(1:dim(Utility1)[1], function(j) Utility1[j,] + epsilon_J[[i]])
  mn = t(apply(wt, 1, rmultinom, n = 1, size = 1))
  choice = apply(mn, 1, which.max)
  #share = table(choice)/dim_N
  tables.share = tables(dim_p = dim_product)
  ##To avoid rounding errors....

  if (pct == TRUE) share = colSums(mn)/dim_N
  else  share = colSums(mn)
  # data = data.frame(choice = choice,
  #                   time = rep(i,dim_N), index = c(1:dim_N))
  #
  data = data.frame(choice = choice,
                    index = c(1:dim_N))

  return(list(data = data, share = share ))
}



Ln.i = function(d,choice){
  # print(choice)
  # print(dim(d))
  #print(length(choice))
  # print(length(d))
  # print(class(d))
  # print(class(choice))
  # return(sapply(1:length(choice),
  #               function(i) d[i,choice[i]], simplify = TRUE))

  return(rowSums(d*choice))

}

myINVWISH = function(nu_1,ss_1, dimK){
  ##      xxx = mvrnorm(nu_1, mu = c(rep(0,K)), Sigma = diag(rep(1,K)))
  ndraw = mvrnorm(nu_1, mu = c(rep(0,dimK)), Sigma = diag(rep(1,dimK)))
  #print(nu_1)
#  library(randtoolbox)
#   h.draw = halton(n=100 + nu_1, dim = dimK, init = TRUE)
# # print(head(h.draw))
# # print(length(h.draw))
#  ndraw = qnorm(h.draw)[101:(100+nu_1),]


  ##       XD = chol(solve(ss_1)) #t(XD)%*%XD = solve(ss_1)
  #print(chol(solve(ss_1)))
  cholD = chol(solve(ss_1))
  #       out =  matrix(c(rep(0,dim_theta*dim_theta)),dim_theta,dim_theta)

  #       for (i in 1:nu_1){
  #         temp = t(XD)%*%xxx[i,]
  #         out = out + temp%*%t(temp)
  #       }
  #

  # temp0 = lapply(1:nu_1, function(i) t(cholD)%*%ndraw[i,])
  # temp  = lapply(1:nu_1, function(i) temp0[[i]]%*%t(temp0[[i]]))
  # out = Reduce("+", temp)
  temp = ndraw%*%cholD
  out = t(temp)%*%temp
  return(solve(out/nu_1))
#  return(solve(out/nu_1))
}

myVar2 = function(y,mu){
  demean2 = function(y,mu){
    d = dim(y)
#    Z = matrix(rep(0,d[1]*d[2]),d[1],d[2])
#     for(i in 1:d[1]){
#      Z[i,] = y[i,] - mu
#    }
    Z = sapply(1:d[1], function(i) y[i,] - mu)
    return(t(Z))
  }
  Z = demean2(y,mu)
  return(t(Z) %*% Z/dim(Z)[1])
}


implied_eJ = function(coeff_theta0, theta_mu, bigD, Sigma_J){
  function(i){

    #mu_alpha = lapply(1:dim_T, function(i)  theta_mu[1:dim_product])
    #mu_beta = lapply(1:dim_T, function(i) theta_mu[(1+dim_product):dim_parameter])
    mu_alpha = theta_mu[1:dim_product]
    mu_beta =  theta_mu[(1+dim_product):dim_parameter]

    #coeff_theta0 = coeff_theta0
    ##Pull out alpha_ij
    ## Assume repeated cross-sectional data.
    alpha0 = lapply(1:dim_T, function(i) (coeff_theta0[[i]])[,1:dim_product])
    beta0 = lapply(1:dim_T, function(i) (coeff_theta0[[i]])[,(1+dim_product):dim_parameter])
    #
    # #Decompose bigD.
    D_alpha = bigD[1:dim_product,1:dim_product]
    D_AB = bigD[1:dim_product,(dim_product+1):dim_parameter]
    D_beta = bigD[(dim_product+1):dim_parameter, (dim_product+1):dim_parameter]
    #


    dim_N = dim(alpha0[[1]])[1]
    dim_J = dim(alpha0[[1]])[2]

    ##Conditional variance of alpha.
    #  C = solve(D_alpha - D_AB%*%solve(D_beta)%*%t(D_AB))
    C = (D_alpha - D_AB%*%solve(D_beta)%*%t(D_AB))

    #    mat_J = t(matrix(rep(colMeans(alpha0[[i]]),dim_N),
    #                    dim_J,dim_N))
    mat_J = t(matrix(rep(mu_alpha,dim_N),
                     dim_J,dim_N))
    colM.beta0 = t(matrix(rep(mu_beta,dim_N),
                          dim_theta,dim_N))

    # h = t(matrix(rep(colMeans(alpha0[[i]]) - mu_alpha[[i]],dim_N),
    #            dim_J,dim_N)) -  (beta0[[i]]-colM.beta0)%*%t(D_AB%*%solve(D_beta))
    ##Conditonal mean ~ MVN(xi_t, C).
    temp_Et = (alpha0[[i]] - mat_J)
    - (beta0[[i]]-colM.beta0)%*%t(D_AB%*%solve(D_beta))

    E_t = colMeans(temp_Et)

    ##Normal-normal posterior mean and varaince.
    ## Assume mean(xi_t) = 0.
    B = solve(dim_N*solve(C) + solve(Sigma_J))
    A_t = B%*%(dim_N*solve(C)%*%E_t)
    return(mvrnorm(1, mu = A_t, Sigma = B))
  }
}


implied_eJ3 = function(coeff_theta0, theta_mu, bigD, Sigma_J){
  function(i){

    #mu_alpha = lapply(1:dim_T, function(i)  theta_mu[1:dim_product])
    #mu_beta = lapply(1:dim_T, function(i) theta_mu[(1+dim_product):dim_parameter])
    mu_alpha = theta_mu[1:dim_product]
    mu_beta =  theta_mu[(1+dim_product):dim_parameter]

    #coeff_theta0 = coeff_theta0
    ##Pull out alpha_ij
    ## Assume repeated cross-sectional data.
    alpha0 = lapply(1:dim_T, function(i) (coeff_theta0[[i]])[,1:dim_product])
    beta0 = lapply(1:dim_T, function(i) (coeff_theta0[[i]])[,(1+dim_product):dim_parameter])
    #
    # #Decompose bigD.
    D_alpha = bigD[1:dim_product,1:dim_product]
    D_AB = bigD[1:dim_product,(dim_product+1):dim_parameter]
    D_beta = bigD[(dim_product+1):dim_parameter, (dim_product+1):dim_parameter]
    #


    dim_N = dim(alpha0[[1]])[1]
    dim_J = dim(alpha0[[1]])[2]

    ##Conditional variance of alpha.
    #  C = solve(D_alpha - D_AB%*%solve(D_beta)%*%t(D_AB))
    C = (D_alpha - D_AB%*%solve(D_beta)%*%t(D_AB))

    #    mat_J = t(matrix(rep(colMeans(alpha0[[i]]),dim_N),
    #                    dim_J,dim_N))
    mat_J = t(matrix(rep(mu_alpha,dim_N),
                     dim_J,dim_N))
    colM.beta0 = t(matrix(rep(mu_beta,dim_N),
                          dim_theta,dim_N))

    # h = t(matrix(rep(colMeans(alpha0[[i]]) - mu_alpha[[i]],dim_N),
    #            dim_J,dim_N)) -  (beta0[[i]]-colM.beta0)%*%t(D_AB%*%solve(D_beta))
    ##Conditonal mean ~ MVN(xi_t, C).
    temp_Et = (alpha0[[i]] - mat_J)
    - (beta0[[i]]-colM.beta0)%*%t(D_AB%*%solve(D_beta))
    #
    # E_t = colMeans(temp_Et)
    #
    # ##Normal-normal posterior mean and varaince.
    # ## Assume mean(xi_t) = 0.
    # B = solve(dim_N*solve(C) + solve(Sigma_J))
    # A_t = B%*%(dim_N*solve(C)%*%E_t)
    return(list(et = temp_Et, C = C))
  }
}


output.hist = function(f, s = 1, e){
  D1.out = rep(0,length(f))
  D.out = vector("list",length(f))

  for (i in 1:length(f)){
    D.out[[i]] = f[[i]]$D
    D1.out[i] = D.out[[i]][2,2]
  }
  return(D1.out)
}
  getmode <- function(v) {
    uniqv <- unique(v)
    uniqv[which.max(tabulate(match(v, uniqv)))]
  }




output.collection5 = function(f, s = 1, e){
#  e = length(f)
  mu.out = vector("list",length(f))
  D.out = vector("list",length(f))
  Sigma_J.out = vector("list",length(f))
  mu1.out = rep(0,length(f))
  D1.out = rep(0,length(f))
  mu2.out = rep(0,length(f))
  D2.out = rep(0,length(f))
  D12.out = rep(0,length(f))

  S1.out = rep(0,length(f))
  S2.out = rep(0,length(f))
  S3.out = rep(0,length(f))
  S4.out = rep(0,length(f))
  S5.out = rep(0,length(f))


  for (i in 1:length(f)){
    mu.out[[i]] = f[[i]]$mu
    D.out[[i]] = f[[i]]$D
    Sigma_J.out[[i]] = f[[i]]$sigma_J
    mu1.out[i] = mu.out[[i]][1]
    mu2.out[i] = mu.out[[i]][2]
    D1.out[i] = D.out[[i]][1,1]
    D2.out[i] = D.out[[i]][2,2]
    D12.out[i] = D.out[[i]][1,2]
    S1.out[i] = Sigma_J.out[[i]][1,1]
    #   S2.out[i] = Sigma_J.out[[i]][2,2]
    #   S3.out[i] = Sigma_J.out[[i]][3,3]
    #   S4.out[i] = Sigma_J.out[[i]][4,4]
    #   S5.out[i] = Sigma_J.out[[i]][5,5]
    #
  }
  print(c("True mu1 is ", hyper_theta[1]))
  print(summary(mu1.out[s:e]))
  print(show.stat(mu1.out[s:e],hyper_theta[1],"mu_beta1"))

  print(c("True mu2 is ", hyper_theta[2]))
  print(summary(mu2.out[s:e]))
  print(show.stat(mu2.out[s:e],hyper_theta[2],"mu_beta2"))

  print(c("True D1 is ", hyper_D[1,1]))
  print(summary(D1.out[s:e]))
  print(show.stat(D1.out[s:e],hyper_D[1,1],"Sigma^2_beta1"))

  print(c("True D2 is ", hyper_D[2,2]))
  print(summary(D2.out[s:e]))
  print(show.stat(D2.out[s:e], hyper_D[2,2],"Sigma^2_beta2"))

  print(c("True D12 is ", hyper_D[1,2]))
  print(summary(D12.out[s:e]))
  print(show.stat(D12.out[s:e], hyper_D[1,2],"Sigma_beta1_beta2"))


  print(c("True J1 is ", hyper_J[1,1]))
  print(summary(S1.out[s:e]))
  print(show.stat(S1.out[s:e], hyper_J[1,1],"Sigma^2_Xi"))

}

output.collection6 = function(f, s = 1, e){
  #  e = length(f)
  mu.out = vector("list",length(f))
  D.out = vector("list",length(f))
  Sigma_J.out = vector("list",length(f))
  mu1.out = rep(0,length(f))
  D1.out = rep(0,length(f))
  mu2.out = rep(0,length(f))
  D2.out = rep(0,length(f))
  D12.out = rep(0,length(f))

  mu3.out = rep(0,length(f))
  mu4.out = rep(0,length(f))
  mu5.out = rep(0,length(f))
  mu6.out = rep(0,length(f))
  #mu7.out = rep(0,length(f))
 # mu8.out = rep(0,length(f))

  S1.out = rep(0,length(f))
  S2.out = rep(0,length(f))
  S3.out = rep(0,length(f))
  S4.out = rep(0,length(f))
  S5.out = rep(0,length(f))


  for (i in 1:length(f)){
    mu.out[[i]] = f[[i]]$mu
    D.out[[i]] = f[[i]]$D
    Sigma_J.out[[i]] = f[[i]]$sigma_J
    mu1.out[i] = mu.out[[i]][1]
    mu2.out[i] = mu.out[[i]][2]
    mu3.out[i] = mu.out[[i]][3]
    mu4.out[i] = mu.out[[i]][4]
    mu5.out[i] = mu.out[[i]][5]
    mu6.out[i] = mu.out[[i]][6]
   # mu7.out[i] = mu.out[[i]][7]
   # mu8.out[i] = mu.out[[i]][8]
    D1.out[i] = D.out[[i]][1,1]
    D2.out[i] = D.out[[i]][2,2]
    D12.out[i] = D.out[[i]][1,2]
    S1.out[i] = Sigma_J.out[[i]][1,1]
    #   S2.out[i] = Sigma_J.out[[i]][2,2]
    #   S3.out[i] = Sigma_J.out[[i]][3,3]
    #   S4.out[i] = Sigma_J.out[[i]][4,4]
    #   S5.out[i] = Sigma_J.out[[i]][5,5]
    #
  }
  print(c("True mu1 is ", hyper_theta[1]))
  print(summary(mu1.out[s:e]))
  print(show.stat(mu1.out[s:e],hyper_theta[1],"mu_beta1"))

  print(c("True mu2 is ", hyper_theta[2]))
  print(summary(mu2.out[s:e]))
  print(show.stat(mu2.out[s:e],hyper_theta[2],"mu_beta2"))


  print(c("True mu3 is ", hyper_theta[3]))
  print(summary(mu3.out[s:e]))
  print(show.stat(mu3.out[s:e],hyper_theta[3],"mu_beta3"))

  print(c("True mu4 is ", hyper_theta[4]))
  print(summary(mu4.out[s:e]))
  print(show.stat(mu4.out[s:e],hyper_theta[4],"mu_beta4"))

  print(c("True mu5 is ", hyper_theta[5]))
  print(summary(mu5.out[s:e]))
  print(show.stat(mu5.out[s:e],hyper_theta[5],"mu_beta5"))

  print(c("True mu6 is ", hyper_theta[6]))
  print(summary(mu6.out[s:e]))
  print(show.stat(mu6.out[s:e],hyper_theta[6],"mu_beta6"))

  # print(c("True mu7 is ", hyper_theta[7]))
  # print(summary(mu7.out[s:e]))
  # print(show.stat(mu7.out[s:e],hyper_theta[7],"mu_beta7"))
  #
  # print(c("True mu8 is ", hyper_theta[8]))
  # print(summary(mu8.out[s:e]))
  # print(show.stat(mu8.out[s:e],hyper_theta[8],"mu_beta8"))
  #
  print(c("True D1 is ", hyper_D[1,1]))
  print(summary(D1.out[s:e]))
  print(show.stat(D1.out[s:e],hyper_D[1,1],"Sigma^2_beta1"))

  print(c("True D2 is ", hyper_D[2,2]))
  print(summary(D2.out[s:e]))
  print(show.stat(D2.out[s:e], hyper_D[2,2],"Sigma^2_beta2"))

  print(c("True D12 is ", hyper_D[1,2]))
  print(summary(D12.out[s:e]))
  print(show.stat(D12.out[s:e], hyper_D[1,2],"Sigma_beta1_beta2"))


  print(c("True J1 is ", hyper_J[1,1]))
  print(summary(S1.out[s:e]))
  print(show.stat(S1.out[s:e], hyper_J[1,1],"Sigma^2_Xi"))

}


ninvGamma2 = function(mu,y){
  #tmp is a matrix
  myVar = function(y,mu){
    return(sum((y-mu)^2)/length(y))
  }
  demean2 = function(y,mu){
    d = dim(y)
    #    Z = matrix(rep(0,d[1]*d[2]),d[1],d[2])
    #     for(i in 1:d[1]){
    #      Z[i,] = y[i,] - mu
    #    }
    Z = sapply(1:d[1], function(i) y[i,] - mu)
    return(t(Z))
  }
  #ssq = demean2(y = y, mu = mu)
  #ssq = ssq%*%t(ssq)

  q = length(y)
  ssq = var(y)*(q-1)
  #ssq = sum(ssq*ssq)

  N = length(y)


  #sigma.bar = myVar(y,mu) #Known mu.
  #print(sigma.bar)
  nu = 1+10^-12 #D.f. for inverse Gamma
  ss = 1 #Scale parameter for inverse Gamma

  ##Posterior for normal-inverse Gamma.
  nu_1 = nu + N #D.f.
  #ss_1 = (nu*ss+N*sigma.bar)/nu_1
  ss_1 = (nu*ss+ssq)/nu_1
  #print(as.numeric(myINVWISH2(nu_1 = nu_1, ss_1 = ss_1, dimK = 1)))
  # print(rinvgamma(n = 1, shape = nu_1/2, scale = nu_1*ss_1/2))
   return(rinvgamma(n = 1, shape = nu_1/2, scale = nu_1*ss_1/2))
  #return(as.numeric(myINVWISH2(nu_1 = nu_1, ss_1 = ss_1, dimK = 1)))

}


ninvGamma = function(mu,y){
  #tmp is a matrix
  myVar = function(y,mu){
    return(sum((y-mu)^2)/length(y))
  }
  demean2 = function(y,mu){
    d = dim(y)
    #    Z = matrix(rep(0,d[1]*d[2]),d[1],d[2])
    #     for(i in 1:d[1]){
    #      Z[i,] = y[i,] - mu
    #    }
    Z = sapply(1:d[1], function(i) y[i,] - mu)
    return(t(Z))
  }
  ssq = demean2(y = y, mu = mu)
  #ssq = ssq%*%t(ssq)
  ssq = sum(ssq*ssq)

  N = length(y)


  #sigma.bar = myVar(y,mu) #Known mu.
  #print(sigma.bar)
  nu = 1+10^-6 #D.f. for inverse Gamma
  ss = 1 #Scale parameter for inverse Gamma

  ##Posterior for normal-inverse Gamma.
  nu_1 = nu + N #D.f.
  #ss_1 = (nu*ss+N*sigma.bar)/nu_1
  ss_1 = (nu*ss+ssq)/nu_1
  #print(as.numeric(myINVWISH2(nu_1 = nu_1, ss_1 = ss_1, dimK = 1)))
 # print(rinvgamma(n = 1, shape = nu_1/2, scale = nu_1*ss_1/2))
  #return(rinvgamma(n = 1, shape = nu_1/2, scale = nu_1*ss_1/2))
    return(as.numeric(myINVWISH2(nu_1 = nu_1, ss_1 = ss_1, dimK = 1)))

}

###This is used for panel data.
myBayesianPanel = function(runs = 10000 ,theta_mu , bigD , Sigma_J, case = 1){
  ##Input: theta_mu = (alpha + epsilon,beta), D-matrix and Sigma_J.
  ## Revise theta_mu as (mu_alpha,mu_beta): 1xdim_product

  ###Suppose we do not need to draw choices...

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
  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #                                               Sigma = bigD0))
  beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = theta_mu0,
                                                Sigma = bigD0))


  N = dim_N
  Ts = dim_T


  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  if (case == 2){
    choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2(share[[k]][[i]]))))
  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice3(share[[k]][[i]]))))
    #head(choice.f[[1]])
    print("case 3")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
    # print(tables.share(rnd.choice2(share[[1]])))
  }

  else if (case == 4){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice4(share[[k]][[i]]))))

    print("case 4")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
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
    temp_beta = lapply(1:markets, function(k)
      t(sapply(1:dim_N, function(i)
        beta0[[k]][i,] - theta_mu0)))
    #debug(myGibbsD.draw)
    #bigD0 = myGibbsD.draw(mu_beta,beta)
    # bigD0 = myGibbsD.draw(theta_mu0,do.call(rbind,beta0))
    #print(halton(n = 1000, dim = 2, normal = FALSE))
    errors = do.call(rbind,temp_beta)
    bigD0 = myGibbsD.draw(c(0,0),errors)
    empirical.D = t(errors)%*%errors
    #print(bigD0)
    theta_mu0 = myGibbsMu.draw(bigD = bigD0, y = do.call(rbind,beta0))

    sub.Xi = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product]))
    # print(head(epsilon_J0))
    #   print(head(sub.Xi))
    Xis = as.matrix(unlist(sub.Xi))
    # print(dim(Xis))
    #print(var(Xis))
    Sigma1 = ninvGamma2(0,as.matrix(unlist(sub.Xi)))
    Sigma_J0 = Sigma1*diag(1,dim_product)

    if (case == 1 | case == 2){

      theta.draw = lapply(1:markets, function(k)
        myMHPanel2.draw(coeff_theta0 = beta0[[k]],
                        choice = choice0[[k]],
                        Xi0 = epsilon_J0[[k]],
                        rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0 ,
                        attributes.X = attributes.X[[k]],
                        case = case))
    }
    else if (case == 3 | case == 4){
      theta.draw = lapply(1:markets, function(k)
        myMHPanel2.draw(coeff_theta0 = beta0[[k]],
                        choice = choice.f[[k]],
                        Xi0 = epsilon_J0[[k]],
                        rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0,
                        attributes.X = attributes.X[[k]],
                        case = case))
    }

    #stopCluster(cl)
    #Updated theta0 = (alpha_ijt+e_jt, beta_it)
    beta0 = lapply(1:markets, function(k) theta.draw[[k]]$theta)
    #theta0 = lapply(1:dim_T, function(i) beta0)
    acc.rate2 = theta.draw[[1]]$acc.rate

    acc.rate2 = mean(do.call(rbind,
                             lapply(1:markets, function(k) theta.draw[[k]]$acc.rate)))


    #print(acc.rate1)

    #print(acc.rate2)


    #alpha0 = Xi0
    #beta0 = theta0


    if (case == 3 | case == 4 ) choice.f =
      lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          decision8.draw(choice.f[[k]][[j]],
                         beta0 = beta0[[k]],
                         attributes.X = attributes.X[[k]][[j]],
                         epsilon_J = epsilon_J0[[k]][[j]],
                         case = case)))
    else if (case == 2){
      choice0 = lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          decision8.draw(choice0[[k]][[j]],
                         beta0 = beta0[[k]],
                         attributes.X = attributes.X[[k]][[j]],
                         epsilon_J = epsilon_J0[[k]][[j]],
                         case = case)))
    }



    ###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
    ### Inputs are demeaned mu, demeaned theta,
    ### Sigma_J, D and xi.
    ### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
    #debug(myMH8Xi3.draw)
    #print(var(as.numeric(do.call(rbind,epsilon_J0))))
    if (case == 2) sub.Xi = lapply(1:markets, function(k)
      myMH8Xi3.draw(beta0 = beta0[[k]] ,
                    choice = choice0[[k]],
                    Xi0 = sub.Xi[[k]],
                    Sigma_J0 = Sigma_J0 ,
                    rho = rho1,
                    attributes.X = attributes.X[[k]],
                    case = case))
    else if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
      myMH8Xi3.draw( beta0 = beta0[[k]] ,
                     choice = choice.f[[k]],
                     Xi0 = sub.Xi[[k]],
                     Sigma_J0 = Sigma_J0,
                     rho = rho1,
                     attributes.X = attributes.X[[k]],
                     case = case))

    acc.rate1 = mean(do.call(rbind,
                             lapply(1:markets, function(k) sub.Xi[[k]]$acc.rate)))

    epsilon_J0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i)
        c(0,sub.Xi[[k]]$Xi0[[i]])))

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
    if (acc.rate2>0.352) rho2 = rho2*r2
    else if (acc.rate2<0.352) rho2 = rho2/r2
    #print(rho)

  }
  #return(slicing(output))
  return(output)
}


sampleDist = function(n, group, prob) {
  sample(x = group, n, replace = T, prob = prob)
}

#M5 is used for simulations. Add demographic charac.
myBayesian3indM5 =function(runs = 10000 , RW = TRUE, demographics,
                           share = share,  attributes.X = attributes.X,
                           theta_mu , bigD , Sigma_J, case = 1){

  ###Suppose we do not need to draw choices...
  N = dim_N
  Ts = dim_T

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
  #beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = theta_mu0,
  #                                              Sigma = bigD0))

  X1 = demographics[[1]]
  X2 = demographics[[2]]
  bigX =  bdiag(do.call(rbind,X1),do.call(rbind,X2))
  dim_b = ncol(bigX)

  tmp_beta_i = lapply(1:markets, function(i) cbind(X1[[i]]%*%theta_mu0[1:3],
                                                   X2[[i]]%*%theta_mu0[4:6]))

  ###Initialize beta0.
  beta0 = lapply(1:markets, function(l) t(sapply(1:N, function(i)
    draw_beta_i(tmp_beta_i[[l]][i,], bigD0))))


  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  if (case == 2){
    choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2(share[[k]][[i]]))))
  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice3(share[[k]][[i]]))))
    #head(choice.f[[1]])
    print("case 3")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
    # print(tables.share(rnd.choice2(share[[1]])))
  }

  else if (case == 4){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice4(share[[k]][[i]]))))

    print("case 4")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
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
      r2 = 1.5^2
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

    # temp_beta = lapply(1:markets, function(k)
    #   t(sapply(1:dim_N, function(i)
    #     beta0[[k]][i,] - theta_mu0)))
    #debug(myGibbsD.draw)
    #bigD0 = myGibbsD.draw(mu_beta,beta)
    # bigD0 = myGibbsD.draw(theta_mu0,do.call(rbind,beta0))
    #print(halton(n = 1000, dim = 2, normal = FALSE))

    # bigD0 = myGibbsD.draw(c(0,0),do.call(rbind,temp_beta))
    # #print(bigD0)
    # theta_mu0 = myGibbsMu.draw(bigD = bigD0, y = do.call(rbind,beta0))
    #

    if (case == 3 | case == 4 ) choice.f =
        lapply(1:markets, function(k)
          lapply(1:dim_T, function(j)
            decision8.draw(choice.f[[k]][[j]],
                           beta0 = beta0[[k]],
                           attributes.X = attributes.X[[k]][[j]],
                           epsilon_J = epsilon_J0[[k]][[j]],
                           case = case)))
    else if (case == 2){
      choice0 = lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          decision8.draw(choice0[[k]][[j]],
                         beta0 = beta0[[k]],
                         attributes.X = attributes.X[[k]][[j]],
                         epsilon_J = epsilon_J0[[k]][[j]],
                         case = case)))
    }


    if (case == 1 | case == 2){

      theta.draw = lapply(1:markets, function(k)
        myMHPanel3.draw(coeff_theta0 = beta0[[k]],
                        choice = choice0[[k]],
                        Xi0 = epsilon_J0[[k]],
                        rho = rho2,
                        dim_T = Ts,
                        mu = tmp_beta_i[[k]],
                        bigD = bigD0 ,
                        attributes.X = attributes.X[[k]],
                        case = case))
    }
    else if (case == 3 | case == 4){
      theta.draw = lapply(1:markets, function(k)
        myMHPanel3.draw(coeff_theta0 = beta0[[k]],
                        choice = choice.f[[k]],
                        Xi0 = epsilon_J0[[k]],
                        rho = rho2,
                        dim_T = Ts,
                        mu = tmp_beta_i[[k]],
                        bigD = bigD0,
                        attributes.X = attributes.X[[k]],
                        case = case))
    }

    #stopCluster(cl)
    #Updated theta0 = (alpha_ijt+e_jt, beta_it)
    beta0 = lapply(1:markets, function(k) theta.draw[[k]]$theta)
    #theta0 = lapply(1:dim_T, function(i) beta0)
    # acc.rate2 = theta.draw[[1]]$acc.rate

    acc.rate2 = mean(do.call(rbind,
                             lapply(1:markets, function(k) theta.draw[[k]]$acc.rate)))


    #print(acc.rate1)

    #print(acc.rate2)


    #alpha0 = Xi0
    #beta0 = theta0


    bigY =do.call(rbind,beta0)

    ###Where should I put them?
    col_y = ncol(bigY)


    #Update theta_mu0.
    theta_mu0 = mySUR2(bigY = bigY, bigX = bigX, D_initial = bigD0)
    tmp_beta_i = lapply(1:markets, function(i) cbind(X1[[i]]%*%theta_mu0[1:3],
                                                     X2[[i]]%*%theta_mu0[4:6]))

    ####MyGibbsD.draw requires demeaned vectors!!!
    residule = matrix(c(bigY)-bigX%*%theta_mu0,N*markets,col_y)

    ##Update var-cov matrix.
    bigD0 = myGibbsD.draw(rep(0,col_y),residule)


    ###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
    ### Inputs are demeaned mu, demeaned theta,
    ### Sigma_J, D and xi.
    ### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
    #debug(myMH8Xi3.draw)
    #print(var(as.numeric(do.call(rbind,epsilon_J0))))
    if (case == 2) sub.Xi = lapply(1:markets, function(k)
      myMH8Xi3.draw(beta0 = beta0[[k]] ,
                    choice = choice0[[k]],
                    Xi0 = sub.Xi[[k]],
                    Sigma_J0 = Sigma_J0 ,
                    rho = rho1,
                    attributes.X = attributes.X[[k]],
                    case = case))
    else if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
      myMH8Xi3.draw( beta0 = beta0[[k]] ,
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


    if (l%%1000 == 0){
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
    if (acc.rate2>0.352) rho2 = rho2*r2
    else if (acc.rate2<0.352) rho2 = rho2/r2
    #print(rho)

  }
  #return(slicing(output))
  return(output)
}


#M4 is used for simulations.
myBayesian3indM4v3 =function(runs = 10000 , RW = TRUE,
                             share = share,  attributes.X = attributes.X,
                             theta_mu , bigD , Sigma_J, case = 1){

  ###Suppose we do not need to draw choices...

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
  beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = theta_mu0,
                                                Sigma = bigD0))


  N = dim_N
  Ts = dim_T


  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  if (case == 2){
    choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2(share[[k]][[i]]))))
  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice3(share[[k]][[i]]))))
    #head(choice.f[[1]])
    print("case 3")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
    # print(tables.share(rnd.choice2(share[[1]])))
  }

  else if (case == 4){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice4(share[[k]][[i]]))))

    print("case 4")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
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
    theta_mu0 = myGibbsMu.draw(bigD = bigD0, y = do.call(rbind,beta0))

    ###This is error terms.
    temp_beta = lapply(1:markets, function(k)
      t(sapply(1:dim_N, function(i)
        beta0[[k]][i,] - theta_mu0)))
    #debug(myGibbsD.draw)
    #bigD0 = myGibbsD.draw(mu_beta,beta)
    # bigD0 = myGibbsD.draw(theta_mu0,do.call(rbind,beta0))
    #print(halton(n = 1000, dim = 2, normal = FALSE))

    bigD0 = myGibbsD.draw(c(0,0),do.call(rbind,temp_beta))
    #print(bigD0)

    if (case == 1 | case == 2){

      theta.draw = lapply(1:markets, function(k)
        myMHPanel2.draw(coeff_theta0 = beta0[[k]],
                        choice = choice0[[k]],
                        Xi0 = epsilon_J0[[k]],
                        rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0 ,
                        attributes.X = attributes.X[[k]],
                        case = case))
    }
    else if (case == 3 | case == 4){
      theta.draw = lapply(1:markets, function(k)
        myMHPanel2.draw(coeff_theta0 = beta0[[k]],
                        choice = choice.f[[k]],
                        Xi0 = epsilon_J0[[k]],
                        rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0,
                        attributes.X = attributes.X[[k]],
                        case = case))
    }

    #stopCluster(cl)
    #Updated theta0 = (alpha_ijt+e_jt, beta_it)
    beta0 = lapply(1:markets, function(k) theta.draw[[k]]$theta)
    #theta0 = lapply(1:dim_T, function(i) beta0)
    # acc.rate2 = theta.draw[[1]]$acc.rate

    acc.rate2 = mean(do.call(rbind,
                             lapply(1:markets, function(k) theta.draw[[k]]$acc.rate)))


    #print(acc.rate1)

    #print(acc.rate2)


    #alpha0 = Xi0
    #beta0 = theta0

    #
    if (case == 3 | case == 4 ) choice.f =
      lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          decision8.draw(choice.f[[k]][[j]],
                         beta0 = beta0[[k]],
                         attributes.X = attributes.X[[k]][[j]],
                         epsilon_J = epsilon_J0[[k]][[j]],
                         case = case)))
    else if (case == 2){
      choice0 = lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          decision8.draw(choice0[[k]][[j]],
                         beta0 = beta0[[k]],
                         attributes.X = attributes.X[[k]][[j]],
                         epsilon_J = epsilon_J0[[k]][[j]],
                         case = case)))
    }




    ###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
    ### Inputs are demeaned mu, demeaned theta,
    ### Sigma_J, D and xi.
    ### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
    #debug(myMH8Xi3.draw)
    #print(var(as.numeric(do.call(rbind,epsilon_J0))))
    if (case == 2) sub.Xi = lapply(1:markets, function(k)
      myMH8Xi3.draw(beta0 = beta0[[k]] ,
                    choice = choice0[[k]],
                    Xi0 = sub.Xi[[k]],
                    Sigma_J0 = Sigma_J0 ,
                    rho = rho1,
                    attributes.X = attributes.X[[k]],
                    case = case))
    else if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
      myMH8Xi3.draw( beta0 = beta0[[k]] ,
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
    if (acc.rate2>0.352) rho2 = rho2*r2
    else if (acc.rate2<0.352) rho2 = rho2/r2
    #print(rho)

  }
  #return(slicing(output))
  return(output)
}


#Test independent case.
myBayesian3ind6 =function(runs = 10000 , RW = TRUE,
                             share = share,  attributes.X = attributes.X,
                             theta_mu , bigD , Sigma_J, case = 1){

  ###Suppose we do not need to draw choices...
  library("dummies")
  library("MCMCpack")
  library("bayesm")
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

  if (case == 2){
    choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2(share[[k]][[i]]))))
    choice0 =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) dummy(choice0[[k]][[i]])))

    }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice3(share[[k]][[i]]))))
    #head(choice.f[[1]])
    print("case 3")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))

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
        myMHbeta.draw(coeff_theta0 = beta0[[k]][[t]],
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
    if (case == 2) sub.Xi = lapply(1:markets, function(k)
      myMH8Xiind.draw(beta0 = beta0[[k]] ,
                    choice = choice0[[k]],
                    Xi0 = sub.Xi[[k]],
                    Sigma_J0 = Sigma_J0 ,
                    rho = rho1,
                    attributes.X = attributes.X[[k]],
                    case = case))
    else if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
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


myBayesian3indM4v2 =function(runs = 10000 , RW = TRUE,
                           share = share,  attributes.X = attributes.X,
                           theta_mu , bigD , Sigma_J, case = 1){

  ###Suppose we do not need to draw choices...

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
  beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = theta_mu0,
                                                Sigma = bigD0))


  N = dim_N
  Ts = dim_T


  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  if (case == 2){
    choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2(share[[k]][[i]]))))
  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice3(share[[k]][[i]]))))
    #head(choice.f[[1]])
    print("case 3")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
    # print(tables.share(rnd.choice2(share[[1]])))
  }

  else if (case == 4){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice4(share[[k]][[i]]))))

    print("case 4")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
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
    theta_mu0 = myGibbsMu.draw(bigD = bigD0, y = do.call(rbind,beta0))

    ###This is error terms.
    temp_beta = lapply(1:markets, function(k)
      t(sapply(1:dim_N, function(i)
        beta0[[k]][i,] - theta_mu0)))
    #debug(myGibbsD.draw)
    #bigD0 = myGibbsD.draw(mu_beta,beta)
    # bigD0 = myGibbsD.draw(theta_mu0,do.call(rbind,beta0))
    #print(halton(n = 1000, dim = 2, normal = FALSE))
    errors = do.call(rbind,temp_beta)
    bigD0 = myGibbsD.draw(c(0,0),errors)
    #empirical.D = t(errors)%*%errors
    #print(bigD0)

    if (case == 1 | case == 2){

      theta.draw = lapply(1:markets, function(k)
        myMHPanel2.draw(coeff_theta0 = beta0[[k]],
                        choice = choice0[[k]],
                        Xi0 = epsilon_J0[[k]],
                        #rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0 ,
                        attributes.X = attributes.X[[k]],
                        case = case, Adaptive = TRUE, runs = l))
    }
    else if (case == 3 | case == 4){
      theta.draw = lapply(1:markets, function(k)
        myMHPanel2.draw(coeff_theta0 = beta0[[k]],
                        choice = choice.f[[k]],
                        Xi0 = epsilon_J0[[k]],
                        #rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0,
                        attributes.X = attributes.X[[k]],
                        case = case, Adaptive = TRUE, runs = l))
    }

    #stopCluster(cl)
    #Updated theta0 = (alpha_ijt+e_jt, beta_it)
    beta0 = lapply(1:markets, function(k) theta.draw[[k]]$theta)
    #theta0 = lapply(1:dim_T, function(i) beta0)
   # acc.rate2 = theta.draw[[1]]$acc.rate

    acc.rate2 = mean(do.call(rbind,
                             lapply(1:markets, function(k) theta.draw[[k]]$acc.rate)))


    #print(acc.rate1)

    #print(acc.rate2)


    #alpha0 = Xi0
    #beta0 = theta0


    if (case == 3 | case == 4 ) choice.f =
      lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          decision8.draw(choice.f[[k]][[j]],
                         beta0 = beta0[[k]],
                         attributes.X = attributes.X[[k]][[j]],
                         epsilon_J = epsilon_J0[[k]][[j]],
                         case = case)))
    else if (case == 2){
      choice0 = lapply(1:markets, function(k)
        lapply(1:dim_T, function(j)
          decision8.draw(choice0[[k]][[j]],
                         beta0 = beta0[[k]],
                         attributes.X = attributes.X[[k]][[j]],
                         epsilon_J = epsilon_J0[[k]][[j]],
                         case = case)))
    }




    ###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
    ### Inputs are demeaned mu, demeaned theta,
    ### Sigma_J, D and xi.
    ### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
    #debug(myMH8Xi3.draw)
    #print(var(as.numeric(do.call(rbind,epsilon_J0))))
    if (case == 2) sub.Xi = lapply(1:markets, function(k)
      myMH8Xi3.draw(beta0 = beta0[[k]] ,
                    choice = choice0[[k]],
                    Xi0 = sub.Xi[[k]],
                    Sigma_J0 = Sigma_J0 ,
                    rho = rho1,
                    attributes.X = attributes.X[[k]],
                    case = case))
    else if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
      myMH8Xi3.draw( beta0 = beta0[[k]] ,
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
    if (acc.rate2>0.352) rho2 = rho2*r2
    else if (acc.rate2<0.352) rho2 = rho2/r2
    #print(rho)

  }
  #return(slicing(output))
  return(output)
}



BBLPind = function(runs = 10000 ,theta_mu , bigD , Sigma_J, case = 1){
  ##Input: theta_mu = (alpha + epsilon,beta), D-matrix and Sigma_J.
  ## Revise theta_mu as (mu_alpha,mu_beta): 1xdim_product

  ###Suppose we do not need to draw choices...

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
  # beta0 = lapply(1:markets, function(k) mvrnorm(dim_N, mu = rep(c(0,dim_theta)),
  #                                               Sigma = bigD0))
  beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(j)
              mvrnorm(dim_N, mu = theta_mu0, Sigma = bigD0)))


  N = dim_N
  Ts = dim_T


  #print(case)
  ##Initial values
  # if (case == 0) beta0 = mvrnorm(dim_N, mu = hyper_theta , Sigma = hyper_D)
  # else beta0 = matrix(runif(n = dim_N*dim_theta), dim_N, dim_theta) #initial value for betas.

  if (case == 2){
    choice0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice2(share[[k]][[i]]))))
  }
  #choice0 = lapply(1:dim_T, function(i) choice[[i]]$choice)
  else if (case == 3){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice3(share[[k]][[i]]))))
    #head(choice.f[[1]])
    print("case 3")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
    # print(tables.share(rnd.choice2(share[[1]])))
  }

  else if (case == 4){
    choice.f =  lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) sample(rnd.choice4(share[[k]][[i]]))))

    print("case 4")
    print(table(choice.f[[1]][[1]]))
    print(head(share[[1]][[1]]))
  }
  #gc()
  #else if (case == 1 | case == 0) choice0 = choice$choice



  #Initial values
  output = vector("list", runs)
  iters = 1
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
  while (iters<=runs){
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
    #temp_beta = lapply(1:markets, function(k)
    #  t(sapply(1:dim_N, function(i)
    #    beta0[[k]][i,] - theta_mu0)))

    temp_beta = lapply(1:markets, function(k)
     lapply(1:dim_T, function(l)
       t(sapply(1:dim_N, function(i)
        beta0[[k]][[l]][i,] - theta_mu0))))


    #debug(myGibbsD.draw)
    #bigD0 = myGibbsD.draw(mu_beta,beta)
    # bigD0 = myGibbsD.draw(theta_mu0,do.call(rbind,beta0))
    #print(halton(n = 1000, dim = 2, normal = FALSE))

    tmp_betaM = lapply(1:markets, function(l) do.call(rbind,temp_beta[[l]]))
    betaM = lapply(1:markets, function(l) do.call(rbind,beta0[[l]]))
    bigD0 = myGibbsD.draw(c(0,0),do.call(rbind,tmp_betaM))
    #print(bigD0)
    theta_mu0 = myGibbsMu.draw(bigD = bigD0, y = do.call(rbind,betaM))

    sub.Xi = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product]))

    Sigma1 = ninvGamma2(0,as.matrix(unlist(sub.Xi)))
    Sigma_J0 = Sigma1*diag(1,dim_product)

    if (case == 1 | case == 2){

      theta.draw = lapply(1:markets, function(k)
        lapply(1:dim_T, function(i)
        myMHbeta.draw(coeff_theta0 = beta0[[k]][[i]],
                        choice = choice0[[k]][[i]],
                        Xi0 = epsilon_J0[[k]][[i]],
                        rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0 ,
                        attributes.X = attributes.X[[k]][[i]],
                        case = case)))
    }
    else if (case == 3 | case == 4){
      theta.draw = lapply(1:markets, function(k)
                      lapply(1:dim_T, function(i)
                        myMHbeta.draw(coeff_theta0 = beta0[[k]][[i]],
                        choice = choice.f[[k]][[i]],
                        Xi0 = epsilon_J0[[k]][[i]],
                        rho = rho2,
                        dim_T = Ts,
                        mu = theta_mu0,
                        bigD = bigD0,
                        attributes.X = attributes.X[[k]][[i]],
                        case = case)))
    }

    #stopCluster(cl)
    #Updated theta0 = (alpha_ijt+e_jt, beta_it)
    beta0 = lapply(1:markets, function(k) lapply(1:dim_T, function(i)
            theta.draw[[k]][[i]]$theta))
    #theta0 = lapply(1:dim_T, function(i) beta0)
    #acc.rate2 = theta.draw[[1]][[1]]$acc.rate
    acc.rate2 = lapply(1:markets, function(k)
      Reduce("+",
             lapply(1:dim_T, function(l) (dim_N)*theta.draw[[k]][[l]]$acc.rate)))

    acc.rate2 = Reduce("+",acc.rate2)/(dim_T*markets*(dim_N))

    #print(acc.rate1)

    #print(acc.rate2)


    #alpha0 = Xi0
    #beta0 = theta0
    #
    #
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
    #
    #

    ###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
    ### Inputs are demeaned mu, demeaned theta,
    ### Sigma_J, D and xi.
    ### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
    #debug(myMH8Xi3.draw)
    #print(var(as.numeric(do.call(rbind,epsilon_J0))))
    if (case == 2) sub.Xi = lapply(1:markets, function(k)
      lapply(1:dim_T, function(l)
      MHXi3.draw(beta0 = beta0[[k]][[l]] ,
                    choice = choice0[[k]][[l]],
                    Xi0 = sub.Xi[[k]][[l]],
                    Sigma_J0 = Sigma_J0 ,
                    rho = rho1,
                    attributes.X = attributes.X[[k]][[l]],
                    case = case)))
    else if (case ==3 | case == 4) sub.Xi =lapply(1:markets, function(k)
      lapply(1:dim_T, function(l)
      MHXi3.draw( beta0 = beta0[[k]][[l]] ,
                     choice = choice.f[[k]][[l]],
                     Xi0 = sub.Xi[[k]][[l]],
                     Sigma_J0 = Sigma_J0,
                     rho = rho1,
                     attributes.X = attributes.X[[k]][[l]],
                     case = case)))
  #  acc.rate1 = MHXi3.draw[[1]][[1]]/4
   acc.rate1 = lapply(1:markets, function(k)
     Reduce("+",
     lapply(1:dim_T, function(l) (dim_product-1)*sub.Xi[[k]][[l]]$acc.rate)))

   acc.rate1 = Reduce("+",acc.rate1)/(dim_T*markets*(dim_product-1))
   #print(acc.rate2)
    epsilon_J0 = lapply(1:markets, function(k)
      lapply(1:dim_T, function(i)
        c(0,sub.Xi[[k]][[i]]$Xi0)))

    if (print.var == TRUE & iters>runs/100*99) print(var(tmp_coeff))

    if (showRuns == TRUE & iters>runs/100*99){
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


    if (iters%%5000 == 0){
      print(paste0(c("Run ",iters)))
      #print(table(choice0))
    }
    # output[[l]] = list(beta0 = beta0, epsilon_J0 = epsilon_J0,
    #                    mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)
    output[[iters]] = list(mu = theta_mu0, D = bigD0, sigma_J = Sigma_J0)

    iters = iters + 1
    # print("1")
    # print(acc.rate1)
    # print("2")
    # print(acc.rate2)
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


myMSE.blp = function(dta){
  ## Need to add estimates of sigma_xi^2 for BLP.
  x = lapply(1:dim(dta)[1],
             function(l) (dta[l,] - c(1,-1,1,1,0))^2)
  return(do.call(rbind,x))
}

myMSE = function(true.value)
  function(dta){
  x = lapply(1:dim(dta)[1],
             function(l) (dta[l,] - true.value)^2)
  return(do.call(rbind,x))
}

mySUR2 =function(bigY, bigX, D_initial){
  dim_b = ncol(bigX) # No. of para. for all eqs.
  col_y = ncol(bigY) # No. of eq.
  row_y = nrow(bigY) # No. of obs. over all eqs.

  b0 = rep(0,dim_b) #prior of b.
  S0 = diag(rep(10^2,dim_b)) #Prior var-cov of b.
  P0 = solve(S0) #Precision matrix of S0.
  #D_initial = diag(rep(1,col_y)) #Initial value for the var-cov of errors.
  ###Now conditional on D0, update beta1 ~N(b1,S1).
  ### b1 = solve(x'x+P0)(x'y+P0*b0).
  ### x := chol(D0)'*X
  ### A = chol(B) gives B= t(A)%*% A. Same as BSM, p66.
  #Test code : U = solve(chol(hyper_D))
  U = solve(chol(D_initial))
  U = kronecker(t(U),diag(1,row_y))
  x = U%*%bigX
  y = U%*%c(bigY)

  S1 = solve(t(x)%*%x + P0)
  b1  = S1%*%(t(x)%*%y+P0%*%b0)

  return(mvrnorm(1,mu = b1, Sigma = S1))
}

mySumm = function(output,begin,end){
  out = (output)[begin:end,]
  print(apply(out,2,mean))
  print(apply(out,2,function(l)
    (quantile(l,c(.025,.975)))))
  matplot(out)

}

