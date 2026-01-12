
library(compiler)

slow_myGibbsD.draw =
  function(Mu , y){
   # library(bayesm)
    #library(MASS)

    #  library(bayesm)
    #  library(MCMCpack)
    #Y is a matrix.
    dx = dim(y)
    K = dx[2]
    N = dx[1]

    ssq = var(y)*(N-1)
    #BSM p.30...

    #Prior: IW(K, I_k).
    #nu = K + 5 #D.f. for inverse Wishart
    nu = K + 3 #D.f. for inverse Wishart

    #ss = 1 #Scale parameter for inverse Wishart
    #ss = diag(1,K)
    ss = diag(1,K)

    #!!!!!Train specifies inverted Gamma as!!!!!!!
    # K * 1/x^{v/2+1} * exp{-v*s/2x}       !!!!!!!
    # The formula in Wiki is               !!!!!!!
    # K * 1/x^{a+1} * exp{-b/x}            !!!!!!!
    # So shape a = v/2 ; scale b = v*s/2   !!!!!!!
    nu_1 = nu + N #D.f.
    ss_1 = (nu*ss+ssq)

    ###Notice that in Train's book, the location para.
    ## is ss_1/nu_1. Then the old myINVWISH() is called.
    #D = myINVWISH(nu_1,ss_1, dimK = K)
   # print(microbenchmark( myINVWISH(nu_1,ss_1, dimK = K)))
#print(microbenchmark( rWishart(1,df = nu_1, Sigma = ss_1)))


    ##New trick to draw IW(nu_1, V)
    ## Recall if COV_MAT~ IW(nu_1,ss_1)
    ## COV_MAT^-1 ~ W(nu_1, ss_1^{-1}).
    ## So we draw cov_mat^-1 first.
    #h = ((stats::rWishart(1, df = nu_1, Sigma = solve(ss_1))))
    h = stats::rWishart(1, df = nu_1, Sigma = cholSolve(ss_1))

    ## Then invert the draw to get the posterior.
    ## rWishart has the same spec. of the location
    ## parameter as bayesm::rwishart
    #solve(h[,,1])
    cholSolve(h[,,1])
  }

myGibbsD.draw = cmpfun(slow_myGibbsD.draw)
