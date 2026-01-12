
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
