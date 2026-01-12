
metroplisVar = function(dta, sigma, rho = 1){
  sigma0 = log(sigma)
  delta =  rnorm(1)*sqrt(rho)
  sigma1 = delta + sigma0
  calMH = function(theta){
    #Uniformative prior for theta = 2r:=log(sigma2) ~N(0,10).
    # LL is (1/(2*exp(theta)))^length(theta) *
    ##         exp(-1/2*sum(y)^2/(exp(theta)*exp(theta))
    #prior = dnorm(theta, mean = 0, sd = sqrt(10), log = T)


    expEst = exp(theta)
    prior = dlnorm(x = expEst, meanlog = 0, sdlog = sqrt(10),log = T)

    ##f(r|y) = N(y|0, sigam2)/(2*sigam2)*(sum(y^2)/sigam2-1)
    #LL = theta + d2/(2*expEst*expEst) - length(dta)/(2*expEst)
    #LL = d2/(2*expEst*expEst) - length(dta)/(2*expEst)
    #LL = -d2/(2*expEst) + length(dta)/sqrt((2*expEst))
    LL = sum(dnorm(x = dta, mean = 0, sd =sqrt(expEst), log = T))
    #LL   = sum( -1/2*((dta*dta)/expEst -1/2* theta)  )
    #LL1 = sum(dnorm(x = dta, mean = 0, sd =sqrt(expEst), log = T))
    #LL2 = -log(2*expEst)
    #LL3 = log(d2/expEst - 1)
    #LL = LL1 + LL2 + LL3 +  theta
    #LL =   -d2/(2*expEst) - length(dta)*(2*expEst)
    #LL = - length(dta)/2*theta - d2/(2*expEst)
    (LL + prior)
    #LL
  }
  test =  calMH(sigma1) - calMH(sigma0) + delta
  #test =  calMH(sigma1) - calMH(sigma0)
  #print(sigma1)
  testProb = log(runif(1))
  accept = testProb<=test
  #print(accept)
  if (accept) list(var = exp(sigma1), accept = accept)
  else list(var = sigma, accept = 0)
}
