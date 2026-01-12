

#Calculate Log-likelihood.
calLL = function(b, attributes.X, Xi0,choice,menu0, temperature = 1, case = 2){

  exp_U = myMNL(x = b,y = attributes.X ,z = Xi0)
  #exp_U = exp(b%*%attributes.X + alphaj)
  Ly.b = exp_U/rowSums(exp_U)
  #print(head(Ly.b))
  if (case == 3){
    #Use aggregated prob. by a vector mapping products to firms.
    #debug(agg.share.prob)
    Ly.b = AggMNL(y = menu0, Xbeta = Ly.b)
    #print(head(Ly.b))
  }
  # if (case == 4){
  #   #Use aggregated prob.
  #   Ly.b = agg.share.prob2(Ly.b)
  # }
  #Chosen prob. with temperature for MC^3.
  Ly.b = (mnl(Xbeta = Ly.b, y = choice))^temperature
  return(log(Ly.b))
}
