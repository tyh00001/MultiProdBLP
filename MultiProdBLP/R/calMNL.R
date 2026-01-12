#Might exist some errors here...
calMNL = function(a,b,ch,X,m, largeX = FALSE, case, returnList = FALSE){

  if (largeX == FALSE) exp_U = myMNL(x = b,y = X ,z = a)
  else exp_U = myMNL2(x = b, att =  X ,z = a)

  #exp_U = exp(b%*%attributes.X + alphaj)
  Ly.b = exp_U/rowSums(exp_U)
  #print(head(Ly.b))
  if (case == 3){
    #Use aggregated prob. by a vector mapping products to firms.
    #debug(agg.share.prob)
    Ly.b =  AggMNL(y = m, Xbeta = Ly.b)
    #print(head(Ly.b))
  }
  #Chosen prob.
  #Ly.b = mnl(Xbeta = Ly.b, y = ch)
  if (returnList == F) return(log(mnl(Xbeta = Ly.b, y = ch)))
  else return(list(llPr = log(mnl(Xbeta = Ly.b, y = ch)), probs = Ly.b ))
}
