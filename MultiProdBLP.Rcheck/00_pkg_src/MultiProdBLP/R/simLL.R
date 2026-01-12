
simLL = function(a,b,ch,X,m,mkts, randomBeta = NULL, largeX = F,case = 2){
  dim_N = length(X)
  dim_product = dim(X[[1]])[2]
  
  if (is.null(randomBeta)!=TRUE){
    betas = cbind(MultiProdBLP::rep.row(b,dim_N), randomBeta[[k]][[j]])
  } else{
    betas = cbind(MultiProdBLP::rep.row(b,dim_N)) 
  }
  
 # betas =  t(matrix(rep(b,dim_N),length(b),dim_N))
  if (largeX == FALSE) exp_U = myMNL(x = betas,y = X ,z = a)
  else exp_U = myMNL2(x = betas, att =  X ,z = a)
  
  #exp_U = exp(b%*%attributes.X + alphaj)
  Ly.b = exp_U/rowSums(exp_U)
  #print(head(Ly.b))
  if (case == 3){
    #Use aggregated prob. by a vector mapping products to firms.
    #debug(agg.share.prob)
    Ly.b = AggMNL(y = m, Xbeta = Ly.b)
    #print(head(Ly.b))
  }
  
  
  dmultinom(tabulate(ch, nbins = dim_product) , 
                 prob = colMeans(Ly.b), log = T)
 
}

