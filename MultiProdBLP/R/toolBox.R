listToMatrix <- function(z,k) matrix(unlist(z),
                                     ncol = k, byrow = TRUE)
tables = function(dim_p){
  function(choice){
    #    shares = vector("numeric", dim_p)
    return(sapply(1: dim_p, function(i)
      sum(choice == i), simplify = TRUE))
  }
}

attributes.draw2 = function( dim_product){
  return(matrix(mvrnorm(dim_product*dim_theta,rep(0,dim_theta),
                        diag(1,dim_theta)),
                dim_theta,dim_product))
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


agg.share.v2 = function(share, menus, firms){
  return( sapply(1:max(firms), function(i)
    sum(share[which(menus==i)])))
}

agg.share2= function(share){
  return(c(share[1],
           1 - share[1] ))

}


