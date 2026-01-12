
dgp7 =
  function(wt,dim_product, pct = FALSE){
    #Model is U_ij = theta^i_j*X_j + epsilon_j + e_ij for each t.
    #              = (a_ij + epsilon_j) - b1*p + b2*x2 + e_ij.
    dim_N = nrow(wt)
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
