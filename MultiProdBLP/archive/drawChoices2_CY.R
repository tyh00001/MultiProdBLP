#Draw simulated seq. of choices using MH.
# grp = dim_product or dim_firm
# s = mkt shares, N sample size.
drawChoices2_CY = function(c0, beta0, attributes.X, sh,
  menus0 , alphaj,  largeX,  temperature = 1, grp, M = 2000,
  case = 3){
#
#   if (case == 2){
#     c1 = sampleDist(n = N, group = grp,  prob = share)
#   }  else if (case == 3){
#     c1 = sampleDist(n = N, group = grp, prob = share)
#   }
  #Permutations. Should be easy.
  c1 = sample(1:grp, size =dim(beta0)[1], replace = T,  prob = sh)





  choice.prob = function(c){


    #exp_U = myMNL(x = b,y = attributes.X ,z = Xi0)
    #exp_U = exp(b%*%attributes.X + alphaj)

    if (largeX == FALSE) exp_U = myMNL(x = beta0,y = attributes.X ,z = alphaj)
    else exp_U = myMNL2(x = beta0, att = attributes.X ,z = alphaj)

    Ly.b = exp_U/rowSums(exp_U)
    #print(head(Ly.b))
    if (case == 3){
      #Use aggregated prob. by a vector mapping products to firms.
      #debug(agg.share.prob)
      Ly.b = AggMNL(y = menus0, Xbeta = Ly.b)
      #print(head(Ly.b))
    }
    # if (case == 4){
    #   #Use aggregated prob.
    #   Ly.b = agg.share.prob2(Ly.b)
    # }
    #Chosen prob.
    # part2 = dmultinom(tabulate(c, nbins = ncol(Ly.b)) ,
    #                   prob = colMeans(Ly.b), log = T)
    part2 = dmultinom(tabulate(sample(c,size = M, replace = T), nbins = ncol(Ly.b)) ,
                      prob = colMeans(Ly.b), log = T)
    Ly.b = mnl(Xbeta = Ly.b, y = c)

    return(part2+log(Ly.b))
  }

  Ly.b1 = sum(choice.prob(c1))
  Ly.b0 = sum(choice.prob(c0))

  #Prior is MNL with prob = mkt shares.
  # The change in prob. is zero using permutations.
  pr1 = dmultinom( tabulate(c1, nbins = grp) , prob = sh, log = T)
  pr0 = dmultinom( tabulate(c0, nbins = grp) , prob = sh, log = T)
  #pr1 = log(multinom::multinom(c1))+sum(LaplacesDemon::dcat(c1 , p = sh, log = TRUE))
  #pr0 = log(multinom::multinom(c0))+sum(LaplacesDemon::dcat(c0 , p = sh, log = TRUE))
  F = Ly.b1 + pr1 - (Ly.b0 + pr0)
  #F = Ly.b1 - Ly.b0
  F = temperature*F
   F = ifelse(is.infinite(F) | is.na(F) | is.nan(F), -1e8, no = F)
  TrueOrFalse = (log(runif(1))<F)

  acc.rate = mean(TrueOrFalse)
  #print(acc.rate)
  if (TrueOrFalse ==T){
   return(list(c0 = c1,   acc.rate = acc.rate))
    #  c1
  } else {
    return(list(c0 = c0,   acc.rate = 0))
     #  c0
  }
}
