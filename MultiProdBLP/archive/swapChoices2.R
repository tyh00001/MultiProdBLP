#Modify decisionDx4.Draw from DemoX6*.R
swapChoices2 = function(c0, beta0, attributes.X,
                       menus0 ,epsilon_J, updateLL = F, matchDemo = NULL,
                       largeX = FALSE, temperature = 1,
                       case = 3){
  swtch <- function(x,i,j) {x[c(i,j)] <- x[c(j,i)]; x}

  dim_N = length(c0)
  Ns = dim_N/2
  choicef = c0
  pairs = split(sample(1:dim_N),rep(1:(dim_N/2),each=2))
  pairs = unlist(pairs, use.names = FALSE)
  odd = pairs[seq(from =1,to=dim_N,by = 2)]
  even = pairs[seq(from =2,to=dim_N,by = 2)]
  #accept.rate = rep(FALSE, length(beta0))
  #Switch choice if pairs are not in the same
  # company.
  #acc.prob = runif(1)

  # swap.prob = MlogitProb(beta  = beta0, attributes = attributes.X,epsilon_J = epsilon_J)
  # #swap.prob = swap.prob/rowSums(swap.prob)
  # if (case == 3) swap.prob = agg.share.prob.v2(swap.prob,menus = menusf)
  # if (case == 4) swap.prob = agg.share.prob2(swap.prob)

  if (largeX == FALSE) exp_U = myMNL(x = beta0,y = attributes.X ,z = epsilon_J)
  else exp_U = myMNL2(x = beta0, att = attributes.X ,z = epsilon_J)

  swap.prob = exp_U/rowSums(exp_U)
  #print(head(Ly.b))
  if (case == 3) swap.prob = AggMNL(y = menus0, Xbeta = swap.prob)

  swa = gibb3(odd,even, choicef = choicef, temperature = temperature)
  # print(sum(swa0-swa))
  #    print(sum(swa))
  #Swa is a vector of true or false.
  c = swtch(choicef,odd*swa,even*swa)

  if (!updateLL) c
  else list(c0 = c, ll = log(mnl(Xbeta = swap.prob, y = c)) )
}
